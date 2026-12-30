"""Make the folder that is published from a finished release.

  <QGIS python> package.py <release folder> [<output folder>] [--list]

Folders are relative to the results folder. The release folder is not changed: it keeps every file, including the ones that are not published.
The output folder (default: <release folder>_Distribution, beside the release) receives a copy of the files that are
published. It must not exist yet. --list only reports what would be copied and what would be left out.

Left out: working files, comparisons with older versions, and tables that repeat data published by others or that were
not used (see LEAVE_OUT). Lines in the copied README files that describe a left-out file are removed,
and paths in them are shortened to start at the data folder. In the copies of the
workbook, the QGIS projects and Context_Layers.gpkg, the sheets, layers and table about buildings and roads are removed.

Written to the output folder:  Contents.csv (file, size, SHA-256)
Written to the release folder: _Not_in_Distribution.csv (file, reason)
"""
import csv, fnmatch, hashlib, os, re, shutil, sys
import release_config as C

LEAVE_OUT = [   # (pattern on the path inside the release, reason)
    ("_Working/*", "working files"),
    ("_Comparison_with_*", "comparison with an older version"),
    ("Buildings/*", "building exposure, for a later paper"),
    ("Roads_and_Structures/*", "roads and structures, for a later paper"),
    ("_Not_in_Distribution.csv", "list of the files left out"),
    ("HWM_Tables/Helene_HWM.gpkg*", "copies the USACE high-water mark survey, gauge data and FIS data"),
    ("HWM_Tables/Historical_FIRM_HWM_Stages.csv", "older marks from the flood studies, not used in the maps"),
    ("HWM_Tables/EXPERIMENTAL_*", "experimental, not for use"),
    ("Gauges/downloads/*", "gauge records downloaded from the USGS and NWS; cited instead"),
    ("*/__pycache__/*","Python cache"),
    ("*.gpkg-wal", "temporary database file"),
    ("*.gpkg-shm", "temporary database file"),
]
USACE_NOTE = """

## Matching these tables to the public USACE file

The survey itself is not included here. It is available from the U.S. Army Corps of Engineers (USACE, 2025). The North
Carolina marks in that file have the same locations and elevations as the marks used here, with these differences in labels:

* HWM-IDs 1740 and 1741 are exchanged: 1740 here is 1741 in the USACE file, and 1741 here is 1740.
* HWM-IDs 1997 and 1998 are exchanged in the same way.
* The bank letter at the end of the name differs for HWM-IDs 38 (CB-08-L here, CB-08-R there) and 751 (SWAN-49-L here,
  SWAN-49-R there).
"""
MENTION = re.compile(r"Helene_HWM\.gpkg|Historical_FIRM_HWM_Stages|EXPERIMENTAL_|_Working|_Comparison_with_|Roads_and_Structures|`Buildings`")
SHEETS = re.compile(r"^(Roads|Buildings)")          # sheets of the workbook that are not published
TABLES = ("marks_roads_and_structures",)            # tables of QGIS/Context_Layers.gpkg that are not published
LOCAL = re.compile(rb"[A-Z]:[\\/]+Users|" + rb"[\\/]+".join(re.escape(x.encode()) for x in re.split(r"[\\/]+", C.HOME)))


def reason(rel):
    return next((why for pat, why in LEAVE_OUT if fnmatch.fnmatch(rel, pat)), None)


def trim(out):
    """Remove what is not published from the copied workbook, QGIS data and QGIS projects. The originals are not changed."""
    import glob
    import openpyxl
    from osgeo import ogr
    from qgis.core import QgsApplication, QgsProject
    ogr.UseExceptions()
    for p in glob.glob(os.path.join(out, "Results_and_Statistics_*.xlsx")):
        wb = openpyxl.load_workbook(p)
        for n in [n for n in wb.sheetnames if SHEETS.match(n)]:
            del wb[n]; print("sheet removed:", n)
        ws = wb["Read me"]
        for i in reversed(range(1, ws.max_row + 1)):
            if SHEETS.match(str(ws.cell(i, 1).value or "")): ws.delete_rows(i)
        wb.save(p)
    p = os.path.join(out, "QGIS", "Context_Layers.gpkg"); ds = ogr.Open(p, 1)
    for i in reversed(range(ds.GetLayerCount())):
        if ds.GetLayer(i).GetName() in TABLES: print("table removed:", ds.GetLayer(i).GetName()); ds.DeleteLayer(i)
    ds.ExecuteSQL("VACUUM"); ds = None
    app = QgsApplication([], False); app.initQgis(); pr = QgsProject.instance()
    for p in glob.glob(os.path.join(out, "**", "*.qgz"), recursive=True):
        if not pr.read(p): sys.exit("cannot open " + p)
        gone = [(i, l.name(), l.source()) for i, l in pr.mapLayers().items() if not l.isValid()]
        odd = [g for g in gone if not re.search("|".join(TABLES) + r"|Exposed_Buildings", g[2])]
        if odd: sys.exit(f"{p}: layers without data: {odd[:5]}")
        if gone:
            print("layers removed from", os.path.basename(p) + ":", "; ".join(g[1] for g in gone))
            pr.removeMapLayers([g[0] for g in gone]); pr.layerTreeRoot().removeChildrenGroupWithoutLayers()
            if not pr.write(): sys.exit("cannot write " + p)
        pr.clear()
    for p in glob.glob(os.path.join(out, "**", "*.qgz~"), recursive=True): os.remove(p)      # backups that QGIS makes


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; only_list = "--list" in sys.argv
    rel_dir = os.path.normpath(os.path.join(C.RESULTS, a[0])); out = os.path.normpath(os.path.join(C.RESULTS, a[1])) if len(a) > 1 else rel_dir + "_Distribution"
    if not os.path.isdir(rel_dir): sys.exit("no such release: " + rel_dir)
    if not only_list and os.path.exists(out): sys.exit("the output folder already exists: " + out)
    keep, drop = [], []
    for d, _, fs in os.walk(rel_dir):
        for f in fs:
            p = os.path.join(d, f); r = os.path.relpath(p, rel_dir).replace("\\", "/"); why = reason(r)
            (drop.append((r, why)) if why else keep.append((r, os.path.getsize(p))))
    print(f"published: {len(keep)} files, {sum(s for _, s in keep) / 1e9:.2f} GB; left out: {len(drop)} files")
    for r, why in drop:
        if not r.startswith(("_Working/", "_Comparison")): print("  left out:", r, "-", why)
    local, mention = [], []
    for r, s in keep:
        if r.lower().endswith((".md", ".csv", ".json", ".txt", ".py", ".qgs", ".vrt", ".xml")) and s < 50e6:
            b = open(os.path.join(rel_dir, r), "rb").read()
            if LOCAL.search(b): local.append(r)
            if not r.lower().endswith(".md") and MENTION.search(b.decode("utf-8", "ignore")): mention.append(r)
    print("files that hold a path on this computer:", len(local)); [print("  ", x) for x in local[:15]]
    print("other files that name a left-out file:", len(mention)); [print("  ", x) for x in mention[:15]]
    if only_list: return
    for r, _ in keep:
        src, dst = os.path.join(rel_dir, r), os.path.join(out, r); os.makedirs(os.path.dirname(dst), exist_ok=True)
        if r.lower().endswith(".md"):
            t = open(src, encoding="utf-8").read().replace(", marks compared with roads and structures, exposed buildings", "")
            t = re.sub(r"(?ms)^## Buildings.*?(?=^## |\Z)", "", t).splitlines(True)
            with open(dst, "w", encoding="utf-8", newline="") as w:
                w.writelines(x.replace(C.HOME + "\\", "") for x in t if x.startswith("* DEMs:") or not MENTION.search(x))
                if r == "HWM_Tables/README_HWM_Stations.md": w.write(USACE_NOTE)
        else: shutil.copy2(src, dst)
    trim(out)
    rows = []
    for d, _, fs in os.walk(out):
        for f in fs:
            p = os.path.join(d, f); h = hashlib.sha256()
            with open(p, "rb") as q:
                for c in iter(lambda: q.read(1 << 22), b""): h.update(c)
            rows.append((os.path.relpath(p, out).replace("\\", "/"), os.path.getsize(p), h.hexdigest()))
    more = {r for r, _, _ in rows} ^ {r for r, _ in keep}
    if more: sys.exit("the copy does not hold the expected files: " + ", ".join(sorted(more)[:10]))
    bad = [r for r, _, _ in rows if reason(r)]
    if bad: sys.exit("left-out files were copied: " + ", ".join(bad))
    with open(os.path.join(out, "Contents.csv"), "w", newline="", encoding="utf-8") as w:
        c = csv.writer(w); c.writerow(["file", "bytes", "sha256"]); c.writerows(sorted(rows))
    with open(os.path.join(rel_dir, "_Not_in_Distribution.csv"), "w", newline="", encoding="utf-8") as w:
        c = csv.writer(w); c.writerow(["file", "reason"]); c.writerows(sorted(drop))
    print("written:", out)


if __name__ == "__main__": main()
