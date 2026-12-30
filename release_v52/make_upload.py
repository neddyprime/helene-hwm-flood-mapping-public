"""Make the zip files that are uploaded to a data repository (Zenodo) from the published folder.

  <QGIS python> make_upload.py <published folder> <output folder> [--doi 10.5281/zenodo.NNN]
  <QGIS python> make_upload.py <output folder> --doi 10.5281/zenodo.NNN      only writes the DOI into README.md
  <QGIS python> make_upload.py <output folder> --compare <earlier output folder>      lists the files to replace on the repository

Folders are relative to the results folder. The published folder (see package.py) is only read. The output folder must not exist yet.
There is one zip per basin and one for each other part. All zips are unpacked into one folder, so that the QGIS projects find their layers.

Changes made in the zipped copies:
  * paths on this computer are shortened to start at the data folder, and the name of the computer account is removed;
  * each basin's layer of marks keeps the marks near its streams (the published folder repeats the whole survey in every basin);
  * scripts are left out, because the code is published by itself; the documents about the method go into the folder Documentation.
"""
import csv, hashlib, os, re, shutil, struct, sys, tempfile, zipfile
from concurrent.futures import ThreadPoolExecutor
import release_config as C
from osgeo import gdal, ogr
gdal.UseExceptions(); ogr.UseExceptions()

BASINS = ("FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee")
PARTS = {**{f"Basin_{b}.zip": [b] for b in BASINS}, "Creeks_No_Flood_Study.zip": ["Creeks_No_Flood_Study"], "Flood_Profiles.zip": ["Flood_Profiles"],
         "Figures.zip": ["Figures"], "QGIS_Projects.zip": ["QGIS"], "Tables_and_Checks.zip": ["Gauges", "HWM_Tables", "Quality_Checks", "_Decisions", "Documentation"]}
LOOSE = ("Summary_v5.2.md", "Results_and_Statistics_v5.2.xlsx")
DOCS = ("Kriging_Concepts.md", "Review_Decisions.md", "Version_5.2.md")
STORE = (".tif", ".ovr", ".png", ".pdf", ".qgz", ".xlsx")                       # already compressed
SEP = r"[\\/]+"
HOME = re.compile(SEP.join(re.escape(x) for x in re.split(SEP, C.HOME)) + SEP, re.I)   # also where the backslashes are doubled
ACCOUNT = os.path.basename(os.path.expanduser("~"))
NO_DOI = "[DOI]"
WHEN = (2026, 1, 1, 0, 0, 0)                                                   # one fixed time, so that a zip changes only when its contents change

README = """# Hurricane Helene peak water surface in western North Carolina, version 5.2

Peak water-surface elevation, water depth and kriging standard deviation (SD) of the September 2024 flood, estimated from surveyed high-water marks and the flood profiles of the Flood Insurance Studies (FIS).

DOI of this dataset: {doi}

## How to unpack

Unpack all zip files into **one** folder. The folders `FrenchBroad`, `QGIS` and so on must lie side by side, because the QGIS projects in `QGIS_Projects.zip` read the layers of the other folders. In Windows, "Extract All" suggests a new folder for each zip: change it to the same folder every time. One basin can also be used alone, with the project in its folder `08_QGIS`.

## Files

| File | Contents |
|---|---|
{files}

Each basin folder has a README that explains its subfolders and settings.

## Units

Grids are GeoTIFF files with 3.125-ft cells in US survey feet: North Carolina State Plane, NAD83(2011), EPSG:6543. Elevations refer to NAVD88. The summary and the workbook give metric units.

## Before you use the maps

- The standard maps show places where the kriging SD is at most 2 ft (0.61 m). Less certain places are in `09_LowConfidence`.
- The predicted 95% range is a little narrow: it holds about 90% of the marks.
- The maps of creeks with no flood study are less certain and are a separate layer.
- Depths use lidar terrain from 2025. It includes changes made by the flood and by later repairs.

## Sources

High-water marks: U.S. Army Corps of Engineers (USACE, 2025), Final Hurricane Helene HWM Products, https://www.usace.army.mil/Helene/. The survey itself is not repeated here. Flood studies: North Carolina Floodplain Mapping Program. Lidar: State of North Carolina. Gauges: U.S. Geological Survey and National Weather Service.

The code is published at https://github.com/neddyprime/helene-hwm-flood-mapping-public.

`Contents.csv` lists every file in the zips with its size and SHA-256 checksum.
"""
ABOUT = {**{f"Basin_{b}.zip": f"Maps, marks, tables, long profiles and QGIS project: {n}" for b, n in zip(BASINS, ("French Broad", "Nolichucky", "Pigeon", "Tuckasegee and Oconaluftee", "Watauga and Elk", "Little Tennessee near Franklin"))},
         "Creeks_No_Flood_Study.zip": "Maps of creeks that have no flood study", "Flood_Profiles.zip": "Flood profiles, one PDF per county, with tables, including the FIS flood lines traced from the printed panels",
         "Figures.zip": "Figures, with the QGIS projects that draw them", "QGIS_Projects.zip": "QGIS projects for all basins together, and context layers",
         "Tables_and_Checks.zip": "Gauge comparison, marks matched to FIS stations, quality checks, review decisions, and documents about the method",
         "Summary_v5.2.md": "Two-page summary of the results", "Results_and_Statistics_v5.2.xlsx": "All results and statistics in one workbook", "Contents.csv": "List of every file"}


def png(b):
    """The picture without its text notes (they hold the name of the computer account)."""
    out, i = [b[:8]], 8
    while i < len(b):
        n = struct.unpack(">I", b[i:i + 4])[0] + 12
        if b[i + 4:i + 8] not in (b"tEXt", b"iTXt", b"zTXt"): out.append(b[i:i + n])
        i += n
    return b"".join(out)


def qgz(p, rel):
    """The project file without computer paths and account name."""
    import io
    home = os.path.dirname(rel); mem = io.BytesIO()
    with zipfile.ZipFile(p) as a, zipfile.ZipFile(mem, "w", zipfile.ZIP_DEFLATED) as z:
        for n in a.namelist():
            b = a.read(n)
            if n.endswith(".qgs"):
                t = re.sub(r'(saveUser(?:Full)?=")[^"]*"', r'\1"', b.decode("utf-8"))
                t = t.replace(f"<author>{ACCOUNT}</author>", "<author></author>")
                t = re.sub(HOME.pattern + r"Results/v5\.2/([^|\"<]*)", lambda m: "./" + os.path.relpath(m.group(1), home).replace("\\", "/"), t)
                b = t.encode("utf-8")
            z.writestr(zipfile.ZipInfo(n, WHEN), b, zipfile.ZIP_DEFLATED)
    return mem.getvalue()


def marks(p, tmp):
    """The layer of marks without those too far from this basin's streams."""
    q = os.path.join(tmp, re.sub(r"\W", "_", p) + ".gpkg"); shutil.copyfile(p, q); d = ogr.Open(q, 1); l = d.GetLayer(0); n = l.GetFeatureCount(); name = l.GetName()
    d.ExecuteSQL(f"DELETE FROM \"{name}\" WHERE assoc = 'TOO_FAR'"); l = None; d = None
    d = ogr.Open(q, 1); d.ExecuteSQL("UPDATE gpkg_contents SET last_change = '2026-01-01T00:00:00.000Z'"); d.ExecuteSQL("VACUUM"); k = d.GetLayer(0).GetFeatureCount(); d = None; print(f"  marks in {os.path.basename(os.path.dirname(os.path.dirname(p)))}: {k} of {n}")
    with open(q, "rb") as f: return f.read()


def text(b, rel):
    t = b.decode("utf-8")
    if HOME.search(t): t = HOME.sub("", t)
    if rel.endswith(".md"):
        t = re.sub(r"Full description: the docstring of `07_Documentation/scripts/Helene_WSE_Kriging_v5\.py`", "Full description: the first lines of `Helene_WSE_Kriging_v5.py` in the published code, and the folder `Documentation`", t)
        t = re.sub(r"(?m)^\| `07_Documentation` \|.*\n", "", t)
        t = t.replace("(every HWM: how it was used,", "(the HWMs near these streams: how each was used,")
    return t.encode("utf-8")


def content(p, rel, tmp):
    e = os.path.splitext(rel)[1].lower()
    if rel.endswith("HWM_Residuals.gpkg"): return marks(p, tmp)
    if e == ".qgz": return qgz(p, rel)
    with open(p, "rb") as f: b = f.read()
    return png(b) if e == ".png" else text(b, rel) if e in (".md", ".csv", ".json", ".txt", ".xml", ".vrt") else b


def build(job):
    name, dirs, src, out, tmp = job; rows = []
    with zipfile.ZipFile(os.path.join(out, name), "w", allowZip64=True) as z:
        for top in dirs:
            if top == "Documentation":
                todo = []
                for f in DOCS:
                    t = open(os.path.join(C.REPO, "docs", f), encoding="utf-8").read()
                    todo.append((None, "Documentation/" + f, re.sub(r"\[([^\]]+)\]\(\.\./[^)]+\)", r"\1", t).encode("utf-8")))
            else:
                todo = [(os.path.join(d, f), os.path.relpath(os.path.join(d, f), src).replace("\\", "/"), None) for d, _, fs in os.walk(os.path.join(src, top)) for f in sorted(fs)]
            for p, rel, b in todo:
                if rel.endswith(".py") or "/07_Documentation/" in rel: continue
                b = content(p, rel, tmp) if b is None else b
                z.writestr(zipfile.ZipInfo(rel, WHEN), b, zipfile.ZIP_STORED if rel.lower().endswith(STORE) else zipfile.ZIP_DEFLATED)
                rows.append((name, rel, len(b), hashlib.sha256(b).hexdigest()))
    print(f"{name}: {len(rows)} files, {os.path.getsize(os.path.join(out, name)) / 1e6:.0f} MB", flush=True); return rows


def readme(out, doi):
    fs = [n for n in list(PARTS) + list(LOOSE) + ["Contents.csv"]]
    with open(os.path.join(out, "README.md"), "w", encoding="utf-8", newline="\n") as w:
        w.write(README.format(doi=f"https://doi.org/{doi}" if doi else NO_DOI, files="\n".join(f"| `{n}` | {ABOUT[n]} |" for n in fs)))


def compare(new, old):
    """What changed since an earlier upload. A zip counts as changed when a file in it was added, removed or changed."""
    def rd(d):
        with open(os.path.join(d, "Contents.csv"), encoding="utf-8") as f: return {(r["zip"] or r["file"], r["file"]): r["sha256"] for r in csv.DictReader(f)}
    a, b = rd(old), rd(new); ch = sorted({k for k in a.keys() | b.keys() if a.get(k) != b.get(k)})
    names = sorted({z for z, _ in ch}); print("Replace on the repository:", ", ".join(names + ["Contents.csv", "README.md"]) if ch else "nothing; the data are the same")
    for z in names: print(f"  {z}: {sum(k[0] == z for k in ch)} files changed, added or removed, for example {next(k[1] for k in ch if k[0] == z)}")


def main():
    a = sys.argv[1:]; old = a.pop(a.index("--compare") + 1) if "--compare" in a else None
    if old: a.remove("--compare"); compare(os.path.join(C.RESULTS, a[0]), os.path.join(C.RESULTS, old)); return
    doi = a.pop(a.index("--doi") + 1) if "--doi" in a else None; a = [os.path.normpath(os.path.join(C.RESULTS, x)) for x in a if x != "--doi"]
    if len(a) == 1 and doi and os.path.exists(os.path.join(a[0], "Contents.csv")): readme(a[0], doi); print("DOI written to", os.path.join(a[0], "README.md")); return
    if len(a) != 2: sys.exit(__doc__)
    src, out = a
    if os.path.exists(out): sys.exit("the output folder already exists: " + out)
    known = {x for v in PARTS.values() for x in v} | set(LOOSE) | {"README.md", "Contents.csv"}; new = set(os.listdir(src)) - known
    if new: sys.exit("not assigned to a zip: " + ", ".join(sorted(new)))
    os.makedirs(out)
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(6) as ex: rows = [r for v in ex.map(build, [(n, d, src, out, tmp) for n, d in PARTS.items()]) for r in v]
    for f in LOOSE:
        with open(os.path.join(src, f), "rb") as h: b = h.read()
        b = text(b, f) if f.endswith(".md") else b
        with open(os.path.join(out, f), "wb") as w: w.write(b)
        rows.append(("", f, len(b), hashlib.sha256(b).hexdigest()))
    with open(os.path.join(out, "Contents.csv"), "w", newline="", encoding="utf-8") as w: c = csv.writer(w); c.writerow(["zip", "file", "bytes", "sha256"]); c.writerows(rows)
    readme(out, doi); fs = [os.path.join(out, f) for f in os.listdir(out)]; print(f"{len(fs)} files, {sum(map(os.path.getsize, fs)) / 1e9:.2f} GB in {out}")


if __name__ == "__main__": main()
