# Flood profiles, step 4: one PDF per county: list of streams, all sheets, table of marks. Usage: profiles_book.py <output folder> [folder for check images]
import release_config as C51
import sys, os, csv, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import profiles_draw as D
from profiles_draw import R, MI, NICE, plt, PdfPages
TMP = D.S + r"\book_parts"; IMG = sys.argv[2] if len(sys.argv) > 2 else None
def part(q):
    f, zs = q
    with PdfPages(f) as pdf:
        for c, z in zs:
            fig = D.sheet(z); pdf.savefig(fig)
            if IMG: fig.savefig(IMG + rf"\{c}_{z['no']}.png", dpi=100)
            plt.close(fig)
    return f
def runs(nos):                                               # sheet numbers written as ranges: 23P-27P, 04H
    o = []
    for n in nos:
        k, s = int(n[:-1]), n[-1]
        if o and o[-1][2] == s and k == o[-1][1] + 1: o[-1][1] = k; o[-1][4] = n
        else: o.append([k, k, s, n, n])
    return ", ".join(a if a == b else f"{a}\u2013{b}" for *_, a, b in o)
def index_pages(pdf, C, rows, notes):
    n = 50; per = 2 * n; tot = max(1, -(-len(rows) // per))
    for p in range(tot):
        fig = plt.figure(figsize=(14, 8.5)); fig.text(0.03, 0.955, f"Hurricane Helene flood profiles, {C} County, North Carolina", fontsize=14, weight="bold"); fig.text(0.03, 0.915, notes, fontsize=8, va="center", linespacing=1.4)
        if tot > 1: fig.text(0.97, 0.955, f"List of streams {p + 1} of {tot}", ha="right", fontsize=10)
        for c in range(2):
            q = rows[p * per + c * n:p * per + (c + 1) * n]; x0 = 0.03 + c * 0.485
            if not q: continue
            for dx, h in ((0, "Stream"), (0.235, "Sheets"), (0.40, "Marks")): fig.text(x0 + dx, 0.865, h, fontsize=8, weight="bold")
            for i, r in enumerate(q):
                for dx, v in ((0, r["stream"][:52]), (0.235, r["sheets"]), (0.40, str(r["marks"]))): fig.text(x0 + dx, 0.848 - i * 0.0162, v, fontsize=7.4 if len(v) < 44 else 6)
        pdf.savefig(fig); plt.close(fig)
if __name__ == "__main__":
    from PyPDF2 import PdfReader, PdfWriter
    t0 = time.time(); OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True); Z, log = D.plan(); jobs = []; order = {}
    for c, v in Z.items():
        for i in range(0, len(v), 6): f = TMP + rf"\{c}_{i:04d}.pdf"; jobs.append((f, [(c, z) for z in v[i:i + 6]])); order.setdefault(c, []).append(f)
    with ProcessPoolExecutor(20) as ex: list(ex.map(part, jobs))
    seen = {}; IR, MR, SR = [], [], []
    for c, v in sorted(Z.items()):
        rows = []; st = {}
        for z in v:
            a, b = z["show"]; mk = {}
            for i in z["ids"]:
                for h in R[i]["hwm"]:
                    if a <= h[0] <= b and z["a"] <= h[0] <= z["b"]: mk[h[2]] = (h, i)
            for id_, (h, i) in mk.items():
                seen.setdefault((id_, i), []).append((c, z["no"]))
                rows.append((z["no"], z["stream"][:34], h[2], f"{h[0] / MI:,.2f} mi" if z["miles"] else f"{h[0]:,.0f}", f"{h[1]:,.1f}", f"{h[1] * 1200 / 3937:,.2f}", h[3], "yes" if h[4] else "no"))
            e = st.setdefault(z["stream"], dict(sheets=[], marks=set(), ids=set())); e["sheets"].append(z["no"]); e["marks"] |= set(mk); e["ids"] |= set(z["ids"])
            u = MI if z["miles"] else 1; p = z["panel"]; SR.append(dict(county=c, sheet=z["no"], stream=z["stream"], fis_edition={"eff": "effective", "pre": "preliminary", "": ""}[z["ed"]], station_unit="miles" if z["miles"] else "feet", station_from=round(z["a"] / u, 2), station_to=round(z["b"] / u, 2), marks=len(mk), stream_bed=({"scan": "traced from scan", "drawing": "from drawing", "digital": "state digital data"}.get(p["bedsrc"], "") if p else "state digital data" if len(R[z["reach"]]["bed"]) > 1 else ""), flood_lines=" ".join(n + "%" for n in ("10", "2", "0.2") if p and n in p["lines"]), lines_left_out_share=p["left_out"] if p else ""))
        ix = [dict(stream=n, sheets=runs(e["sheets"]), marks=len(e["marks"])) for n, e in sorted(st.items())]; IR += [dict(county=c, **r, station_source="Flood Insurance Study" if all(R[i]["published"] for i in st[r["stream"]]["ids"]) else "measured on the map") for r in ix]; MR += [(c, *r) for r in rows]
        note = "Sheets that end in P carry the number of the panel in the county's Flood Insurance Study" + (" (preliminary edition)" if all(z["ed"] != "eff" for z in v) else " (panels 29P and higher: preliminary edition)" if c == "Swain" else "") + ". Sheets that end in H show stations that no panel covers; some also repeat a part of a panel.\nA mark near the end of a sheet can appear on two sheets. Creeks without high-water marks have no sheet: their mouths hold only backwater from the larger stream, which the maps show."
        f0, f1 = TMP + rf"\{c}_index.pdf", TMP + rf"\{c}_table.pdf"
        with PdfPages(f0) as pdf: index_pages(pdf, c, ix, note)
        fs = [f0] + order[c]
        if rows:
            with PdfPages(f1) as pdf: D.table_pages(pdf, c, rows)
            fs.append(f1)
        w = PdfWriter(); n0 = len(PdfReader(f0).pages)
        for f in fs: [w.add_page(p) for p in PdfReader(f).pages]
        w.add_outline_item("List of streams", 0); par = {}
        for n, z in enumerate(v):
            if z["stream"] not in par: par[z["stream"]] = w.add_outline_item(z["stream"], n0 + n)
            w.add_outline_item(z["no"], n0 + n, parent=par[z["stream"]])
        if rows: w.add_outline_item("Table of high-water marks", n0 + len(v))
        w.add_metadata({"/Title": f"Hurricane Helene flood profiles, {c} County, North Carolina"}); [w.write(fh) or fh.close() for fh in [open(OUT + rf"\Flood_Profiles_{c}_County_v5.2.pdf", "wb")]]
        print(c, "sheets", len(v), "streams", len(st), "marks", len({(r[1], r[2]) for r in rows}), "pages", len(w.pages), round(os.path.getsize(OUT + rf"\Flood_Profiles_{c}_County_v5.2.pdf") / 1e6, 1), "MB")
    def wr(n, rows, head=None):
        with open(OUT + "\\" + n, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh); w.writerow(head or list(rows[0])); w.writerows(rows if head else [list(r.values()) for r in rows])
    wr("Stream_Index.csv", IR); wr("Sheet_Index.csv", SR); wr("High_Water_Marks.csv", MR, ["county", "sheet", "stream", "hwm_id", "station", "elev_ft_navd88", "elev_m_navd88", "quality", "used"])
    al = {(h[2], i) for i, r in enumerate(R) for h in r["hwm"]}; print("marks", len(al), "drawn", len(set(seen) & al), "missing", sorted(al - set(seen))[:20])
    cov = tot = 0                                            # share of the mapped Helene surface that is on a sheet
    for i, r in enumerate(R):
        g = r["m"] | r["low"]; c_ = np.zeros(len(g), bool)
        for v in Z.values():
            for z in v:
                if i in z["ids"]: c_ |= (r["st"] >= max(z["a"], z["show"][0])) & (r["st"] <= min(z["b"], z["show"][1]))
        cov += (g & c_).sum(); tot += g.sum()
        if (g & ~c_).sum() * 25 > 200: print("   not drawn", r["county"], r["name"], (g & ~c_).sum() * 25, "ft")
    print("mapped length drawn", round(cov / tot, 4), "seconds", round(time.time() - t0)); print(*log, sep="\n")