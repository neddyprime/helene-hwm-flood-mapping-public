# Unpacks one county DEM. Usage: python -I extract_county_dem.py <county folder>
# Reads the joined zip, or the downloaded parts if the zip is not joined yet. zipfile checks the CRC of every member.
# Writes only plain raster files (no paths from the archive are used) to <county folder>\raster.
import glob, io, os, shutil, sys, zipfile
d = sys.argv[1]; out = os.path.join(d, "raster"); os.makedirs(out, exist_ok=True)


class Parts(io.RawIOBase):
    def __init__(s, fs):
        s.f = [open(f, "rb") for f in fs]; s.n = [os.path.getsize(f) for f in fs]; s.o = [sum(s.n[:i]) for i in range(len(fs))]; s.p = 0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s, k, w=0):
        s.p = k + (0 if w == 0 else s.p if w == 1 else sum(s.n)); return s.p
    def readinto(s, b):
        for f, n, o in zip(s.f, s.n, s.o):
            if o <= s.p < o + n:
                f.seek(s.p - o); x = f.read(min(len(b), o + n - s.p)); b[:len(x)] = x; s.p += len(x); return len(x)
        return 0


parts = sorted(glob.glob(os.path.join(d, "parts", "*")))
src = io.BufferedReader(Parts(parts), 8 << 20) if parts else glob.glob(os.path.join(d, "*.zip"))[0]
with zipfile.ZipFile(src) as z:
    for m in z.infolist():
        n = os.path.basename(m.filename)
        if m.is_dir() or not n: continue
        if os.path.splitext(n)[1].lower() not in (".tif", ".tfw", ".xml", ".ovr", ".prj", ".txt", ".pdf"): print("skipped", m.filename, m.file_size); continue
        with z.open(m) as a, open(os.path.join(out, n), "wb") as b: shutil.copyfileobj(a, b, 16 << 20)
        print("ok", n, m.file_size, flush=True)
