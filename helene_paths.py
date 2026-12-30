r"""
helene_paths.py -- where the data, the outputs and QGIS are, for every script in this repository.

A relative folder starts at the repository folder. Each setting comes from the first of these that gives it:
  1. an environment variable  (HELENE_DATA_ROOT, HELENE_RESULTS_ROOT, HELENE_QGIS_BIN, HELENE_HISTORY_DIR)
  2. helene_settings.json beside this file (copy helene_settings.example.json; it is not committed)
  3. the default below

    data_root     the Helene data folder: Raw\, Inputs\, Results\ (or Products\), Catalog\ ...
                  default: <repository>\data
    results_root  where finished products are written. Default: <data_root>\Results
    qgis_bin      the QGIS folder holding qgis_process. Default: found automatically --
                  Windows  C:\Program Files\QGIS <version>\bin  (qgis_process-qgis-ltr.bat)
                  macOS    /Applications/QGIS-LTR.app/Contents/MacOS/bin  (qgis_process)
                  Linux    qgis_process on the PATH
    history_dir   older method scripts, needed only to rebuild the v4 French Broad products.
                  Default: <repository>\history (not part of this repository)
"""
import glob
import json
import os
import re
import shutil
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
DOCS_DIR = os.path.join(CODE_DIR, "docs")
MODELS_DIR = os.path.join(CODE_DIR, "models")
SETTINGS_FILE = os.path.join(CODE_DIR, "helene_settings.json")

_settings = {}
if os.path.exists(SETTINGS_FILE):
    with open(SETTINGS_FILE, encoding="utf-8") as _fh:
        _settings = json.load(_fh)


def _get(key, env, default):
    return os.environ.get(env) or _settings.get(key) or default


def _folder(key, env, default):
    """A folder setting. A relative one starts at the repository folder."""
    return os.path.normpath(os.path.join(CODE_DIR, _get(key, env, default)))


IS_WINDOWS = sys.platform.startswith("win")
IS_MAC = sys.platform == "darwin"

# Where QGIS keeps its command-line tools on each platform (newest version wins).
_QGIS_BIN_GLOBS = ([r"C:\Program Files\QGIS*\bin", r"C:\OSGeo4W*\bin"] if IS_WINDOWS else
                   ["/Applications/QGIS*.app/Contents/MacOS/bin", "/Applications/QGIS*.app/Contents/MacOS"] if IS_MAC
                   else ["/usr/bin", "/usr/local/bin"])
_QGIS_PROCESS_NAMES = (["qgis_process-qgis-ltr.bat", "qgis_process-qgis.bat", "qgis_process.bat"] if IS_WINDOWS
                       else ["qgis_process"])


def _qgis_process_in(d):
    for n in _QGIS_PROCESS_NAMES:
        if os.path.exists(os.path.join(d, n)):
            return os.path.join(d, n)
    return None


def _find_qgis_bin():
    """The folder of the newest QGIS install that holds qgis_process, or None."""
    # Running inside QGIS's own Python: its install is the one to use.
    here = os.path.dirname(sys.executable)
    for d in (here, os.path.join(here, "bin"), os.path.normpath(os.path.join(here, "..", "..", "bin"))):
        if _qgis_process_in(d):
            return d
    found = []
    for pattern in _QGIS_BIN_GLOBS:
        for d in glob.glob(pattern):
            if _qgis_process_in(d):
                ver = tuple(int(x) for x in re.findall(r"\d+", d))
                found.append((ver, d))
    return max(found)[1] if found else None


DATA_ROOT = _folder("data_root", "HELENE_DATA_ROOT", os.path.join(CODE_DIR, "data"))
RESULTS_ROOT = _folder("results_root", "HELENE_RESULTS_ROOT", os.path.join(DATA_ROOT, "Results"))
RAW = os.path.join(DATA_ROOT, "Raw")
INPUTS = os.path.join(DATA_ROOT, "Inputs")
CATALOG = os.path.join(DATA_ROOT, "Catalog")
HISTORY_DIR = _get("history_dir", "HELENE_HISTORY_DIR", os.path.join(CODE_DIR, "history"))

QGIS_BIN = _get("qgis_bin", "HELENE_QGIS_BIN", None) or _find_qgis_bin()
QGIS_PROCESS = (_qgis_process_in(QGIS_BIN) if QGIS_BIN else None) or shutil.which("qgis_process") or "qgis_process"


def data(*parts):
    """A path inside the data folder, e.g. data("Raw", "HWM", "HWM_StatePlane.shp")."""
    return os.path.join(DATA_ROOT, *parts)


def results(*parts):
    """A path inside the results folder."""
    return os.path.join(RESULTS_ROOT, *parts)


if __name__ == "__main__":
    for k in ("CODE_DIR", "DATA_ROOT", "RESULTS_ROOT", "QGIS_BIN", "QGIS_PROCESS", "HISTORY_DIR"):
        v = globals()[k]
        print(f"{k:13s} {v}   {'(exists)' if v and os.path.exists(v) else '(MISSING)'}")
