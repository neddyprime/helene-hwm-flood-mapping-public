r"""
release_config.py -- every folder used by the version 5.2 scripts. The data folder and QGIS come from helene_paths.py
(helene_settings.json beside it, or environment variables).

    HELENE_RELEASE_PARENT   the folder that holds, or will hold, the release folder "v5.2". Default: <results_root>.
                            Set it to another folder inside the results folder to make a complete test copy;
                            the released files are then not touched.

    SRC      <data_root>\Inputs\v5.1_Sources   prepared inputs of this release (2025 terrain, creek channels, variograms ...)
    B        the release folder                 W   its _Working folder (inputs, runs, logs)
"""
import json
import os
import sys

CODE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(CODE)
if REPO not in sys.path:
    sys.path.insert(1, REPO)
import helene_paths as HP                                                      # noqa: E402

_n = lambda p: os.path.normpath(p)
HOME, RESULTS, RAW, INPUTS = _n(HP.DATA_ROOT), _n(HP.RESULTS_ROOT), _n(HP.RAW), _n(HP.INPUTS)
PARENT = _n(os.environ.get("HELENE_RELEASE_PARENT") or RESULTS)
B = os.path.join(PARENT, "v5.2")
W = os.path.join(B, "_Working")
REL = os.path.relpath(B, RESULTS).replace("\\", "/")                           # the release folder as seen from the results folder
SRC = os.path.join(INPUTS, "v5.1_Sources")
V5RUNS = os.path.join(SRC, "v5_inputs", "runs")                                # flood-study lines, terrain tiles and drainage areas prepared by Helene_WSE_Run_Basin.py for v5
V5PRODUCTS = os.path.join(SRC, "v5_inputs", "products")                        # settings, mark tables and input grids of the v5 products
TERRAIN = os.path.join(SRC, "terrain_2025")
CREEKS = os.path.join(W, "creeks")
PROFILES = os.path.join(W, "flood_profiles")
PANELS = os.path.join(SRC, "flood_profiles", "panel_images")


def current(source):
    """The place where an input is now. Run records keep the folder that was used at the time of the run."""
    old = os.path.join(RESULTS, "_v5_runs")
    s = source.replace("/", "\\")
    return V5RUNS + s[len(old):] if s.lower().startswith(old.lower() + "\\") else source


def terrain_2025():
    """2025 lidar rasters by basin: FB, TUCK, LTR."""
    with open(os.path.join(TERRAIN, "terrain_2025.json"), encoding="utf-8-sig") as fh:
        return {k: [os.path.join(TERRAIN, f) for f in v] for k, v in json.load(fh).items()}


def environment():
    """Environment for every step, so that all scripts agree on the folders."""
    e = dict(os.environ, HELENE_DATA_ROOT=HOME.replace("\\", "/"), HELENE_RELEASE_PARENT=PARENT, HELENE_RELEASE_REL=REL, PYTHONIOENCODING="utf-8")
    e["PYTHONPATH"] = os.pathsep.join([CODE, REPO] + [p for p in [e.get("PYTHONPATH")] if p])
    return e


if __name__ == "__main__":
    for k in ("HOME", "RESULTS", "B", "REL", "W", "SRC", "TERRAIN", "V5RUNS", "V5PRODUCTS", "REPO"):
        print(f"{k:8s} {globals()[k]}   {'(exists)' if k == 'REL' or os.path.exists(globals()[k]) else '(not there yet)'}")
