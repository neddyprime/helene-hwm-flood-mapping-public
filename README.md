# Hurricane Helene flood mapping from high-water marks

This is the code that maps the Hurricane Helene (September 2024) peak water surface and flood depth along
the streams of western North Carolina. It works from surveyed high-water marks (HWMs).

The current dataset is **version 5.2**. [`release_v52/RUN_GUIDE.md`](release_v52/RUN_GUIDE.md) explains how one command makes it from start to
finish, and [`docs/Version_5.2.md`](docs/Version_5.2.md) lists what is new. The file that does the mapping is `Helene_WSE_Kriging_v5.py`. In short:

> Helene WSE(s) = FIS 1% WSE(s) + r(s)

The effective FIS 1%-annual-chance profile is used as the trend. Only the residual r(s), which is how far
Helene stood above or below that profile at each HWM, is kriged along the stream network. The result is a
continuous water surface with a kriging standard deviation (SD) at every point. Subtracting the bare-earth
DEM gives depth. The output comes in two tiers. The main tier is where the kriging SD is 2 ft or less, and a
LowConfidence tier covers the rest.

[`docs/Kriging_Concepts.md`](docs/Kriging_Concepts.md) explains the concepts: the trend, the variogram,
kriging, leave-one-out checks and assumptions.

[`docs/Review_Decisions.md`](docs/Review_Decisions.md) explains the review step: the code flags questionable cross-sections
and marks, a person decides, and the decisions file lets a run be repeated.

## Getting started

1. **Install QGIS** (3.44 LTR was used). Its Python runs the scripts; nothing else needs installing for the core pipeline.
2. **Clone this repository**, or download it as a ZIP from GitHub.
3. **Tell the code where things are.** Copy `helene_settings.example.json` to `helene_settings.json` and set:
   * `data_root`: your Helene data folder, as a full path or relative to the repository folder (`Raw`, `Inputs`, `Results` ...);
   * `results_root`: where products go (default `<data_root>/Results`);
   * `qgis_bin`: only if QGIS isn't under `C:\Program Files\QGIS *`.
   You can also use the environment variables `HELENE_DATA_ROOT`, `HELENE_RESULTS_ROOT` and `HELENE_QGIS_BIN`.
   Check the result with `python helene_paths.py`, which lists each path and whether it exists.
   `helene_settings.json` is per machine and is not committed.
4. **Get the data.** The data are not in this repository. [`DATA.md`](DATA.md) lists every source with its owner,
   link, citation and size. `Helene_Get_Data.py status` shows what is missing, and `Helene_Get_Data.py all`
   downloads the small files from the owners' sites.
5. **Build a basin project and run it** (below).

### Running on Windows and macOS

The scripts need **QGIS's own Python**, because they import `qgis` and GDAL. Where the docs and docstrings
say `<QGIS python>`, use:

| Platform | `<QGIS python>` | `qgis_process` (found automatically) |
|---|---|---|
| Windows | `"C:\Program Files\QGIS 3.44.9\bin\python-qgis-ltr.bat"` (or the OSGeo4W Shell's `python`) | `...\bin\qgis_process-qgis-ltr.bat` |
| macOS | `/Applications/QGIS-LTR.app/Contents/MacOS/bin/python3` (the folder name depends on the QGIS build) | `qgis_process` in the same app bundle |
| Linux | `python3`, with the QGIS packages installed | `qgis_process` on the PATH |

Some notes on running across platforms:
* Paths in the code are joined with `os.path.join`. On macOS, set `data_root` in `helene_settings.json` to a
  normal POSIX path, for example `/Users/<you>/Helene`.
* On a Mac with no display (over SSH, for example), run `export QT_QPA_PLATFORM=offscreen` first.
* Drainage area uses GRASS through `qgis_process`. The official QGIS installers include GRASS on both Windows and macOS.
* The code was developed and run on Windows with QGIS 3.44 LTR. It hasn't been run end to end on macOS yet.
  QGIS 4 (Qt 6) hasn't been tested either.

## Workflow

### 1. Prepare a basin's inputs

Each basin is described by one QGIS project, `<Basin>.qgz`, plus `<Basin>.basin.json`. The project has
layer groups `Streams`, `XS` (FIS cross-sections with the 1% WSE), `HWMs`, `Structures` and `DEM`. There are
two ways to build it:

* **From county FIRM geodatabases:** run `Helene_Merge_County_FIRM.py` to merge the counties into one
  GeoPackage, then `Helene_Split_Basin_Inputs.py` to split it by watershed and write the `.qgz`.
* **From FEMA's National Flood Hazard Layer** (any state, including Tennessee): run `Helene_Get_Data.py nfhl`
  with a bounding box. It writes the GeoPackage and the `.qgz` in one step.
* **By hand in QGIS:** follow [`BASIN_QGZ_GUIDE.md`](BASIN_QGZ_GUIDE.md).

### 2. Run the basin

```bat
python-qgis-ltr.bat Helene_WSE_Run_Basin.py <Basin>.qgz
python-qgis-ltr.bat Helene_WSE_Run_Basin.py --batch <list.txt>
```

The wrapper does the following:
* fetches DEM tiles if asked (NC OneMap DEM03, with USGS 3DEP outside NC; `--dem-source`);
* builds the drainage-area raster;
* runs `Helene_Parameter_Analysis.py` when there are enough HWMs;
* picks or borrows the variogram (`models/FrenchBroad_v5_Variogram_Model.json`) and calibrates a borrowed one;
* runs v5 for the main and LowConfidence tiers;
* packages the product with `Helene_Results_Manager.py`.

### 3. Make the whole dataset

`release_v52/run_all.py` makes the version 5.2 dataset: maps, tables, checks, figures, QGIS projects and flood profiles. See [`release_v52/RUN_GUIDE.md`](release_v52/RUN_GUIDE.md).

## Layout

| Path | What is in it |
|---|---|
| `release_v52/` | Makes the version 5.2 dataset |
| *(top level)* | The mapping method, and the scripts that prepare and run a new basin |
| `models/` | The French Broad variogram, borrowed by basins with few marks |
| `qgis_tools/` | QGIS projects that hold every product |
| `docs/` | Notes on the method, the review decisions and version 5.2 |

### Top-level scripts

| Group | Scripts |
|---|---|
| Method | `Helene_WSE_Kriging_v5.py`, `Helene_Stage_Calibration.py`, `Helene_Stage_Model_Fit.py`, `Helene_Pit_Mask.py` |
| Running a basin | `Helene_Get_Data.py`, `Helene_Merge_County_FIRM.py`, `Helene_Split_Basin_Inputs.py`, `Helene_WSE_Run_Basin.py`, `Helene_Parameter_Analysis.py` |
| Packaging and settings | `Helene_Results_Manager.py`, `Helene_Doc_Print.py`, `helene_paths.py` |

## Requirements

Most scripts run in **QGIS's own Python**, from `python-qgis-ltr.bat` or the QGIS Python console. They were
developed on QGIS 3.44 with Python 3.12. That environment supplies `qgis`, `PyQt5`, GDAL (`osgeo`), NumPy, SciPy,
Shapely and Matplotlib. The statistics workbook also needs `openpyxl`.

`requirements.txt` lists the third-party packages for anyone setting up a standalone environment.

## Data

This repository contains no data. [`DATA.md`](DATA.md) says where each input comes from, who owns it, how to cite it
and where it goes. `Helene_Get_Data.py` downloads it from the public sources. The data folder (`data_root` in
`helene_settings.json`) has the subfolders `Raw`, `Inputs`, `Results` and `Catalog`; every location comes from `helene_paths.py`.

The high-water marks and a flood study are enough to map a basin. To repeat version 5.2 exactly,
`release_v52/run_all.py` also needs prepared inputs that are not a public download (see the last part of `DATA.md`).

The scripts in `release_v52/records` and `release_v52/creeks/variogram_records` are kept as a record of tests; they
read test folders that are not part of the release.

## Citation

Please cite the code and the dataset separately:

* **Code:** Gardiner, N.: Helene Flood Mapping: peak water-surface elevation and depth from USACE high-water marks,
  version 5.2, Zenodo [code], <https://doi.org/10.5281/zenodo.25801821>
* **Dataset:** Gardiner, N.: Hurricane Helene peak water-surface elevation and depth in western North Carolina,
  version 5.2, Zenodo [data set], <https://doi.org/10.5281/zenodo.25801083>

## License

The code is under the [MIT License](LICENSE). The data sources have their own terms.
