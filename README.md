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
4. **Get the inputs** (see [Data](#data)). `Helene_Get_Data.py status` shows what is present and what is
   missing. `Helene_Get_Data.py hwm` installs the high-water marks (`--state NC|TN|VA`).
   `Helene_Get_Data.py nfhl` downloads FEMA flood-study inputs for any bounding box and writes a basin project.
   DEMs can be downloaded automatically with `--fetch-dem`.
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

No data is included. `release_v52/run_all.py` also needs the prepared inputs listed in its run guide (folder `Inputs/v5.1_Sources`), which are not in this repository. The scripts expect it under `data_root` (see Getting started), laid out as `Raw`,
`Inputs`, `Results`, `Catalog`. Every location comes from `helene_paths.py`. The scripts in
`release_v52/records` and `release_v52/creeks/variogram_records` are kept as a record of tests; they read test folders that are not part of the release.

| Input | Downloaded automatically? | Where it goes |
|---|---|---|
| Bare-earth DEM | Yes: `Helene_WSE_Run_Basin.py --fetch-dem` (NC OneMap DEM03; USGS 3DEP outside NC) | the run's `_dem` folder |
| Stream gauges, datums | Yes: `release_v52/gauges.py` (USGS NWIS, NOAA NWPS, VDatum) | cached by the script |
| High-water marks | Mostly: `Helene_Get_Data.py hwm` installs the USACE Nashville District [Final Hurricane Helene HWM Products](https://www.usace.army.mil/Helene/) package ([direct link](https://media.defense.gov/2025/Aug/08/2003775269/-1/-1/1/FINAL_HURRICANE_HELENE_HWM_PRODUCTS.ZIP/FINAL_HURRICANE_HELENE_HWM_PRODUCTS.ZIP)). The server may refuse scripted downloads. If it does, download the zip in a browser to `Raw/HWM/`, then run the command again | `Raw/HWM/HWM_StatePlane.shp` (NC State Plane ft, NAD83(2011)) |
| FIRM geodatabases (streams, cross-sections with `WSEL1PCT`, structures) | NC: not yet, download each county from [NC FRIS](https://fris.nc.gov/fris/Download.aspx?ST=NC) | `Raw/FIS_FIRM/Effective/NCFlood_Effective_<County>_GDB.gdb` |
| FEMA NFHL streams, cross-sections, structures (any state) | Yes: `Helene_Get_Data.py nfhl --bbox ...` ([NFHL map service](https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer)) | the `--out` GeoPackage, plus a `.qgz` |

Data sources:
* high-water marks surveyed after Hurricane Helene (USACE, 2025);
* FEMA / NC Floodplain Mapping Program FIS and FIRM geodatabases (effective and preliminary);
* NC county 3-ft bare-earth DEMs and the NC OneMap DEM03 and orthoimagery services;
* USGS NWIS and NOAA NWPS gauges, and NOAA VDatum.

## License

The code is under the [MIT License](LICENSE). The data sources above have their own terms.
