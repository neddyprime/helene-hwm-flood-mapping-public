# Running the Helene WSE analysis (v5) on a new basin

`Helene_WSE_Run_Basin.py` runs the whole analysis from one QGIS project (`.qgz`) and writes a finished product folder, the same kind as the version 5.2 products.

```
<QGIS python> Helene_WSE_Run_Basin.py <Basin>.qgz
```

* **Quick check first:** add `--profiles-only` to check the inputs in seconds. It builds the profiles and the cross-validation but no grids.
* **Several basins:** `--batch basins.txt`, one `.qgz` path per line.

The wrapper starts from general default settings. The settings that made the version 5.2 dataset are in `release_v52/run_basin.py`; the main ones are explained in [`docs/Review_Decisions.md`](docs/Review_Decisions.md). To use them for a new basin, put them under `"set"` in the settings file below.

## How to build the basin .qgz

Put each input in a **layer-tree group** with the name below; capitalisation doesn't matter. Without groups, the wrapper recognises layers by their fields. Groups remove all doubt, and they are required when a project holds more than one candidate, for example two stream layers.

| Group | Layer(s) | Required fields (FIRM database names work as-is) |
|---|---|---|
| `Streams` | **one** line layer: the stream centerline network (`V_E_Streamcntrlines` / S_Profil_Basln) | `SEGNAME` (or `WTR_NM`, `STREAM`, `NAME`): the stream name of each segment |
| `XS` | **one** line layer: the FIS cross-sections (`V_E_HydraCrossSection` / S_XS) | `WSEL1PCT`: the 1% WSE in ft NAVD88. Optional: `WTR_NM` (helps tie each XS to its stream) and `BED_ELEV`. Values ≤ 0 (e.g. -8888) are ignored |
| `HWMs` | **one** point layer: Helene high-water marks | `HWM_Elevat` (ft NAVD88). Optional: `HWM_Qualit` (Excellent, Good, Fair, Poor, Very Poor; "At Least This High" marks become lower bounds), `Stream`, `HWM_ID` |
| `Structures` | optional, any number: surveyed structures (`V_E_STRUC` from the county FIRM GDB) | `STRUC_ID`. Optional: `STRUCT_LID` (bridge, culvert, dam) |
| `DEM` | bare-earth DEM raster(s), ft NAVD88 | Local GeoTIFF or other GDAL files; basemaps (XYZ, WMS) are ignored. Several tiles or counties are fine |

* **Coordinate system:** keep the vectors in **EPSG:6543** (NAD83 / North Carolina, ftUS), like the FIRM data. Other CRSs are reprojected, but everything is computed in feet.
* **Extent:** the DEM must cover the floodplain, at least the cross-sections' full length plus a margin.
* **HWMs:** the whole statewide HWM file is fine. Marks far from the basin's streams are ignored automatically.
* **No DEM?** Leave the `DEM` group empty and run with `--fetch-dem`. The wrapper then downloads NC OneMap's statewide 3.125 ft DEM (DEM03) for the network extent, and a 100 ft version of a wider area for drainage area. Outside North Carolina (or where NC OneMap fails) it fills the gaps from USGS 3DEP, converted from metres to feet. Choose the source with `--dem-source auto|nconemap|3dep` (default `auto`).
* **No FIRM geodatabase?** (Tennessee, Virginia, or any state outside NC FRIS.) `Helene_Get_Data.py nfhl` downloads the streams (profile baselines), cross-sections and structures from FEMA's National Flood Hazard Layer for a bounding box and writes a ready-to-run `.qgz`:

  ```
  <QGIS python> Helene_Get_Data.py hwm --state TN --out <dir>/HWM_TN.shp
  <QGIS python> Helene_Get_Data.py nfhl --bbox -82.50,36.05,-82.30,36.20 --bbox-srs 4326 --dfirm 47171C --out <dir>/Erwin_NFHL.gpkg --qgz <dir>/Erwin.qgz --name Erwin --hwm <dir>/HWM_TN.shp
  ```

  `--dfirm` keeps one county study (optional). Cross-sections without a 1% WSE are dropped, and any datum other than NAVD88 is reported.

## Optional settings file: `<qgz name>.basin.json`

Put it beside the `.qgz`. For example, `LTR.basin.json`:

```json
{
  "name": "LittleTennessee_Franklin",
  "fetch_dem": false,
  "variogram": "auto",
  "structures": ["Raw/FIS_FIRM/Effective/NCFlood_Effective_Macon_GDB.gdb|layername=V_E_STRUC"],
  "set": {"sd_max": 2.0}
}
```

* `name`: the product and folder name. The default is the `.qgz` file name.
* `fetch_dem`: the same as `--fetch-dem`.
* `dem_source`: the same as `--dem-source` (`auto`, `nconemap` or `3dep`).
* `variogram`:
  * `auto` (default): the basin fits its own variogram when it has at least 60 HWMs. Otherwise it borrows the French Broad calibration (`models\FrenchBroad_v5_Variogram_Model.json`: the pooled model plus one per drainage-area class).
  * `fit` or `borrow` forces one of those.
  * A path loads any saved `Variogram_Model.json`.
* `structures`: structure layers to add without putting them in the `.qgz`, as `path|layername=...`. A relative path starts at the data folder.
* `set`: overrides any v5 parameter, the same as `--set key=value`. The parameters are listed in the `DEFAULTS` of `Helene_WSE_Kriging_v5.py`.

## What the wrapper does

1. Reads the inputs from the `.qgz` and prints what it found.
2. Uses the DEMs in the project, or fetches NC OneMap DEM03 (USGS 3DEP outside NC).
3. Builds a **drainage-area raster** (sq mi), with GRASS `r.watershed` on the DEMs averaged to 100 ft over the network plus 15 miles. The variogram classes need it (< 22, 22–87, > 87 sq mi).
   * Where a catchment runs past the DEM's edge, its area is a lower bound and is stored as a negative value.
   * For rivers entering from another state, that lower bound still puts a large mainstem in the right class whenever it exceeds 87 sq mi.
4. **Parameter analysis**, when the basin has at least **150 HWMs** within a mile of its streams. It runs `Helene_Parameter_Analysis.py` on the basin's own data before mapping.
   * **Adopted from the basin's own data:** only data-driven parameters: `krige_k`, `z_flag`, `z_exclude`, `struct_ratio`, `struct_test_dist`, `name_ratio`, `junction_snap` and `reversal_tol`. A value is adopted only when it differs from the French Broad default by more than 10%.
   * **Never changed:** `sd_max` (the 2 ft mapping standard, the same in every product), the variogram (already fitted in every run) and the numerical settings.
   * **Records:** the report goes to `07_Documentation/Parameter_Analysis` in the product. What was adopted is in `adopted_parameters.json`.
   * **Controls:** `--parameter-analysis report` runs it without adopting; `off` skips it. A `set` value always overrides an adopted one.
5. Chooses the variogram: fitted, or borrowed from the French Broad when HWMs are few.
   * **Failed fit:** a basin with enough marks whose fit still fails (too few marks close together on any one river) also borrows.
   * **Scaling:** a borrowed variogram is scaled to the basin's own HWMs by leave-one-out log score, after screening out marks with |z| > 4.
6. Runs `Helene_WSE_Kriging_v5.py` twice: the **main tier** (kriging SD ≤ 2 ft), then the **LowConfidence tier** (SD above 2 ft, only between HWMs).
7. Organises the product with `Helene_Results_Manager.py` into `Results\<name>_HeleneWSE_v5_<date>`. It contains:
   * depth, WSE and SD grids with seamless VRT mosaics and styles;
   * a QGIS project;
   * the HWM residuals and profile flags;
   * tables and long profiles;
   * the drainage-area raster;
   * a README;
   * the method documentation.

* **Run folders:** everything a run makes (downloaded DEMs, drainage-area raster, run folders, log) goes in `Results\_v5_runs\<name>\`, unless you give `--work`. The finished product sits beside it in `Results`, and the code folder is not changed.
* **Resuming:** every finished step is reused, so you can stop a run and start it again.
* **Changing inputs:** delete the run folders before re-running.

## Things to check in a new basin

* **Broken centerline networks** (common in preliminary FIRM GDBs): v5 builds one flow path per connected piece of each named stream.
  * **Pieces without HWMs or cross-sections:** a disconnected piece gets no profile and is not mapped.
  * **Main reach broken:** the HWMs on each side cannot inform each other, and the junctions (backwater) need the piece ends within `junction_snap` (180 ft).
  * **Quick check:** a profiles-only run. `Path_Summary.csv` lists every path with its length, cross-sections and HWMs, so it shows whether the long rivers came through as one piece.
* **Empty layers:** unsaved memory layers in a project have no features. Keep them out of the input groups.
* **DEM date:** a lidar DEM flown after Helene (e.g. QL1 2025) shows the post-flood ground (scour, deposition, debris removed). Depths are measured from that surface, not from the ground under the flood.

* **Few HWMs:** a borrowed variogram describes how Helene's residual varies along French Broad rivers. With few marks, the main tier covers only short reaches around each mark. The long profiles in `06_Long_Profiles` show where.
* **Residual sign:** HWMs can sit *below* the FIS 1% surface, as at Franklin on the Little Tennessee, where Helene ran 5–7 ft under the 1% level. The method handles either sign.
* **Quality ratings:** with the default `sigma_set`, "Very Poor" marks carry σ = 0.8 ft; "Poor" carries 1.36 ft. Version 5.2 uses `"sigma_set": "v5.1"`, which gives both 1.0 ft.
* **Pits and quarries:** a bare-earth DEM can contain closed pits, which map as extreme depth wherever the water reaches them. `Helene_Pit_Mask.py` delineates one from the DEM (set `SEED` to a point in it).
