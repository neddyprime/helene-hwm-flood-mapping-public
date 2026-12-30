# Running version 5.2 from start to finish

`run_all.py` makes the whole release: maps, tables, statistics, figures, QGIS projects and flood profiles. It runs 17 steps in order and stops if one fails.

## Commands

Open PowerShell in this folder (`release_v52`). First set where QGIS is installed, once per window:

```powershell
$qgis = (Get-ChildItem "$env:ProgramFiles\QGIS*\bin\python-qgis-ltr.bat" | Select-Object -Last 1).FullName
```

The data folder is set once, in `helene_settings.json` in the repository folder. Release folders in the commands are relative to its results folder.

List the steps:

```powershell
& $qgis run_all.py --list
```

Make a complete test copy in another folder. The released files are not touched:

```powershell
& $qgis run_all.py --release-parent My_Test
```

Compare the test copy with the release:

```powershell
& $qgis compare_releases.py v5.2 My_Test\v5.2
```

Run the release itself again. Without `--release-parent` the scripts write to `Results\v5.2`:

```powershell
& $qgis run_all.py --fresh
```

| Option | Meaning |
|---|---|
| `--only gauges,checks` | only these steps |
| `--from products`, `--to creeks` | from this step on, up to this step |
| `--basins Pigeon,Nolichucky` | the basin steps for these basins only |
| `--fresh` | move the earlier results of the chosen steps to `_Working\superseded\pipeline_<date>` and compute them again. Without it, finished runs are kept and an interrupted run continues |
| `--release-parent <folder>` | write to `<folder>\v5.2`. The folder must be inside `Results` |

The output of every program is in `_Working\logs\pipeline`. `pipeline_log.csv` there lists each program with its result and time. `_Working\code_used` holds a copy of the code that made the release.

## Steps

| Step | Makes | Main scripts |
|---|---|---|
| setup | folders, fixed files, decisions, copy of the code | `run_all.py` |
| inputs | pit patch, French Broad network, watershed-area grids | `fix_pits.py`, `make_inputs.py` |
| channels | creeks with no flood study: channels and traced lines | `creeks\step0` to `step3c` |
| profiles | water-surface profile of every studied stream | `run_basin.py <basin> t5 profiles` |
| maps | depth, water-surface and SD grids | `run_basin.py <basin> t5 standard`, `lowconf` |
| products | one folder per basin | `make_product.py` |
| creeks | creeks with no flood study | `run_creeks.py`, `package_creeks.py` |
| gauges | gauge comparison, mark tables, `Helene_HWM.gpkg` | `gauges.py`, `hwm_stations.py`, `gauges_final.py`, `hwm_database.py` |
| checks | quality checks, roads, marks left out, flags | `quality_checks.py`, `quality_alone.py`, `roads.py`, `marks_left_out.py`, `mark_errors.py`, `error_histograms.py`, `note_flags.py` |
| sensitivity | main settings slightly lower and higher | `run_basin.py ... key=value`, `sensitivity.py` |
| holdout | marks withheld in groups, variograms fitted again, errors at the withheld marks | `holdout_test.py` |
| buildings | building exposure | `release_files\Buildings\scripts` |
| figures | paper figures and example maps | `release_files\Figures` |
| qgis | QGIS projects | `..\qgis_tools`, `release_files\Figures\QGIS` |
| flood_profiles | one PDF per county | `profiles_capture.py`, `profiles_station_systems.py`, `profiles_reaches.py`, `profiles_panels.py`, `profiles_draw.py`, `profiles_book.py` |
| summary | statistics workbook and README files | `paper_numbers.py`, `statistics_workbook.py`, `readme_files.py` |
| verify | checks that the profile runs equal the map runs | `verify_backwater.py` |

## Making the published copy

`package.py` copies the files that are published to `<release>_Distribution`. The release folder keeps everything. Working files, the building and road analyses, raw gauge downloads and the mark database `Helene_HWM.gpkg` are not copied; `_Not_in_Distribution.csv` lists them. The survey itself is not republished; it is cited as USACE (2025). `--list` shows what would be copied and copies nothing.

```powershell
& $qgis package.py v5.2 --list
```

## Marks inside backwater

Used marks inside the backwater pool of a studied tributary are also kriged with the marks of the receiving stream. Setting `pool_marks` in `Helene_WSE_Kriging_v5.py`: 1 is on, 0 is off. The column `pool_path` in `HWM_Residuals.gpkg` names the receiving stream.

## Folders and settings

- **Folders:** `helene_settings.json` in the repository folder (`data_root`, `results_root`, `qgis_bin`). `release_config.py` derives every other folder from it. Run `release_config.py` to see them.
- **Method:** the settings of each basin are in `run_basin.py`; the defaults are in `Helene_WSE_Kriging_v5.py`.

## Changes made by judgment

Every change that a person decided is a file, so it is applied again in each run.

| What | File |
|---|---|
| Marks and cross-sections left out or assigned to another stream | `decisions\Decisions_v5.2.csv` |
| Marks on creeks with no flood study | `decisions\Decisions_creeks_v5.2.csv`, and the `move` lists in `creeks\basins.py` |
| Lines read from the printed flood-study panels, with corrections made by eye | `Inputs\v5.1_Sources\flood_profiles\panel_traces` |
| Structures added to the profiles, bed lines left out | the lists at the top of `profiles_draw.py` and `profiles_panels.py` |
| Datums of historical gauges | `HWM_Tables\site_datums.csv` (starting copy in `Inputs\v5.1_Sources\release_seed`) |

The `decision` column of the mark table takes these entries:

| Entry | Effect |
|---|---|
| `leave out` | the mark stays in the data and does not shape the surface |
| `assign to <path>` | the mark belongs to this studied stream |
| `assign to <path> at <station, ft>` | the same, at this distance along the stream; for a mark whose nearest point is on the wrong side of a dam |
| `other creek` | the mark belongs to a creek with no flood study |
| `keep` | records that a person looked at a flagged mark and kept it; the map does not change |

To change a decision, edit the file in `decisions` (not the copy in the release), then run `run_all.py --fresh`.

## Publish the dataset

`package.py` copies the files that are published to `v5.2_Distribution`. `make_upload.py` makes the zip files for the data repository from that folder, and writes the DOI into their README:

```powershell
& $qgis package.py v5.2
& $qgis make_upload.py v5.2_Distribution v5.2_Zenodo
& $qgis make_upload.py v5.2_Zenodo --doi 10.5281/zenodo.NNN
```

To publish an update, keep the earlier upload folder, make a new one, and list what changed. Only the listed files need to be replaced in the new version on the repository:

```powershell
& $qgis make_upload.py New_Upload --compare v5.2_Zenodo
```

## Prepared inputs

`Inputs\v5.1_Sources` (about 32 GB) holds what the steps read but do not make. Keep it with the data.

| Folder | Contents | Made by |
|---|---|---|
| `terrain_2025` | 2025 lidar rasters on the common grid | `Helene_Get_Data.py terrain` in the repository folder, then `terrain\prep_post_dem.py` |
| `watauga_gap` | Avery County tiles that v5 did not have | `terrain\watauga_fetch_tiles.py`, `watauga_build_terrain.py` |
| `creeks` | lidar tiles and the variogram for creeks with no flood study | records in `creeks\variogram_records` |
| `variograms` | the fitted variogram of each basin | `run_basin.py <basin> t5 profiles refit=1` fits them again, in a separate run folder |
| `stage_models` | height above the channel by watershed area | `Helene_Stage_Model_Fit.py` in the repository folder |
| `flood_profiles` | traced panel lines, panel images, reference list of reaches | records in `read_panels` |
| `gauge_downloads` | gauge records as downloaded | `gauges.py` |
| `buildings` | Microsoft building footprints for the check | v5 building analysis |
| `v5_inputs` | flood-study lines, terrain tiles, watershed areas, and the settings and mark tables of the working version v5 | `Helene_Get_Data.py`, `Helene_WSE_Run_Basin.py` |
| `release_seed` | basin outlines, 200-ft terrain and other fixed figure data | v5 figures |

The steps also read `Raw` and the other folders in `Inputs`. Nothing is read from earlier results. `run_all.py` never changes these folders and downloads nothing.

## What does not run by itself

- **Downloading data.** `Helene_Get_Data.py` in the repository folder does this; [`DATA.md`](../DATA.md) describes every source. The scripts in `terrain` are run by hand.
- **Reading the scanned panels.** This needed corrections by eye. The result is saved and used as input. The scripts in `read_panels` show how it was done.
- **The variogram for creeks with no flood study.** The scripts in `creeks\variogram_records` are the original test scripts, kept as a record. They read test folders that are not part of the release.
- **`Figures\README.md`, `QGIS\README.md` and `Flood_Profiles\README.md`** are fixed texts. Check the counts in them after a run with changed decisions.
- **New reaches in the flood profiles.** The traced lines refer to a fixed list of reaches. A stream that had no mapped reach before is added at the end of the list and gets H sheets; `profiles_reaches.py` prints its name.
