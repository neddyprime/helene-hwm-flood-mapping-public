# Where to get the data

This repository holds code and documentation only. The data belong to the agencies that publish them. `Helene_Get_Data.py` downloads most of them from the owners' own sites and puts each file where the scripts look for it.

## Quick start

Set the data folder in `helene_settings.json` first (see the README). Then run these with the Python that comes with QGIS:

```
Helene_Get_Data.py status       shows what is present, what is missing and which command gets it
Helene_Get_Data.py all          downloads the small files: marks, flood studies, boundaries, roads
Helene_Get_Data.py terrain      lists the size of the 2025 lidar rasters; add --yes to download them
```

Files that are already there are kept. If a download fails, the command prints the address and the place to save the file, so that it can be done in a web browser.

## Public sources

The folders are inside the data folder.

| Data | Owner | Command | Size | Folder |
|---|---|---|---|---|
| High-water marks | US Army Corps of Engineers (USACE), Nashville District | `hwm` (needs a browser, see below) | small | `Raw/HWM` |
| Flood-study databases: streams, cross-sections, structures | North Carolina Floodplain Mapping Program | `firm` | 140 MB | `Raw/FIS_FIRM` |
| County boundaries | North Carolina Geodetic Survey | `boundary` | 8 MB | `Raw/Boundaries` |
| Roads, 2024 | US Census Bureau | `roads` | 28 MB | `Raw/Roads` |
| Bare-earth lidar, 2025, seven counties, 3.125-ft cells | State of North Carolina, Spatial Data Download | `terrain --yes` | 37 GB zipped | `Raw/DEM` |
| Building outlines (building step only) | Federal Emergency Management Agency (FEMA) | `buildings` | about 160 MB | `Raw/Buildings` |
| Flood-study lines for any area in the country | FEMA, National Flood Hazard Layer | `nfhl --bbox ... --out ...` | varies | the file named with `--out` |
| Terrain tiles for a new basin | NC OneMap; US Geological Survey (USGS) outside North Carolina | `Helene_WSE_Run_Basin.py --fetch-dem` | varies | the run's `_dem` folder |
| Stream gauges and datums | USGS and the National Oceanic and Atmospheric Administration (NOAA) | `release_v52/gauges.py` | small | saved by the script |

`firm`, `roads`, `terrain` and `buildings` accept `--county Macon,Swain` to get fewer counties.

## Web pages and citations

Give the date on which you downloaded the data. Check each owner's page for its terms of use.

| Data | Web page | Cite as |
|---|---|---|
| High-water marks | <https://www.usace.army.mil/Helene/> | USACE (2025), Final Hurricane Helene HWM Products |
| Flood-study databases | <https://fris.nc.gov/fris/Download.aspx?ST=NC> | North Carolina Floodplain Mapping Program, Flood Risk Information System; name the county and the edition |
| County boundaries | [map service](https://services1.arcgis.com/YBWrN5qiESVpqi92/arcgis/rest/services/ncgs_state_county_boundary/FeatureServer) | North Carolina Geodetic Survey, State and County Boundaries |
| Roads | <https://www2.census.gov/geo/tiger/TIGER2024/ROADS/> | US Census Bureau (2024), TIGER/Line Shapefiles, All Roads |
| 2025 lidar | <https://sdd.nc.gov/DEM03> | State of North Carolina, Spatial Data Download, DEM03 countywide rasters, 2025 |
| Building outlines | [map service](https://services2.arcgis.com/FiaPA4ga0iQKduv3/arcgis/rest/services/USA_Structures_View/FeatureServer) | FEMA, USA Structures |
| National Flood Hazard Layer | [map service](https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer) | FEMA, National Flood Hazard Layer |
| Terrain tiles | [NC OneMap](https://services.nconemap.gov/secure/rest/services/Elevation/DEM03/ImageServer), [USGS](https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer) | NC OneMap, DEM03; USGS, 3D Elevation Program |

## Notes on single sources

**High-water marks.** The USACE server refuses downloads by a script. Run `Helene_Get_Data.py hwm` once: it prints the link and the folder. Download the zip in a web browser, save it there, and run the command again. The script then converts the marks to North Carolina State Plane feet.

**Flood-study databases.** Version 5.2 used the effective databases of Avery, Buncombe, Haywood, Henderson, Jackson, Macon, Madison, Mitchell, Swain, Transylvania and Yancey counties, and the preliminary databases of Haywood, Mitchell, Swain, Watauga and Yancey counties. The state revises these files. A database downloaded today can differ from the one used for version 5.2.

**Lidar.** The seven counties are Buncombe, Henderson, Macon, Madison, Swain, Transylvania and Watauga. The command checks the free disk space first, and continues where it stopped after an interruption. Afterwards, prepare the rasters with `release_v52/terrain/prep_post_dem.py`.

**National Flood Hazard Layer.** This service is often busy. The script tries several times. If it still fails, run the same command again later.

## What can be done with the public data alone

**Map a basin.** The high-water marks and a flood study are enough. `Helene_WSE_Run_Basin.py --fetch-dem` downloads the terrain. The README describes the steps.

**Repeat version 5.2 exactly.** `release_v52/run_all.py` also reads prepared files in `Inputs`, which are not in this repository and are not a public download. Most were made from the public sources above, for example the joined terrain and the merged flood-study lines. Some needed work by hand, for example the flood-profile lines traced from scanned pages of the printed studies. [`release_v52/RUN_GUIDE.md`](release_v52/RUN_GUIDE.md) lists the main folder of these files and says how each part was made.

A few scripts also read files that `Helene_Get_Data.py` does not download:

* county lidar rasters from before 2025 (`Raw/DEM/County_3ft/<County>_Ground_3ft.tif`, State of North Carolina), used by the example maps, the creek records and `Helene_Parameter_Analysis.py`;
* Microsoft building outlines, used to check the FEMA outlines (<https://github.com/microsoft/USBuildingFootprints>).
