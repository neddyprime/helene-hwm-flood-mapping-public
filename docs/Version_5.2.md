# Version 5.2: what changed and where it is in the code

Version 5.2 was accepted on 29 December 2026. It is made from start to finish by `release_v52/run_all.py`; see [`RUN_GUIDE.md`](../release_v52/RUN_GUIDE.md).

## Changes to the method since version 5

| Change | Where |
|---|---|
| Terrain is the lidar flown in 2025, after the flood, in all basins | `release_v52/terrain` |
| Mark error: stated accuracy divided by 1.96; Poor and Very Poor share 1.0 ft (0.30 m) | `sigma_set` in `Helene_WSE_Kriging_v5.py` (the value is called `"v5.1"`) |
| Cross-sections attached to the wrong stream are flagged, and a person decides | `xs_screen_ft`, `decisions_file`; [`Review_Decisions.md`](Review_Decisions.md) |
| Marks that fit badly are flagged, not removed. Marks left out or assigned to another stream are listed with a reason | `auto_exclude` = 0; `release_v52/decisions` |
| The backwater of a larger stream ends where it meets the tributary's own flood profile, not at the stream bed | `Helene_WSE_Kriging_v5.py`, "Revision of 2026-12-29" |
| Marks inside that backwater are also kriged with the marks of the larger stream. Distances follow both streams | `pool_marks` = 1; column `pool_path` |
| Narrow strips where the two sets of maps meet are filled | `fill_strips` = 1 |
| No cross-valley uncertainty term | `lateral` = 0 |
| Watershed-area grids moved half a cell to their correct position | `release_v52/make_inputs.py` |
| Creeks with no flood study: channels traced on 3-ft lidar, their own variogram, maps where the kriging SD is at most 3 ft (0.91 m) | `release_v52/creeks`, `run_creeks.py` |

## Mark decisions that are new in version 5.2

| Marks | Decision |
|---|---|
| 49, 385, 549, 1188 | left out |
| 1128, 1130, 2337, 2339 | assigned to creeks with no flood study |
| 122 | assigned to Ivy Creek |
| 627, 1642 | used again |

The reason for each is in `release_v52/decisions/Decisions_v5.2.csv`.

## Products added

- Flood profiles, one PDF per county, numbered like the flood-study panels, with an H series for reaches that have no panel (`profiles_*.py`). Reaches that show only backwater have no sheet. Buncombe sheet 73P shows where two studies with different station numbers meet.
- Checks of the marks, the profiles and the stated uncertainty (`quality_checks.py`, `sensitivity.py`, `marks_left_out.py`), and a hold-out test (`holdout_test.py`).
- Roads and structures near the marks (`roads.py`), and building exposure. Both are for a later paper and are not published with the dataset.
- `package.py`, which copies only the published files to a separate folder.

## Work not done

- The creek method uses one relation between flood height and watershed area. Calibrating it with rainfall in each watershed is an idea for later.
- A search for embankments in the lidar, to find roads that held back water, has not been made.
