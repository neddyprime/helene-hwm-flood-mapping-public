# QGIS projects for version 5.2

Open these in QGIS 3.44 or later. All layers are read from this v5.2 folder with relative paths, so keep the folder together.

| Project | Contents |
|---|---|
| `Helene_v5.2_All_Basins.qgz` | Every layer of the six basins, the creeks with no flood study, and the context layers |
| `Helene_v5.2_Overview.qgz` | One depth, water-surface and SD layer per basin; opens faster |
| `Helene_v5.2_Creeks_No_Flood_Study.qgz` | The creek maps, creek lines and creek marks |
| `Helene_v5.2_Context.qgz` | Decisions on marks and cross-sections, all flood-study cross-sections, gauges, marks compared with roads and structures, exposed buildings |

Other projects:

- One project for each basin: `<Basin>/08_QGIS`
- The study-area figure, the basin summary and the ten example maps: `Figures/QGIS`

The Google base maps need an internet connection and are off when a project opens.

**Before you edit:** the layers are the released files, so an edit to a layer changes the dataset. To try something, first export the layer to a copy (right-click the layer, Export, Save Features As). Changes to colors, labels and layout are saved only in the project file. Rebuilding a project with the scripts in the repository folder `qgis_tools` overwrites such changes, so save your own version of a project under a new name.
