# Hurricane Helene flood profiles, dataset version 5.2

One PDF per county (12 counties, 681 sheets), in the layout of the profile panels of the Flood Insurance Studies (FIS). Every PDF starts with a list of streams, has bookmarks by stream and sheet, and ends with a table of the high-water marks.

## Sheet numbers
- **P sheets** (for example Buncombe 22P) carry the number and the station range of the panel in the county's FIS. The edition is the one used for our maps: effective for Avery, Buncombe, Haywood, Henderson, Jackson, Macon, Madison, and Transylvania; preliminary for Mitchell, Watauga, and Yancey; for Swain, panels 29P and higher are preliminary.
- **H sheets** (for example Buncombe 01H) show stations that no FIS panel covers, on streams with high-water marks. They are numbered by county and stream name.
- Creeks without high-water marks have no sheet. Their mouths hold only backwater from the larger stream, which the maps show. The report does not interpolate up creeks that have no marks.
- Stations are the ones published in the FIS. They are not consistent between counties.

## What is drawn
- Helene water surface with its 68 percent range (plus or minus 1 SD); dashed where the SD is greater than 2 ft (lower confidence).
- High-water marks (hollow dots; a cross where the mark was not used) with their HWM-IDs.
- 1% annual chance flood and cross sections: state digital data.
- 10%, 2%, and 0.2% annual chance floods: traced from the scanned FIS panels, or taken from the drawing in the preliminary studies. The estimated reading error is given on each sheet.
- Stream bed: state digital data where they agree with the FIS panel, otherwise traced from the panel. The legend and the source note name the source.
- Structure names follow the FIS panels; where a panel gives none, the digital data.
- Gauge names point to the gauge location.

## Limits
- The traced 10%, 2%, and 0.2% lines are left out where a panel does not agree with the digital 1% line. The sheet says so.
- Watauga County, Cove Creek (13P to 18P, 02H) and Brushy Fork (8P, 9P): the ground line in the preliminary study lies above its flood lines. It cannot be the stream bed and is left out.
- Flat Helene lines at the mouths of tributaries are backwater from the larger stream. The backwater ends where it meets the tributary's own flood profile (its fitted Helene surface where it has marks nearby, otherwise the 1% annual chance flood plus 1.8 ft).
- Marks 591 (Newfound Creek) and 647 (Reems Creek) are shown as not used.
- Lines that would cover less than 2 percent of a page are left out.
- Mapped rests shorter than 150 ft without marks have no sheet. Panels with very little mapped length and no marks are left out.
- Yancey 82P and 158P could not be read; those stations are on H sheets. Buncombe 13P and Transylvania 14P show another channel and are not used.

## Tables
- `Stream_Index.csv`: streams, sheets, and number of marks by county
- `Sheet_Index.csv`: every sheet with its station range and the sources of its lines
- `High_Water_Marks.csv`: every mark with its sheet, station, elevation, and rating (1,783 marks; a mark can be on more than one sheet). The 20 marks that belong to creeks with no flood study, or that lie beyond the end of a studied stream, are not listed here, and neither is mark 2053, which is at the level of Lake Junaluska and belongs to the lake. All but mark 1642 are in `Creeks_No_Flood_Study\Marks.csv`
- `FIS_Flood_Lines.csv`: the 10%, 2%, and 0.2% lines read from the FIS panels

## Code
`_Working\code`: `profiles_reaches.py`, `profiles_panels.py`, `profiles_draw.py`, `profiles_book.py` (run in this order). `profiles_trace.py` and `profiles_trace_corrections.py` are the scripts that read the scans. The traced lines are in `_Working\flood_profiles\panel_traces`.