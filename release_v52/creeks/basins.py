# Settings for each basin. v5 inputs and products are only read.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import glob, os
R = C51.V5PRODUCTS; V = C51.V5RUNS; HERE = C51.CREEKS
FBR = R + r"\FrenchBroad_HeleneWSE_v5_20261112"; C3 = (C51.RAW + r"\DEM\County_3ft"); WATC = C3 + r"\Watauga_QL1_2025_03ft_CountywideRaster.tif"; NMG = V + r"\NorthernMountains\_dem\dem03_tiles\dem03_gaps.vrt"
COUNTY = [rf"{C3}\{c}_Ground_3ft.tif" for c in ("Buncombe", "Henderson", "Madison", "Transylvania")]
B = {"NOL": dict(run=R + r"\Nolichucky_HeleneWSE_v5_20261114", name="Nolichucky", v="Nolichucky", dems=[WATC, NMG], fit=True, move={"905", "1183", "978", "984", "985", "1615", "1616", "1617"}, side={"1128", "1130"}),
     "PIG": dict(run=R + r"\Pigeon_HeleneWSE_v5_20261114", name="Pigeon", v="Pigeon", dems=[V + r"\Pigeon\_dem\dem03_tiles\dem03_gaps.vrt"], fit=True, move={"1643", "1755", "2102", "2103", "2104"}),
     "FB": dict(run=FBR, name="French Broad", v="FrenchBroad", dems=COUNTY, fit=True, move={"39", "860", "861", "882"}),
     "HAY": dict(run=FBR + r"\11_Haywood_Tributaries_v5", name="French Broad, Haywood tributaries", v="Haywood_FrenchBroadTribs", dems=[V + r"\Haywood_FrenchBroadTribs\_dem\dem03_tiles\dem03_gaps.vrt"], fit=False, move={"491"}),
     "WAT": dict(run=R + r"\WataugaElk_HeleneWSE_v5_20261114", name="Watauga/Elk", v="WataugaElk", dems=[WATC, NMG], fit=False, side={"2337", "2339"}, move={"2340", "2542", "2543"}),
     "TUC": dict(run=R + r"\TuckasegeeOconaluftee_HeleneWSE_v5_20261114", name="Tuckasegee/Oconaluftee", v="TuckasegeeOconaluftee", dems=[V + r"\TuckasegeeOconaluftee\_dem\dem03_tiles\dem03_gaps.vrt"], fit=False, move=set())}
def cfg(b):
    # side: marks that v5.1 used on the studied stream beside them, although they belong to a small creek that joins it (screening of 2026-12-29).
    c = dict(B[b]); c["side"] = c.get("side", set()); c["move"] = c["move"] | c["side"]; c["key"] = b; c["W"] = os.path.join(HERE, "work", b); os.makedirs(c["W"], exist_ok=True); firm = rf"{V}\{c['v']}\inputs\{c['v']}_FIRM.gpkg"
    c["da"] = rf"{V}\{c['v']}\DrainageArea_100ft_sqmi.tif"; c["dem100"] = rf"{V}\{c['v']}\dem100_for_drainage_area.tif"; c["streams"], c["xs"], c["structures"] = (firm, "streams"), (firm, "xs"), [(firm, "structures")]; c["county"] = []
    c["new_tiles"] = glob.glob(C51.SRC + r"\creeks\nolichucky_first_pass\dem03_new\dem03_*.tif") + glob.glob(C51.SRC + r"\creeks\work\dem03_new\dem03_*.tif")
    # The 100 ft grids downloaded from NC OneMap hold the ground level at the upper-left corner of each cell, not at its center
    # (found 2026-12-28). step0b_half_cell.py writes copies moved half a cell (50 ft west, 50 ft north). The county rasters are not affected.
    if b != "FB": c["da_v5"], c["dem100_v5"] = c["da"], c["dem100"]; c["da"], c["dem100"] = c["W"] + r"\DrainageArea_100ft_sqmi_centered.tif", c["W"] + r"\dem100_centered.tif"
    c["under"] = {"WAT": [WATC], "NOL": [COUNTY[2], WATC]}.get(b, [])      # county raster, used where there is no tile
    if b == "FB":
        I = FBR + r"\10_Input_Data"; c["da"] = I + r"\DrainageArea_100ft_sqmi.tif"; c["dem100"] = c["W"] + r"\dem100.tif"; c["county"] = COUNTY
        J = (C51.INPUTS + r"\FrenchBroad"); c["streams"] = (J + r"\FBR_V_E_Streamcntrlines_Network_Merge.shp", "FBR_V_E_Streamcntrlines_Network_Merge"); c["xs"] = (J + r"\FBR_S_XS.shp", "FBR_S_XS")
        c["structures"] = [(p, "V_E_STRUC") for k in ("Buncombe", "Henderson", "Madison", "Transylvania") for p in glob.glob((C51.RAW + rf"\FIS_FIRM\**\NCFlood_Effective_{k}_GDB.gdb"), recursive=True)[:1]]
    return c
