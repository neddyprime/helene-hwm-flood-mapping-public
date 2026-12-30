"""One color (and marker) per study basin, for every figure in the paper. Okabe-Ito colorblind-safe palette.

    import sys; sys.path.insert(0, r"<this folder>")
    from basin_style import style, ORDER
    ax.scatter(x, y, **style("Pigeon"))          # color + marker

ORDER runs west to east; use it for boxplot and legend order. Okabe-Ito yellow is left for the gauge symbols
and black for text. Use the marker as well as the color wherever basins overlap (scatter plots).
"""
ORDER = ["Little Tennessee", "Tuckasegee", "Pigeon", "French Broad", "Nolichucky", "Watauga"]
COLOR = {"Little Tennessee": "#0072B2", "Tuckasegee": "#E69F00", "Pigeon": "#009E73",
         "French Broad": "#56B4E9", "Nolichucky": "#D55E00", "Watauga": "#CC79A7"}
MARKER = {"Little Tennessee": "P", "Tuckasegee": "s", "Pigeon": "^", "French Broad": "o", "Nolichucky": "D", "Watauga": "v"}


def key(name):
    """Basin for any name the project uses: 'Pigeon River', 'Tuckasegee/Oconaluftee', 'WataugaElk', ..."""
    n = name.lower().replace(" ", "").replace("_", "")
    for b in ORDER:
        if b.lower().replace(" ", "") in n: return b
    raise KeyError(name)


def style(name):
    b = key(name); return {"color": COLOR[b], "marker": MARKER[b], "label": b}
