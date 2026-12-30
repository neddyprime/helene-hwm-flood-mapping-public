# Review decisions

The code flags questionable data, and a person decides. The run always finishes. To repeat it with other decisions,
edit the decisions file and run the basin again. The settings go in `"set"` in `<qgz name>.basin.json`
(see [`BASIN_QGZ_GUIDE.md`](../BASIN_QGZ_GUIDE.md)):

| Setting | Value in version 5.2 | What it does |
|---|---|---|
| `decisions_file` | path to a CSV | Decisions on cross-sections and high-water marks. Columns: `kind` (`xs` or `hwm`), `layer`, `id`, `name`, `value_ft`, `decision`, `reason`, `decided_by`, `date` |
| `xs_screen_ft` | 1000 | Flags cross-sections that look attached to the wrong stream and writes them to `XS_Review.csv` |
| `auto_exclude` | 0 | Marks that fit badly are flagged only. With 1 (v5), the worst mark of a section is left out automatically |
| `sigma_set` | `"v5.1"` | Mark error SD: the stated accuracy divided by 1.96, and 1.0 ft for Poor and Very Poor |
| `fill_strips` | 1 | The lower-confidence maps also cover the narrow strip where they meet the standard maps |

Decisions for a cross-section are `keep` or `leave out`. For a mark they are `keep`, `leave out`, `other creek`
(the mark is on a creek with no flood study), `assign to <path>` or `assign to <path> at <station, ft>`.

A cross-section is flagged when all three hold:

1. It is named for another stream in the network within `xs_screen_ft`.
2. That name is not the usual one among the cross-sections of the path it is attached to.
3. Its 1% level is out of order with its neighbors.

Often such a line is one piece of a cross-section that the FIS stores in several touching pieces, and another piece
already crosses the right stream.

Each decision needs a reason and the name of the person who made it. The code checks `value_ft` (the 1% level or the mark
elevation) against the data and stops if it does not match, so a decision is not applied to a different feature. What is
left out stays in the output tables with a flag.