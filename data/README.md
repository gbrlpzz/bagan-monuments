# Bagan monuments data set

One row per numbered monument in Pierre Pichard's *Inventory of Monuments at Pagan* (8 vols., UNESCO / EFEO, 1992–2001).

| File | Content |
|---|---|
| `bagan_monuments.csv` | All monuments, one row each |
| `bagan_plans.geojson` | Traced plans as polygons in local metres (x to the right of the page, y down), one feature per monument |
| `../plans/svg/` | The same plans as SVG, one file per monument, 1:200 |

## Columns of `bagan_monuments.csv`

| Column | Meaning |
|---|---|
| `num` | Inventory number |
| `name` | Name, where checked |
| `volume`, `page` | Volume and page of the UNESDOC file (not the printed page) |
| `type` | Type word used in the inventory |
| `plan_type` | Plan class, assigned by rule from the plan description |
| `entrance` | Side of the main entrance: E, N, W, S |
| `entrance_from` | Evidence: hall or only door; side the image faces; side opposite the closed wall |
| `size` | Size class used in the inventory |
| `century`, `dated_by_inscription` | Century as given; most are estimates |
| `N_km`, `E_km` | Inventory grid, kilometres |
| `lon`, `lat` | WGS84, from the grid by a fit to 474 matched outlines; about 10 m |
| `coord_flag` | `ok`, or `conflict` where two readings differ |
| `turn` | Building axis, degrees clockwise from due east. Negative is north of east |
| `turn_source` | `plan` (printed north arrow), `satellite` (outline), empty if unread |
| `arrow` | `figure`: printed degrees read by eye; `measured`: angle of the arrow, read by program |
| `turn_plan`, `turn_satellite` | Both values where available |
| `room_a_m`, `room_b_m` | Written size of the central room, shrine or core |
| `plan` | `checked`: redrawn and compared with the scan; `traced`: traced by program and looked at once; `partial`: only part of the walls; empty: none |
| `plan_kind` | `solid` for walls in section, `line` for drawings from above |
| `plan_w_m`, `plan_h_m`, `plan_scale` | Extent of the traced plan and its printed scale |

## Accuracy

- Printed figures were read by eye for all arrows up to 6° and for all arrows leaning west. Larger angles were measured by program. Against 666 printed figures the program is within 2° for 89%; the largest errors were near vertical and have been replaced.
- Against 413 satellite outlines the median difference is 2.3°.
- 385 vertical arrows without a printed figure are kept as `no figure` (0 in `turn_plan`) but not used in `turn`, because they may be a drawing convention.
- The survey does not say whether north is magnetic or true. The difference was about 0.7° at the time.
- The inventory scans are 1,130 pixels wide per page. Details below about 5 cm (1:100) or 10 cm (1:200) are not resolved.
- Walls shown hatched, as ruined or reconstructed, are not traced. `partial` marks plans that show only some of the walls, because the building is ruined, the walls are hatched, or the tracing took only one part.
- Plans are drawn as on the page. To set a plan to true north, rotate it by `turn`.

## Rights

- Compiled values: CC BY 4.0, Gabriele Pizzi. Values derived from OpenStreetMap outlines (`turn_satellite`, satellite `turn`, `lon`, `lat`): ODbL 1.0.
- Outlines used for `turn_satellite`: © OpenStreetMap contributors, ODbL.
- Plans (`bagan_plans.geojson`, `../plans/svg/`) are tracings of drawings © UNESCO / EFEO, credited here and not covered by the licences above.
