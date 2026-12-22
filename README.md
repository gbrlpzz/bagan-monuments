# Bagan monuments: plan type, entrance, orientation

Table of the 2,834 numbered monuments in Pierre Pichard's *Inventory of Monuments at Pagan* (8 vols., UNESCO / EFEO, 1992–2001), with 1,916 traced plans and a viewer. The table can be used for any study of the site. A first use, a test of building orientation against celestial events, gave a null result.

Viewer: https://gbrlpzz.github.io/bagan-monuments/

Working draft, December 2026. The results have not been peer reviewed.

## Data

`data/bagan_monuments.csv`, one row per monument:

| Column | Meaning |
|---|---|
| `num`, `name` | Inventory number; name, where recorded |
| `volume`, `page` | Volume and page of the UNESDOC file |
| `type` | Type word used in the inventory |
| `plan_type` | Plan class, assigned by rule from the text |
| `entrance`, `entrance_from` | Side of the main entrance (E, N, W, S) and the evidence |
| `size` | Size class used in the inventory |
| `century`, `dated_by_inscription` | Century as given; most are estimates |
| `N_km`, `E_km` | Inventory grid, km |
| `lon`, `lat` | WGS84, fitted to 474 matched outlines, about 10 m |
| `coord_flag` | `ok`, or `conflict` where two readings differ |
| `turn` | Building axis, degrees clockwise from due east. Negative is north of east |
| `turn_source` | `plan` (north arrow of the survey plan) or `satellite` (building outline) |
| `arrow` | `figure`: printed degrees read by eye; `measured`: arrow angle read by program; `no figure`: vertical arrow without a printed angle, given as 0 in `turn_plan` and not used in `turn` |
| `turn_plan`, `turn_satellite` | Both values where available |
| `ns_m`, `ew_m`, `height_m` | Extent and height of mounds, for the grouped entries of volume 8 |
| `room_a_m`, `room_b_m` | Written size of the central room, shrine or core |
| `plan_w_m`, `plan_h_m` | Extent of the plan along and across the page axis, metres |
| `plan`, `plan_kind`, `plan_scale` | Reading of the plan: `checked`, `traced`, `partial` (part of the walls only); section or drawing from above; printed scale |

All 2,834 monuments are in the table. 2,817 have coordinates and 1,703 a measured direction. On 393 plans the arrow is vertical without a printed angle, and it is unclear whether these were measured. They are kept and marked `no figure`; for 50 of them `turn` comes from the satellite outline.

`data/north_arrows.csv` lists every arrow read, by volume and page.

### Plans

1,916 monuments have a traced plan, of which 398 show only part of the walls.

- `data/bagan_plans.geojson`: one feature per monument, polygons in local metres (x to the right of the page, y down).
- `plans/svg/`: the same plans, one SVG per monument, 1:200.
- `plans.json`: the same plans in the form the viewer reads.

Plans are drawn as on the page; to set a plan to true north, rotate it by `turn`. They were traced by program from 1,130-pixel page scans and looked at once in contact sheets; 29 were redrawn and compared with the scan (`plan` = `checked`). Hatched walls are not traced. To download everything, choose Code, then Download ZIP.

## Results

1. Orientation follows the neighbourhood. Two buildings less than 30 m apart differ by 2.0° (median); at more than 1 km they differ as much as random pairs (8.5°). The 500 m square explains 53% of the variation (11% expected by chance), plan type 2%, century 1%.
2. Clusters share an axis. In 34 clusters (440 buildings, at least 8 each, linked at 60 m), buildings deviate 2.0° from the axis of their cluster, 5.3° when shuffled (p < 0.001). The cluster axes do not match sun or moon events: 9 of 34 lie within 1.5° of one, 11 expected by chance. `data/clusters.csv`, `code/clusters.py`
3. North entrances increase: 5 of 56 temples in the 12th century, 128 of 451 in the 13th (p = 0.01 with location held constant). Found while exploring, not a planned test.
4. The mean axis lies 5.0° north of east (95% range 3.7 to 6.4).
5. Null result: no celestial event attracts the axes of east-entrance temples (n = 364) beyond the local layout, at the front or the rear (41 events at each end, corrected p = 0.90).
- None of 31 subgroups (type, entrance side, century, size and combinations) favours a celestial event. Their means lie between 3.6° and 10.2° north of east. Three small differences from the neighbourhood remain after correction. Shrines with an entrance hall are turned about 2° further north, 13th-century temples about 1°. Monasteries with a central room are more uniform. `data/subcategory_tests.csv`
6. Sunrise at the Burmese New Year lies within the range of the mean. The number of temples facing it does not exceed the local expectation after correction.

![Difference in direction by distance](figures/neighbours.png)

Tests: `data/celestial_tests.csv`. Code: `code/celestial.py` (needs numpy, pandas, matplotlib, pyerfa, rasterio; downloads the Copernicus terrain model).

## Limits

- Pichard, "Note sur l'orientation des monuments en Asie du Sud-Est", *Aséanie* 23, 2009, has not been consulted yet. No claim of novelty is made.
- The survey does not state whether north is magnetic or true.
- Types and entrances are parsed from text and contain errors.
- Many monuments were rebuilt after 1995.

## Rights

- Source of the compiled facts: Pichard's inventory, https://unesdoc.unesco.org/ark:/48223/pf0000381685. Its photographs and text are © UNESCO / EFEO and are not included. The plans (`data/bagan_plans.geojson`, `plans/svg/`, `plans.json`) are tracings of its drawings, © UNESCO / EFEO, shown with credit and not covered by the licences below.
- `turn_satellite`, and the fit behind `lon` and `lat`, use OpenStreetMap outlines, © OpenStreetMap contributors, ODbL.
- Terrain: Copernicus GLO-30. Font: Inter, SIL Open Font License.

## Licence

The files in `data/` are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (`LICENSE`), except the values derived from OpenStreetMap, which are under the [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/): `turn_satellite`, `turn` where `turn_source` is `satellite`, and `lon` and `lat`. The inventory grid, `N_km` and `E_km`, is under CC BY 4.0.

The licence covers the compilation, not the drawings, photographs or text of the inventory, nor the tracings of its drawings. The code (`code/` and the viewer, `index.html`) is under the MIT licence (`code/LICENSE`).

Please cite: Gabriele Pizzi, *Bagan monuments: plan type, entrance, orientation*, 2026, https://github.com/gbrlpzz/bagan-monuments
