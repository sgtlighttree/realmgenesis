# Cultures, states and borders

Crate: `crates/rg-realms`. Picture and statistics: `crates/rg-pipeline/examples/realms_map.rs`.
Status: first version, tuned on seeds 1–3 of the terrain as of 2026-12-23. The app does not call it yet.

![Seed 2: cultures above, states below](img/realms/seed2.png)

Top: cultures (one hue per language family), hearths. Bottom: states. Solid line = border, dotted = frontier,
square = capital, dot = lesser seat, paler = vassal, grey = nobody's land.

```
cargo run -p rg-pipeline --release --example realms_map -- 1 seed1.png
cargo run -p rg-pipeline --release --example realms_map -- --compare 1 320 640
```

Environment variables for the example: `RG_RES`, `RG_CULTURES`, `RG_LESSER`, `RG_REACH`,
`RG_BOX=lat0,lat1,lon0,lon1`, and `RG_WORLDS=<dir>` to keep generated worlds between rebuilds.

## 1. What goes in and out

`realms(RealmsInput, RealmParams, Edits) -> Realms`, on the **society grid** of `rg-settle` (256 cells per
cube-face edge, ~39 km on an Earth-sized planet), whatever the terrain resolution. The input is plain: heights,
lakes, river stretches with their discharge, Köppen classes, people per cell, habitability, and a list of towns. No dependency on
`rg-settle` or `rg-pipeline`; the adapter is in the example.

Out: a culture and a state for every cell, the lists of cultures and states, and the borders as lines.

## 2. The shared engine: travel cost

Everything spreads by the same search (multi-source Dijkstra over the grid, whole seconds, ties to the lower
node), as in Azgaar's Fantasy Map Generator. The idea is taken from there; the code and the numbers are ours.
A step costs walking time by slope and ground. On top come **crossing costs**, put exactly where a natural
border should lie: entering or leaving the cells of a large river, and climbing over a ridge crest. Two realms
that arrive on either side of such a line at roughly the same time both stop there, so the border settles on it.
Smooth noise on the cost keeps the 8-neighbour lattice from showing as straight or octagonal borders.

## 3. Cultures

1. **Hearths**: the most peopled districts, spaced by travel time, with some luck tied to the place.
2. **Way of life** from the land around the hearth: farmers, river people, seafarers, highlanders, nomads,
   woodlanders. It decides which ground is cheap, and only seafarers cross much water.
3. **Relatedness**: hearths are taken in order. A hearth close to an earlier one usually descends from it, and
   the travel time between them says how closely (dialect, sister, cousin, as in `rg_names::Distance`). Otherwise
   it starts a family. A family holds at most a quarter of all cultures. Parents always come first in the list, which is the order `rg-names` needs.
4. **Spread**: all at once, each culture's cost divided by its expansionism. Foreign climate costs extra.
   Land with nobody on it has no culture.

## 4. States

1. **Seats**: every capital from the settlement list, plus as many lesser seats among the other towns: by luck,
   by size, and most of all by distance from the seats already there. A lesser state left with under 8 cells
   (unless it has its island to itself) is dissolved.
2. **Spread** from the seats over travel cost, divided by the state's strength (its seat's size and luck). Foreign
   culture costs more, empty land much more. Each state has a **reach** beyond which it can't hold land. What nobody
   reaches, or where hardly anybody lives, is **unclaimed frontier**.
3. **Sea**: a state may cross narrow water. Open sea is limited per hop, so no state jumps an ocean.
4. **Settling the borders**: cells flip to the owner most of their neighbours have, where a neighbour across a river
   or crest counts for less. This shortens ragged lines and pulls them onto natural ones.
5. **Pieces**: a part not joined to its seat stays only if it is overseas and holds a town (listed in
   `State::overseas`) or was painted. Other scraps go to the neighbour around them.
6. **Vassals**: a small state mostly enclosed by a much larger one of the same culture becomes its vassal. It keeps
   its own borders.

## 5. Editing

Hand edits are **committed data, stored apart from the generated result** (`Edits`), as shapes on the sphere and not
as cells, so they survive a rerun, other terrain and another grid. In order of strength:

1. **Paint** (brush strokes and polygons, the last one wins): this land belongs to state X, or to nobody.
2. **Claims** (polygons per state): land in one claim belongs to the claimant. Where claims overlap, the nearest
   settlement of a claimant decides (the tcotg rule, `docs/lineage/roadmap-v2-tcotg-era.md`).
3. Generated borders, or fuzzy frontier everywhere else with `RealmParams::generated = false`.

Edits come **before** the spread: the generated states grow around the edited land. A state whose seat is painted
away starts from the closest land still open to it, so one stroke over a capital doesn't erase the state.

A state's id is the grid cell of its seat, so it does not depend on the order of generation. An edit that names a
state which the generator no longer founds brings that state back, seated at its cell.

## 6. Borders as lines

The grid is cut into triangles. A border runs from triangle to triangle between cells of different owners. Three
owners meet in at most one point per triangle, so every junction joins exactly three lines, and no line crosses
another. Each stretch between two junctions is **one** polyline, used by the territories on both sides: shared
edges match exactly by construction. Lines are smoothed with the junctions held.

Territories also cover a strip of coastal water, so that a consumer clips them with the real coastline instead of
showing a second, coarser coast. A line that follows a river is laid onto the river's own course (within one
cell; it hugs the river but does not copy its every bend). Every line says whether it is a border on land, a frontier (nobody on one
side), or a line in the water. Lines and rings (`Borders::rings`) are plain
lists of unit vectors, ready for the vector export.

## 7. Results, resolution 320

| | Seed 1 | Seed 2 | Seed 3 |
|---|---|---|---|
| Cultures (families) | 27 (13) | 26 (14) | 21 (14) |
| Land with a culture | 78% | 77% | 69% |
| States: great + lesser (vassals among them) | 38 + 38 (18) | 37 + 37 (20) | 34 + 34 (11) |
| Land / people held by a state | 70 / 97.9% | 68 / 97.9% | 55 / 95.0% |
| State size, M km²: least, median, largest | 0.02, 0.67, 5.98 | 0.02, 0.55, 8.41 | 0.02, 0.71, 6.62 |
| Parts overseas | 11 | 20 | 6 |
| State borders on a river or crest (lines drawn blindly) | 45% (17%) | 47% (18%) | 40% (16%) |
| Culture borders on a river or crest (blindly) | 40% (17%) | 40% (18%) | 32% (16%) |

Time: about 1.8 s on two cores for one planet.

Same seed at 320 and 640, realms matched one to one by shared land:

| | Seed 1 | Seed 2 | Seed 3 |
|---|---|---|---|
| Same culture, share of land / people | 91 / 91% | 86 / 84% | 83 / 88% |
| Same state (or frontier in both), share of land / people | 80 / 78% | 83 / 83% | 87 / 86% |

Capitals themselves agree on 74–76% (`docs/design/settlements.md` §5), so much of the rest probably comes from
there; we have not isolated it.

## 8. Where the numbers come from

Azgaar's generator (MIT) gave the method: spreading over cost from centres, ways of life from the land,
expansionism, foreign culture and empty land as extra cost. Its cost table was not copied and no code was ported.
Walking speed by slope is Tobler 1993, as in `rg-settle`. **Everything else is our choice, tuned by eye**: ground
factors, crossing hours for rivers (up to 60) and crests (up to 90), reach (480 h of travel), sailing, land per
culture, the hours that separate dialect, sister and cousin, and the vassal rule. None of it is checked against
historical state sizes.

## 9. For whoever wires it in

- **Names:** walk `cultures` in order; `parent` is `None` → `NameBook::add_culture`, otherwise
  `add_related_culture` with the same-named `Distance`. `languages` in the example does it. A state's `StateId` is
  a good name key.
- **Commit** the culture and state fields, both lists, the borders and `Edits` to the world file (ARCHITECTURE §5).
- **Ids are cells of the 256 grid.** They move if a capital moves to another cell after a terrain change. The edit
  then brings the old state back beside the new one: link them or ask the user.
- `Edits` finds an owner by id only; a shape follows neither the coast nor a moved town.

## 10. Known limits

- Cells are ~39 km: no enclave or border detail below that, and states of a few towns at the least.
- Borders are one moment in time: no history, wars, provinces or diplomacy.
- Dialects hardly ever appear (0, 1 and 0 on the three seeds), because hearths are kept far apart.
- Lesser states inside a large one come out as round patches.
- Cultures replace each other at a sharp line; there are no mixed regions or minorities.
