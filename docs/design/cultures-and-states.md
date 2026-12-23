# Cultures, states and borders

Crate: `crates/rg-realms`. Picture and statistics: `crates/rg-pipeline/examples/realms_map.rs`.
Status: design; sections 6 and 7 are filled in as the code lands.

## 1. What goes in and out

`realms(RealmsInput, RealmParams, Edits) -> Realms`, on the **society grid** of `rg-settle` (256 cells per
cube-face edge, ~39 km on an Earth-sized planet), whatever the terrain resolution. The input is plain: heights,
lakes, drainage, Köppen classes, people per cell, habitability, and a list of towns. No dependency on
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
   it starts a family. Parents always come first in the list, which is the order `rg-names` needs.
4. **Spread**: all at once, each culture's cost divided by its expansionism. Foreign climate costs extra.
   Land with nobody on it has no culture.

## 4. States

1. **Seats**: every capital from the settlement list, plus lesser seats among the other large towns.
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

Edits come **before** the spread: the generated states grow around the edited land.

A state's id is the grid cell of its seat, so it does not depend on the order of generation. An edit that names a
state which the generator no longer founds brings that state back, seated at its cell.

## 6. Borders as lines

The grid is cut into triangles. A border runs from triangle to triangle between cells of different owners. Three
owners meet in at most one point per triangle, so every junction joins exactly three lines, and no line crosses
another. Each stretch between two junctions is **one** polyline, used by the territories on both sides: shared
edges match exactly by construction. Lines are smoothed with the junctions held.

Territories also cover a strip of coastal water, so that a consumer clips them with the real coastline instead of
showing a second, coarser coast. Every line says whether it is a border on land, a frontier (nobody on one
side), or a line in the water. Lines and rings are plain lists of unit vectors.
