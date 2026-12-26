# Roads, sea routes, provinces, markers, trade, religions

2026-12-24. **§2-4 (roads, sea routes, travel times) are built; what differs from the text is in §1a. The rest is design only.** Stages 5-8 of `alive-world.md` (§10), which has the data model, ids, editing and file rules. FMG's methods are described in `docs/research/2026-11-02-alive-world-features.md` §4; here they are ideas only, no code is taken.

**Marks:** [S] = from a source I read, listed in §10. [own] = chosen by us, to be tuned by eye.

## 1. In short

- **Roads** connect neighbours, found by one travel-time search over the whole planet instead of one per pair. New roads prefer to follow old ones.
- **Sea routes** use the world's own winds: out and home take different times.
- **Travel times** come from the same costs, set so that a flat road gives the historical day's journey.
- **Provinces** are the realm method once more, inside each state.
- **Markers** come from what the terrain model already knows: arcs, steps in rivers, saddles, headlands.
- Everything runs on the 39 km society grid. It is right for *which* places are joined, and too coarse for the exact line. Lines are smoothed for drawing and are never offered as surveyed roads.

## 1a. Built (2026-12-24, s11)

Code: `crates/rg-routes` (`land`, `roads`, `network`, `lines`, `sea`, `travel`), `rg-pipeline/src/alive/ways.rs` (input, file), app `ui/ways.rs`. Where this section and §3-4 disagree, this one is right.

| Design | Built | Why |
|---|---|---|
| 39 km grid | 20 km for roads (`ROAD_RES`), 39 km for ships (`SEA_RES`) | towns stand about 100 km apart: three steps per road were too few |
| Main roads between seats first, towns joined to them | Neighbouring **towns** first (of three neighbours the two shorter ways; between states a way counts ×1.4), then main roads between seats of neighbouring states and from cities of 50,000 to the nearest main road, along what is there | on plains, seat to seat gave ruled lines of 900 km that passed the towns by |
| Shortcuts for detours over 2.2 | not needed | the way to the six nearest towns is 1.09 × the straight line (median), 1.47 at the ninth tenth |
| Existing road × 0.6 | main road × 0.8, off the road ÷ 0.6 | |
| - | `Land::effort`: slow noise in the ground, about ± 30% | without it, roads over plains follow the grid's eight directions |
| Ways over 40 days aren't built | 200 days for main roads | seats lie far apart |
| Pieces shared between roads | roads end at `Knot`s (towns and junctions), so no stretch is stored twice | simpler, same result |
| Crossing: from cell to cell over a river | where the drawn line crosses the river's own line (`land::crossing`: all roads are shifted by 2 cm, because they often turn exactly on a river); over and back again counts as none; within 1 km of a town the town has the bridge | |
| Sea route from harbour to harbour | from town to town: the way up the bay or river to the town (up to 45 km) counts at 3 knots | 316 of 18,000 trips came out shorter than the straight line |
| A route is dropped when changing ships takes < 15% longer | < 25% longer | |

Seed 1 at Normal: 133,000 km of main roads, 328,000 km of side roads, 116,000 km of trails; 508 bridges, 37 fords, 107 river ferries, 112 passes; 512 sea routes; 10 of 2,344 towns without a road. Ships make 86 km a day (median), and the slower direction takes 1.36 times as long. Time: 3.6 s on the cloud machine (aim was 3; not measured on the M1); names are made at the same time.

An edit changes the roads around it only: without one town, 6 of 4,193 roads differ, all within 2,000 km (`far_roads_stay_when_a_town_goes`).

**Known:** a pass exactly at a town or a fork isn't noted.

River boats came with stage 7, names of passes with stage 6, **roads by hand** with the polish after it: tool "Road" (click two towns; main road, road or path) and "Take away" (click a road). `RoadEdit::Build { from, to, class }` and `Remove { at, ends }`; taking one road away never cuts another.

## 2. How fast people travelled

| Mode | Source says | In the app, km per day |
|---|---|---|
| On foot, light load | ORBIS about 19 miles (30 km) [S1]. Armies: 30 km "might be on the high side for longer expeditions", 20 more realistic for several weeks [S2] | **30**; 20 for journeys over two weeks |
| Horse, routine | ORBIS 35 miles (56 km) [S1]. A king of England without his baggage: mean 24 miles (39 km) [S1] | **56** |
| Cart | English royal household with 10-20 carts: mean 15 miles (24 km) [S1]. ORBIS, routine vehicle: 22 miles (35 km) [S1]. British road freight in 1680: 24 miles (39 km) [S1] | **24** |
| Courier, changing horses | Roman messengers: median 67 km, range from the 50s to the 80s. 15th-century Europe 50-80 [S2] | **67** |
| Most journeys, 14th-century France | "between twenty and thirty miles" (32-48 km), 45 journeys (Boyer 1951, quoted in [S1]) | check for the above |
| Rowed river boat, military | 120 down, 50 up [S2] | not used directly |
| River goods boat | no speed found | **60 down, 25 up** [own]: half the military boat |
| Fleet under sail | 2-3 knots with a fair wind, 1-1.5 against [S3] | lower bound |
| Single ship under sail | 4-6 knots in open water and 3-4 along coasts, with a fair wind [S3*] | see §4 |

Journeys varied enormously: the same study finds 2 to 81 miles a day for the English kings, mean 15, median 13 [S1]. So the app rounds times: `about 5 days`, never `5.13 days`. JSON gets one decimal.

**Slope:** Tobler's walking speed, `6·exp(−3.5·|slope + 0.05|)` km/h, about 5 km/h on the flat; off the path × 0.6; on horseback × 1.25 [S4]. A 30 km day on the flat is then **6 hours of walking**, and the app counts days that way: hours ÷ 6. Horse and cart take the same hours × 30/56 and × 30/24.

## 3. Roads

### 3.1 One public travel cost

New crate `crates/rg-routes` (depends on `rg-geo`, `rg-tectonics`, `rg-climate`, `glam`, `serde`):

```rust
pub struct Ground { /* per node: height, land share, lake, discharge, Köppen */ }
/// Whole seconds from node a to its neighbour b (integers: the same on every machine).
pub fn walk_s(g: &Ground, a: usize, b: usize, on_road: bool) -> u32;
```

| Part of the cost | Factor |
|---|---|
| Distance ÷ Tobler speed, mean of both directions | as in `rg-settle` |
| Slope × 3, because a 39 km cell hides its hills | as in `rg-settle` [own] |
| Ice cap × 4; hot or cold desert, tundra, rainforest × 1.6 | as in `rg-settle` [own] |
| Without a road: ÷ 0.6 | [S4] |
| Crossing a river over 50 m³/s: + 1 h with a bridge or ford, + 3 h by ferry (over 2,000 m³/s) | [own] |
| Sea | not on foot: ferries only (3.4) |

`rg-settle` and `rg-realms` keep their own costs. Moving them over would change every town; do it only together with another change that does.

### 3.2 Which places get a road

FMG takes the neighbours of a Delaunay triangulation without the longest edges. On a planet with bays and mountains, neighbours in *travel time* are better, and one search gives them all:

1. Start a search (Dijkstra) from all seats of states at once. Every cell learns its nearest seat, the time, and the way back.
2. Where the areas of two seats touch, they are neighbours. The cheapest touching pair of cells gives the length of the way between them.
3. Among any three seats that are all neighbours, drop the longest of the three connections (the same thinning as the Urquhart graph).
4. The rest are **main roads**, shortest first. Each is searched again between its two ends, and a cell that already has a road costs × 0.6. So later roads join earlier ones, and trunk roads appear by themselves.
5. **Side roads:** every city and town without a road, largest first, is joined to the nearest point of the network *within its state*, or in any state if that is less than a third of the way.
6. **Shortcuts:** for each town and its 6 nearest towns: if the way by road is more than 2.2 times as long as the direct way, build the direct one. Without this the net is a tree and all travel runs through the capital. [own]
7. **Trails:** towns farther than 20 days from the network, and all of `Nomads`' land, get trails: no speed gain, thin dashes.

No road crosses the ice cap. A way that needs more than 40 days is not built. [own]

**By technology:** early farming has trails only; classical and later has main and side roads. Bridges need classical or later.

### 3.3 Bridges, fords, ferries, passes

Found while a road is laid, not placed by chance:

- **River crossing:** the road goes from one cell to the next over a committed `RiverSegment`. Below 50 m³/s nothing is noted; to 300 a ford in early times, else a bridge; to 2,000 a bridge; above it a ferry. [own]
- A river that is followed is not crossed: count only where the road comes out on the other side, or bridges appear at every bend.
- **Pass:** the highest point of a road between two river basins, when it lies at least 300 m above the lowest road point within 100 km on **both** sides. [own]

### 3.4 Ferries

After the roads: for every two road networks on different landmasses, the shortest water way between a town on each side. Under 100 km it is a ferry and joins the networks. Longer ones are left to ships. [own]

### 3.5 The drawn line

Paths on the grid turn in steps of 45°. For display and export:

1. Keep the ends, crossings, passes and junctions fixed.
2. Between them, drop every point whose removal changes the time by less than 2% and doesn't cross water.
3. Round the rest with a curve (the one of `river_lines::Reach`), one point per 10 km.
4. Check again: a point in the sea or in a lake goes back to the grid path.

Roads that share cells must share the smoothed line. So smooth the *network* piece by piece between junctions, not each road.

### 3.6 Data

```rust
pub struct Road {
    pub from: u32, pub to: u32,      // SettlementIds, the lower first: together the road's id
    pub class: RoadClass,            // Main, Side, Trail
    pub pieces: Vec<u32>,            // into Routes::pieces, in order
    pub km: f64,
    pub walk_h: f64,                 // pauses at crossings included
}
pub struct Piece { pub line: Vec<DVec3>, pub km: f64, pub walk_h: f64 }  // shared between roads
pub struct Crossing { pub at: DVec3, pub kind: CrossingKind /* Bridge, Ford, Ferry */, pub river: Option<u64> }
pub struct Pass { pub at: DVec3, pub height_m: f32 }
pub struct Routes { pub roads: Vec<Road>, pub pieces: Vec<Piece>, pub crossings: Vec<Crossing>, pub passes: Vec<Pass>, pub sea: Vec<SeaRoute> }

pub fn routes(g: &Ground, seats: &[u32], towns: &[TownAt], states: &CubeField<u16>, tech: TechLevel, edits: &RouteEdits) -> Routes;
```

- **Id in files:** `road:<from>-<to>`. It holds the ids of both ends, so a road follows its towns (tcotg's lesson).
- **Stored** as a chunk `alive.routes` (JSON, its own `version`), like the lists.
- **Edits** (built, see §1a): `Build`, `Remove`, later `Through { from, to, point }`. A road by hand is searched like any other; no free drawing in the first version.
- After painting a border, roads are made again (rule 5 depends on states). Cost of the whole step: aim for 3 s; one full search over 393,218 cells is the unit, and rules 1, 5 and 3.4 need a handful, rule 4 about 150 small ones.

## 4. Sea routes

**Speed from the wind.** `ClimateFields::wind_u` and `wind_v` give a monthly wind at 1°. For a step in direction `h` with wind `w`, by the angle between them:

| Wind comes from | Knots |
|---|---|
| behind (0-60°) | 5 [S3*] |
| the side (60-120°) | 3.5 [own] |
| ahead (120-180°) | 1.75 [own; the source gives fleets 1-1.5 and has single ships at about 2 or less, S3*] |

Below 2 m/s of wind: 2 knots. [own] A ship at open sea sails day and night (5 knots = 222 km a day), one that follows the coast 14 hours. Each harbour costs 8 h as in `rg-settle`. The figure in the gazetteer is the mean over the best six months; sea with ice in a month is closed in it.

**Two directions.** The cost isn't symmetrical, so every route is searched twice. Casson's own example: Alexandria to Rome could take five times as long as the way back [S3]. That is a story detail no fixed speed would give.

**Which routes.** Ports of the same sea (`Port::sea`):

1. Neighbouring ports by the search of 3.2, over water: coastal routes.
2. Cities above 50,000 people and all port seats: once more among themselves, open sea. [own]
3. Drop a route when changing ships on the way takes less than 15% longer. [own]

```rust
pub struct SeaRoute { pub from: u32, pub to: u32, pub line: Vec<DVec3>, pub km: f64, pub out_h: f64, pub home_h: f64, pub months: u16 /* bit per open month */ }
```

**Rivers:** a stretch counts as navigable from 150 m³/s [own], with the speeds of §2. A waterfall marker ends it: goods are carried past, + 1 day.

## 5. Provinces

`rg_realms::provinces(...)`, the method for states once more inside each state:

1. **How many:** `land ÷ 80,000 km²`, at least 1, at most the number of the state's towns above 5,000 people. A median state (0.83 million km²) gets 10. [own]
2. **Seats:** the state's seat first, then towns by population, each at least 60% of the mean spacing from the others.
3. **Areas:** a search from all seats over the state's cells with the border costs of `rg-realms`, so province lines follow the same rivers and crests. Detached parts with a town become provinces of their own.
4. **Lines:** `borders::trace` (needs `pub`), drawn thinner and dotted, from 6 km per point.

`ProvinceId(u32)` = the seat's town id. **Name:** the seat's name plus a word in the label (`Tesil Province`; `March of Tesil` at a frontier). An own name can be given by hand. Stored as `alive.province` (U16) and a list; painted with the same brush: `Paint<ProvinceId>`.

**Not for vassals inside a large state:** they are states already.

**Built (2026-12-24, s11):** `rg-realms/src/provinces.rs`, chunk `alive.province`, people version 5. Different from above: about half of the names are the province's own, in the state's language (`has_own_name`), or a map says "X PROVINCE" everywhere; the lines are dark and dashed, because light dots looked like trails; a second click on a state picks the province; paint has no "Nobody" (land in a state always belongs to a province). Paint of a province that doesn't exist yet founds it, paint over its seat ends it. Seed 1: 986 provinces in 70 states, median 76,000 km².

## 6. Markers

`rg-pipeline/src/markers.rs`. One rule for all: **a marker is a claim about the terrain, so it needs a reason in the terrain.** Each keeps its reason as text, shown when clicked.

| Marker | Where | Kept |
|---|---|---|
| **Volcano, arc** | on the upper plate, behind a convergent border (`boundary`, `margin` = active, `convergence_mm_yr`): highest cell at 180-275 km from the trench, where the middle half of Earth's arc volcanoes stand [S5] | one per 200 km of arc; Earth has 839 volcanic centres on 33,000 km, one per 39 km [S5], too many for a map |
| **Volcano, hotspot** | peaks of `seafloor::volcanoes` that reach above the sea | all above 1,000 m |
| **Hot spring** | within 60 km of a volcano, or on a divergent border on land | one per volcano at most |
| **Waterfall** | a step in the river's course: a stretch at least 4 times as steep, for its drainage area, as the medians of the three above and the three below | at 20 m³/s or more, 1 per 300 km of river |
| **Gorge** | a river cell with 1,000 m of relief around it | the 20 deepest |
| **Pass, bridge, ferry** | §3.3 | main roads |
| **Lighthouse** | coast point where the land takes up less than 35% of a circle of 60 km, on a sea route, within 80 km of a port | early modern or later, or any great port |
| **Inn** | along main roads outside towns, a day on foot apart (30 km) | shown from 1.5 km per point |
| **Mine** | old fold belts and arcs. **We have no ore model**: the reason says `Mountain belt; ore is invented` | few, off by default |

Numbers without [S] are own guesses. Notes for the builder:

- River steps: `k = slope × area^0.45`, compared as a ratio, so only the exponent's meaning matters. Research codes find such steps from a transformed profile and warn that errors in the heights look like steps [S6]. Our heights are cell averages 10-31 km wide, so a marker means "here the river falls steeply", not a known height. **No height of a fall is ever given.** A regional bake can find the exact place later.
- `trench` distance needs `Grid::nearest_source` from the convergent border cells of the *lower* plate. `crust` tells which side is oceanic; between two continents there is no arc.
- **Id** = kind and cell. Two of a kind in one cell can't happen. By hand: add, move, remove, name, note (`alive.lists`, kept as edits).
- Drawn as small symbols of our own (triangle, wave, bar…), no icon font. Same placement as town symbols.

**Built (2026-12-24, s11) as "landmarks"**, because the user places them too: `alive/landmarks.rs` (finding, edits), `alive/symbols.rs` (symbols as points, for the app and SVG), names are `Kind::Landmark` with `Landmark::key` (kind, cell, by hand) as id. What differs, and why:

- **Volcanoes** must stand 300 m above the lowest land within 40 km: a third of the spots at the right distance from a trench were hills. The one far from a trench must be an island (less than 25% land within 300 km), because its reason says so.
- **Waterfalls** from 2.5 times as steep and 60 m of drop per stretch, **gorges** from 300 m on both banks. Our rivers are smooth: 4 times and 1,000 m leave four falls and no gorge on a planet.
- **Lighthouses** below 42% land in the circle.
- **Bridges, ferries, waterfalls and gorges** are called after the town or river beside them where that name is still free, the rest have own names.
- **Inns and mines** aren't found: neither has a reason in the terrain. By hand there are castle, ruin, temple, battlefield, mine and "place", with a name and a note.
- A generated landmark that is moved counts as removed there and placed by hand here.
- The plates are Normal's (`World::normal.plates`, chunks `normal.plate_id/crust/boundary`), or a finer world would have other volcanoes.

Seed 1: 94 volcanoes, 29 hot springs, 10 waterfalls, 11 gorges, 72 passes, 129 bridges, 21 ferries, 23 lighthouses.

## 7. Trade

Enough to say *what comes from where and which roads are busy*, not an economy.

1. **Goods from the land** (about 14): grain, cattle, wool, horses, timber, furs, fish, salt, wine, oil, spices, cotton or silk, stone, metal (invented, as in §6). Each has a rule on Köppen group, land use, coast and height. Example: wine: `Cs*` or `Cfa`, below 800 m; furs: `Df*`; salt: dry coast or closed lake.
2. **Each town** offers the two or three goods strongest within two days, and lacks the ones it can't get there.
3. **Flow** between towns i and j: `people_i × people_j ÷ cost²`, only for goods one has and the other lacks. A plain gravity rule. [own]
4. **Cost per ton and km** follows the price edict of 301 CE: sea 0.00067, river down 0.0034, river up 0.0068, wagon 0.035 denarii per kg of wheat and km [S2]. **By land is 52 times as dear as by sea.** That one ratio puts the rich towns at harbours and river mouths.
5. Flows are added up along the network. Result: a number per road piece and sea route (line width), a rank and `known for` per town.

Trade changes nothing before it in the chain: towns don't grow from it. A second pass (trade → size of towns) would be more realistic and would make every town depend on every road. Left out on purpose.

**Built (2026-12-24, s11):** `alive/trade.rs`, chunk part `trade` of the people file version 5. What differs, and why:

- **River boats came first** (`rg-routes/src/boats.rs`), or the "down a river" price had nothing to go on: from each town within 12 km of a river of 100 m³/s or more down to the next one on it, not through rapids (over 1 m per km). 60 km a day down, 25 up, closed in months below 0 °C. They are part of `Routes::sea` (`river: true`), so journeys, cards and the gazetteer use them. Seed 1: 415 stretches.
- **19 goods**, each with a price, a need, and what is usual: a town is known for what it has *more of than others*, or every town would sell grain. Up to three, from the land within 75 km. Since 2026-12-26 there are 24, and what is dug comes from deposits (`rocks-and-ores.md`).
- **Each buyer spreads a fixed need** over all sellers, by `offer ÷ way³`, with the way from price and days (halved at 25 days). The plain gravity rule let the largest pairs grow without end.
- **The rank** counts what is sold, bought, or goes from one vehicle to another there. Goods that only pass by count a tenth, or tiny ports on a cape come first.
- Stored: rank, up to three goods sold and bought with the most important partner, and 0..1 per road and route.
- Shown: switch "Trade" (width of the ways), a town's card, "Known for" on a state's card, `trade` on roads and routes and `known_for` on towns in GeoJSON, wider lines in the SVG, gazetteer (`trade`, and a sentence in the summary).
- An edit far away can shift the figures a little everywhere; what towns are known for hardly changes (test: under 2% of towns).

## 8. Religions

1. **Folk religion:** one per culture family. Dialects and sisters share it, cousins keep it with half chance.
2. **Organised religions:** 2 + one per 100 million people, at most 8. Each is founded in a city with much trade, far from the others.
3. **Spreading:** a search from the founding city; days of travel (roads and ships included) × 1 within the own culture, × 1.5 in a related one, × 2.5 in a foreign one, + 5 days per state border. Reach drawn from a lucky range, so sizes differ. Where two meet, the faster one stands.
4. **Split:** the largest one may split along a culture or state border that lies far from its founding city.
5. **Stored** as `alive.religion` (U16, majority) and a list with the founding city, parent, and forms of belief. A share per cell is not kept: the majority map is what is shown.

All numbers [own]. Forms of belief come from the way of life (seafarers: sea and storm; nomads: sky). No real religions, no real names. The name is `Kind::Person` or the city's name in the founder's language.

**Built (2026-12-24, s11):** `alive/religion.rs`. As above, except:

- Founding cities are chosen by size with luck tied to the place, 3,000 km apart, not by trade.
- Reach 90–320 days of travel, times 0.2–1.6 by technology (early farmers have only old beliefs). With less, only 29% of people followed a founded one, too few for about 1300 CE; now about 60% on seed 1.
- The country follows the nearest town within 220 km, a third of that across a border. Further out the old ways stay.
- The largest splits when at least 15% of it follow from one foreign culture: that culture goes its own way.
- Names: `Kind::Religion`, a word of its own; the title comes from the belief ("Faith of", "Gods of", "Path of", "Teachings of"). Old beliefs are "Old Ways of the" people. A typed name with such a word in it stays as it is.
- By hand: found one in any town, end one, paint land (to it, or back to the old ways), rename.
- Shown: layer "Religions", cards, `_religions.svg`, `.geojson`, `.png` and id map, gazetteer.

## 9. Outlines only

**Military** (replaced by `alive-world-powers.md`, stage 8). People under arms = population × share × alert (1-3 by enemies next door). The share needs a source; I didn't look one up. Garrisons at frontier passes, bridges and seats of march provinces. Armies as markers, moved by hand; no simulation.

**Diplomacy.** One relation per pair of neighbours: allied, friendly, neutral, cold, hostile, at war; vassal and overlord exist already. Points: same culture +2, same religion +1, long natural border +1, long frontier −1, one much stronger −1, claims on each other's land −3, and luck. By hand it can be set for each pair; the matrix is the panel. It must come before the military step.

**Coats of arms.** Own generator, as text first: `party per pale azure and or, a tower argent`. Rule of tincture: no colour on colour, no metal on metal. The symbol comes from the seat: port → ship or anchor, river mouth → waves, mountain → peak, Highlanders → ram. Vassals carry the overlord's colours in a chief. **Pictures are drawn by us**: Armoria's charges have no licence we could rely on, and WappenWiki is non-commercial (research doc §7.4). Drawn as shapes, so SVG export works.

Each of these needs its own design before anyone builds it.

## 10. Sources

- **[S1]** Hall, J. R. (2026), "Travel Speed over the Longue Durée", *European Review of Economic History*, heag011. Read in full text. It quotes the ORBIS, Boyer (1951) and 1680 figures; I didn't open those originals.
- **[S2]** Scheidel, W. (2013), "The shape of the Roman world", Princeton/Stanford Working Papers in Classics. Full text, on results of ORBIS; notes 8, 22 and 24 carry the prices, marches and couriers.
- **[S3]** Casson, L. (1951), "Speed Under Sail of Ancient Ships", *TAPA* 82:136-148. The part on fleets and the notes read. **[S3*]**: single-ship figures seen only as a search extract of the same article.
- **[S4]** Tobler, W. (1993), NCGIA Technical Report 93-1. Formula and factors read as an extract of the original.
- **[S5]** Syracuse, E. M. & Abers, G. A. (2006), *G³* 7, "Global compilation of variations in slab depth beneath arc volcanoes". Abstract and extracts: 33,000 km of arc, 839 centres, trench distance 85-470 km, middle half 180-275 km.
- **[S6]** Gailleton et al. (2019), *Earth Surface Dynamics* 7:211; Schwanghart & Scherler, EGU 2017. Abstracts only.
- Looked for and not found: medieval sailing speeds, speed of river goods boats, spacing of bridges, share of people under arms.

## 11. Order of work and tests

| Stage | Steps |
|---|---|
| 5a | `rg-routes`: cost, main roads, side roads, drawn in the app. The picture Matt judges |
| 5b | crossings, passes, shortcuts, ferries, smoothing |
| 5c | sea routes with wind; travel times in the town window (`Tesil: about 5 days on foot, 3 by horse`) |
| 5d | gazetteer (`alive-world.md` §8.1) |
| 6a / 6b | provinces / markers |
| 7a / 7b | trade / religions |

| Test | |
|---|---|
| A flat road of 30 km takes 6 h on foot | within 2% (Tobler gives 5.95 h) |
| Seats on one landmass are all joined; no road cell lies in the sea | seeds 1-3 |
| The order of towns in the input doesn't change the network | |
| Going round: road length ÷ direct length has a median under 1.5; none of the 6 nearest towns above 2.2 unless no road can be built | |
| Bridges per 1,000 km of road: print, look, then fix a range | no source |
| With a steady west wind, east takes less time than west | synthetic sea |
| Every province is one piece or marked as detached; together they cover the state exactly | |
| No volcano between two continents; none farther than 470 km from a trench, except hotspots | |
| Flipping one height by 1 m doesn't move a third of the waterfalls | |

## 12. Risks, and an attack on this design

| Attack | Answer |
|---|---|
| "Roads on 39 km cells are fiction." | True below 40 km. The gazetteer needs times between towns 117-122 km apart, and there it holds. The drawn line is smoothed and called approximate. A regional bake can route again inside its window between the same end points |
| "The search from all seats at once misses a road between two towns that aren't neighbours but great partners." | Rule 6 repairs large detours. Open sea routes have rule 2 |
| "Drop the longest of three: with equal lengths the result depends on order." | Ties go to the pair with the lower ids |
| "Times in a table with one decimal look exact, and the source says 2 to 81 miles a day." | Changed: the app says "about" and rounds; the gazetteer carries the speeds it used in `modes` |
| "You had horse at Tobler × 1.25 and 56 km a day. Both can't be right." | Changed: Tobler gives the *shape* over slopes only; the day's journey sets the level for every mode |
| "Volcanoes one per 39 km would bury the map." | Changed: one per 200 km, the highest |
| "A waterfall with an invented height is the opposite of physics." | Changed: no heights |
| "Ferry above 2,000 m³/s puts no bridge on any big river, for ever." | By technology level, and any crossing can be changed by hand |
| "Trade that changes nothing is decoration." | It decides line widths and `known for`. It says so |
| "Roads depend on states, provinces on roads?" | No: provinces use the border cost, not roads. The chain in `alive-world.md` §4 has no loop |

**For Matt,** beyond the list in `alive-world.md` §13:

1. **Roads as they would be in the Middle Ages (joining towns), or also grand imperial roads across empty land?** *Recommendation:* the first; the second by hand with `Build`.
2. **Mines and ore without a model behind them?** *Recommendation:* off until there is a simple ore rule.
3. **May made-up religions follow the way of life** (sea gods for seafarers)? *Recommendation:* yes, everything can be renamed.
