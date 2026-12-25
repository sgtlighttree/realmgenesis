# The alive world: people, states and names in the app

2026-12-24. **Design only; nothing here is built.** It ties the finished crates `rg-settle` (towns), `rg-realms` (cultures and states) and `rg-names` (names) to the app, the world file, editing and export. Roads, trade, provinces, religions, markers, military, diplomacy and heraldry: `alive-world-roads-and-provinces.md`.

Read for the crates themselves: `settlements.md`, `cultures-and-states.md`, `names.md`.

## 1. In short

- The app runs the three crates **after** the terrain is finished. Terrain bytes can't change: `rg_pipeline::generate` stays as it is.
- One new struct, `World::alive`, holds the result and is stored whole in the world file.
- Everything has an id that says **where** it is (a cell of a fixed 39 km grid), so ids don't depend on terrain resolution or on list order.
- The user's changes are kept apart from the result: result = f(terrain, settings, edits). Every rerun applies the edits again.
- Stage 1 draws borders, towns and names over the globe and the map, and saves them. No editing yet.

Measured in the cloud container, seed 1 at Normal, 2026-12-24 (`settle_map`, `realms_map`):

| Step | Time | Result |
|---|---|---|
| Towns (`settle`) | 1.5 s | 2,410 towns, 36 capitals |
| Cultures and states (`realms`) | 1.7 s (two runs: 1,729 and 1,657 ms) | 26 cultures, 72 states |
| Names | about 0.04 s, from 70,000 names in 1.1 s (`names.md`) | about 2,500 names |

So people add about **3.3 s** to a 13 s world. The grid is fixed, so Ultra should cost about the same (not measured).

## 2. Data model

### 2.1 Ids

`SOCIETY_RES = 256` cells per cube-face edge, at every terrain preset. An id is the sample index of a cell on that grid.

| Thing | Id | Comes from |
|---|---|---|
| Town | `SettlementId(u32)` | the cell it stands in |
| State | `StateId(u32)` | the town id of its seat |
| Culture | `CultureId(u32)` | the cell of its hearth |
| River, sea, range, region (stage 3) | `u64` | see the table in 6.4 |
| Towns made by hand (stage 4) | the cell they stand in, like all towns | moving a town to another cell gives it that cell's id; names and state follow (§6.3b) |

Rules:

1. **Ids go into files, edits, names and exports. List positions never do**, except inside one result (`State::culture`, `Realms::state` and so on are positions, and are only valid together with the lists they were made with).
2. The same input gives the same ids. After a terrain change a town can land one cell further and get a new id: between terrain resolutions 320 and 640 only 46-51% of towns keep theirs (`settlements.md`). Section 5 says how edits survive that.
3. Ids are below 6 · 257² = 396,294 (`SettlementId::is_cell`); anything else in a file is damage.

### 2.2 Settings, edits, result

| | What | Where | Undo |
|---|---|---|---|
| **Settings** | sliders: technology, town density, number of cultures, small states, reach | `WorldParams::alive` | no (like the terrain sliders) |
| **Edits** | painted borders, claims, names given by hand, pinned or deleted towns | `WorldParams::alive.edits` (stage 2) | yes |
| **Result** (committed) | towns, cultures, states, borders, names, languages, population fields | `World::alive` | comes back through a rerun |
| **Derived** (never stored) | label positions, colours, screen lines, gazetteer distances | rebuilt on load | - |

Settings and edits sit in `WorldParams` for the reason the coast edits (`Conditioning`) do: **Generate** then carries them to the new terrain, `world_history` keeps them, and a loaded file brings them back.

Why the result is stored although it can be recomputed: the generators will change, and a saved world must not (ARCHITECTURE §5).

### 2.3 Types

New file `crates/rg-pipeline/src/alive.rs`. It reuses the crates' own structs and adds only what is missing:

```rust
pub use {rg_names, rg_realms, rg_settle}; // so rg-app needs no new dependencies

/// Settings. The `seed` fields inside are ignored: `populate` puts the world's seed there.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveParams {
    pub settle: SettleParams,
    pub realms: RealmParams,
    // stage 2 adds: pub edits: AliveEdits
}

/// The people of a world. Everything here is committed (stored in the world file).
#[derive(Clone, Debug, PartialEq)]
pub struct Alive {
    pub society: Society,       // towns and population fields
    pub realms: Realms,         // cultures, states, borders
    pub tongues: Vec<Tongue>,   // one per culture, same order as realms.cultures
    pub names: Vec<Named>,      // sorted by (kind, id)
}

/// Where a culture's language comes from: enough to build it again for new names.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Tongue {
    /// `rg_names::Preset::name()`, e.g. "Brook".
    Own { preset: String },
    /// `parent` is a CultureId; `distance` is "Dialect", "Sister" or "Cousin".
    Daughter { parent: u32, distance: String },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Named {
    pub kind: rg_names::Kind,
    pub id: u64,
    /// CultureId whose language the name is in. It stays when the border moves.
    pub culture: u32,
    pub name: rg_names::Name,
}
```

`World` gets `pub alive: Option<Alive>` (`None`: not generated, or Draft). `WorldParams` gets `pub alive: AliveParams`.

### 2.4 Where the crates don't fit each other

| Mismatch | Fix |
|---|---|
| The example keys names by a culture's list position; that shifts when a culture is added | key by `CultureId.0` everywhere |
| `rg_realms::Kinship` and `rg_names::Distance` are the same three words | a three-line `match` in `alive.rs`; no shared crate |
| `Settlement::capital` means "large enough to found a state". Small states have ordinary towns as seats | draw and export "capital" from `State::id`, never from `Settlement::capital` |
| `Town` (realms) is a subset of `Settlement` | convert in `alive.rs` |
| A town or state can have no culture (`NOBODY`) | use the culture with the nearest hearth (`culture_of` in 3.5) |
| `cultures-and-states.md` §4.5 says `State::overseas`; the field is `detached` | correct the doc |
| Realm fields run two cells (about 80 km) out to sea | never fill or export them without cutting at the real coast |
| No serde in `rg-settle` and `rg-realms` | derive it (3.1) |
| `Kind` and `Preset` have no text form for files | `Kind`: its variant name through `Debug`, read back by searching `Kind::ALL`. `Preset`: `name()` and `Preset::ALL` |
| Both crates have a private travel cost | leave them; roads get one public cost function (see the roads doc) and the crates move to it only if results stay the same |
| Draft worlds have no rivers (`hydrology` is `None`) | no people on Draft; the app says so |

### 2.5 In the world file

`WORLD_SCHEMA` 6 → **7**. New chunks, all optional as a group (none, or all of them):

| Chunk | Kind | Content |
|---|---|---|
| `alive.lists` | Bytes | UTF-8 JSON: version, towns, cultures, states, borders, languages, names |
| `alive.habitability`, `alive.capacity_per_km2`, `alive.rural_per_km2`, `alive.land_km2` | F32 | 396,294 values each |
| `alive.culture`, `alive.state` | U16 | 396,294 values each; 65535 = nobody |

The settings (and later the edits) go into the header as `alive`, so a world without people keeps them.

Fields: 7.9 MB. Lists: 2-3 MB (estimate). A Normal world is 36 MB today.

The lists are a chunk and not part of the header, so the header stays small enough to read on its own (a later "Open…" list wants only that). Points and directions stay f64 in JSON: `float_roundtrip` is on, so they come back exactly.

### 2.6 Staying readable from now on

No saved worlds exist, so schema 7 is the first one that counts. From it on:

1. **Every build opens every schema from 7 up.** A reader branch is never deleted.
2. **A new field has `#[serde(default)]`**, and its default means "as before this field existed".
3. **Names are for ever.** A chunk name, JSON key or enum word is never reused with another meaning. A renamed Rust variant keeps its old word with `#[serde(rename = "…")]`.
4. **Enums are stored as words**, never as numbers.
5. **Each optional part has its own `version`** (`alive.lists` starts at 1). `WORLD_SCHEMA` goes up only when an older build would misread the file.
6. **A newer file is refused, with a sentence that says so**, never half-loaded: saving a half-loaded world would destroy the rest.
7. **Unit and meaning are in the key** (`discharge_m3s`), as now.
8. **One small file per schema is kept in the repository** and a test opens it. Whoever breaks an old file sees it at once.
9. **Saving writes `….rgworld.part` and renames it.** Today `files.rs` overwrites the file in place, so a crash while saving loses the world.

## 3. Stage 1: named states, borders and towns on the map

What Matt sees: he presses Generate as always, and about 3 s later than before the planet has borders, state names and seats. Zooming in brings up cities, then towns, each with a name. Globe and map both work, and Save / Load keeps it all.

Not in this stage: editing, sliders, coloured states, names of rivers and seas, export.

### 3.1 The pieces

| File | Change |
|---|---|
| `Cargo.toml` | `glam` gets the feature `"serde"` |
| `crates/rg-settle`, `crates/rg-realms` | `serde` dependency; `Serialize, Deserialize` on the types that go into the file; `#[serde(default)]` on `SettleParams` and `RealmParams` |
| `crates/rg-pipeline/Cargo.toml` | the three crates move from dev-dependencies to dependencies; `serde` added |
| `crates/rg-pipeline/src/alive.rs` | **new**: `populate`, the types of 2.3, `to_chunks`, `from_chunks`, tests |
| `crates/rg-pipeline/src/lib.rs` | `pub mod alive`; `WorldParams::alive`; `World::alive` (always `None` from `generate`); `Stage::{Towns, Realms, Names}` with labels |
| `crates/rg-pipeline/src/file.rs` | schema 7; `header["alive"]` = settings; the chunks |
| `crates/rg-render/src/graticule.rs` | `GlobeProjector`: one matrix per frame, points lifted onto the relief, points outside the view allowed. `project_globe` now uses it |
| `crates/rg-app/src/worldgen.rs` | the generation thread calls `populate` after `generate_with_progress` |
| `crates/rg-app/src/app.rs` | field `people`; `repopulate` after a climate rerun and in the web build; `people::rebuild` in `after_world_changed`; readout; `RG_PEOPLE=0` |
| `crates/rg-app/src/commands.rs` | `TogglePeople` |
| `crates/rg-app/src/ui/people.rs` | **new**: marks, drawing, name placement, readout, switches |
| `crates/rg-app/src/ui/mod.rs` | `pub mod people`; key B; the switches in View; `people::draw` after the planet image and before the lat/lon labels |

`populate` is **not** called by `generate`. Every terrain test and probe calls `generate`, the people grid has a fixed size, and 3 s more per test world would be paid for nothing. It also makes it obvious that terrain can't change.

### 3.2 Flow

```
Generate ─► thread: generate_with_progress ─► can_populate? ─► populate ─► World ─► after_world_changed
                                              (rivers exist)   Towns 1.5 s            └ people::rebuild: marks
                                                               Realms 1.7 s
every frame: planet image ─► people::draw ─► lat/lon labels ─► legend, buttons                Names 0.04 s
```

- **Progress:** the status line and console show `people and towns`, `cultures and states`, `names`. The three crates have no checkpoints inside, so Esc takes effect at the next of these steps, at most 1.7 s later.
- **Cancel** discards the new world and keeps the old one, as for terrain.
- **Re-run climate** settles the world again on the UI thread, as the climate itself does now. The window freezes about 3 s longer. Stage 2 moves this to a thread.
- **Which culture names a town:** the one at its cell, else the one with the nearest hearth.

### 3.3 What is drawn

| | Look |
|---|---|
| Border between two states | ivory line 1.6, dark edge |
| Frontier (towards unclaimed land) | the same colour, thinner, dashed |
| `BorderKind::Water` | not drawn |
| Seat of a large / small state | square 6 / 4.5 |
| Other towns | dot 6, 5, 4 or 3 by class |
| State name | capitals, 12-26 points by the room it has |
| Town name | 11-13 points, right of the symbol; else left, above, below |

What appears when, in **ground km per screen point** (the whole globe is about 16, the closest zoom at Normal about 0.6):

| | Symbol from | Name from |
|---|---|---|
| Seat of a large state | 40 | 12 |
| Seat of a small state | 20 | 6 |
| Great city (100,000 +) | 12 | 8 |
| City (20,000 +) | 6 | 4 |
| Town (5,000 +) | 3 | 2 |
| Small town | 1.5 | 1 |

**State names** stand at the land cell farthest from any border or coast of that state (one pass of `Grid::nearest_source`). That is always inside, even for a crescent. A name is skipped when it would be wider than 3.6 times the distance to the border.

**Placement** is greedy: symbols reserve their place, then state names by population, then town names by seat and size. A name that finds no free spot is left out. The order never depends on the camera, so names don't flicker while the view moves; they only come and go when their neighbours do.

**On the relief:** terrain is drawn up to 35 times too high, so points are lifted by height × the exaggeration of this frame. Mountains don't hide lines behind them (egui has no depth buffer). That shows only at a flat angle close to the horizon.

### 3.4 Texts

| Where | Text |
|---|---|
| View, checkbox | `Peoples` · hover `Borders, towns and names together (B).` |
| under it | `Borders` · `Solid: between two states. Dashed: the edge of land nobody holds.` |
| | `Towns` · `Squares are seats of states, dots are other towns. Zoom in for smaller ones.` |
| | `Names` · `More names appear as you zoom in.` |
| a world without people | `Nobody lives here yet. Choose Normal or higher and generate: Draft has no rivers to settle on.` |
| busy message | `Simulating climate and people…` |
| key help | `B peoples` |
| status bar, cursor on land | `… · Cfb · Inmér · Thisin (seat, 48,000 people)`, or `… · unclaimed` |

```
┌ View ───────────────────────┐
│ [Globe] [Map]               │
│ [Satellite              ▾]  │
│ relief × ────●───           │
│ ☑ Lat/lon grid              │
│ ☑ Peoples                   │
│    ☑ Borders ☑ Towns ☑ Names│
│ ☑ Legend                    │
└─────────────────────────────┘
```

### 3.5 Functions and data

`crates/rg-pipeline/src/alive.rs`:

```rust
pub fn can_populate(w: &World) -> bool;            // w.hydrology.is_some()
pub fn populate(w: &World, on: &dyn Fn(Progress) -> bool) -> Option<Alive>; // None = stopped
pub fn society_grid() -> rg_tectonics::grid::Grid; // Grid::new(SOCIETY_RES)
pub fn to_chunks(w: &World) -> Vec<Chunk>;         // empty without people
pub fn from_chunks(f: &WorldFile) -> Result<Option<Alive>, String>;
impl Alive {
    pub fn name(&self, kind: Kind, id: u32) -> Option<&Name>;   // binary search in `names`
    pub fn state_at(&self, dir: DVec3) -> Option<&State>;       // ask on land only
}
fn languages(seed: u64, cultures: &[Culture]) -> (NameBook, Vec<Tongue>);
fn culture_of(r: &Realms, cell: usize, dir: DVec3) -> Option<&Culture>;
fn name_everything(book: &mut NameBook, s: &Society, r: &Realms) -> Vec<Named>;
```

- `populate` is `populate` and `languages` of `examples/realms_map.rs`, joined with the `Setting` mapping in `names()` of `examples/settle_map.rs`. Two changes: cultures are keyed by `CultureId.0`, and the world's seed goes into both parameter structs. Köppen `Dfc, Dfd, Dwc, …` all count as cold (`D` ending in c or d).
- **Requests:** every settlement (`Kind::Settlement`, its id), every state (`Kind::State`, its id, in the language of its culture), every culture (`Kind::People`). In a name book, `People` 0 means the culture itself; in `Named` the id is the `CultureId`, or all cultures would share id 0.
- **`alive.lists`:** `{version, total_population, settlements, cultures, states, culture_borders, state_borders, natural_ground, tongues, names}`. `names` rows are `{kind, id, culture, text, ascii, say, gloss?}`. The settings are in the header (`header["alive"]`), so a world without people keeps them too.
- **`from_chunks` refuses** a wrong version, a wrong length, an unknown kind of name, and an owner in `alive.culture` or `alive.state` that isn't in the lists. Otherwise a damaged file would crash the drawing later.

`crates/rg-render/src/graticule.rs`:

```rust
pub struct GlobeProjector { view_proj: DMat4, eye: DVec3, radius_m: f64 }
impl GlobeProjector {
    pub fn new(cam: &EarthCamera, aspect: f64) -> Self;
    /// Viewport fractions, also outside 0..1. None: behind the horizon or the camera.
    pub fn project(&self, up: DVec3, lift_m: f64) -> Option<[f64; 2]>;
}
```

With R = planet radius, r = R + lift (never below R) and d = distance of the eye from the centre, a point is visible when its angle from the eye is less than `acos(R/d) + acos(R/r)`. At sea level that is today's test in `project_globe`.

`crates/rg-app/src/ui/people.rs`:

```rust
pub struct PeopleView { pub shown: bool, pub borders: bool, pub towns: bool, pub names: bool,
                        marks: Marks, km_per_pt: f64 }           // all four switches start on
struct Marks { borders: Vec<BorderMark>, states: Vec<StateMark>, towns: Vec<TownMark> }
struct Spot { dir: DVec3, height_m: f64 }                         // height from TerrainSampler::macro_height
struct BorderMark { line: Vec<Spot>, frontier: bool }
struct StateMark { name: String, at: Spot, room_km: f64 }         // most people first
struct TownMark { name: String, at: Spot, look: Look }            // large seats, small seats, others by size
struct Look { square: bool, size: f32, font: f32, symbol_km: f64, name_km: f64 }

pub fn rebuild(app: &mut RealmApp);                               // when the world changes
pub fn draw(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64);  // every frame
pub fn describe(app: &RealmApp, dir: DVec3) -> Option<String>;    // status bar
pub fn switches(app: &mut RealmApp, ui: &mut egui::Ui);           // View section
```

Rules for `draw`:

- `km_per_pt`: globe `camera.metres_per_px(rect.height()) / 1000`; map `map.width_rad × radius_km / rect.width()`.
- A border is drawn in runs. A run ends where a point is hidden, where neither end of a piece is near the view (40 points of margin; without this, millions of dashes would be made off-screen when zoomed in), or, on the map, where a piece is wider than half a world (the seam opposite the centre).
- A name is laid out with `Painter::layout_no_wrap` (egui caches it), drawn four times in dark one point away, then once in ivory. At most 150 names.
- The status bar names a town within 10 points of the cursor and rounds its population to two figures.

### 3.6 Built (2026-12-24, s11)

All of 3.1-3.5 is in the app, from the prototype patch. What changed on the way:

- **The same people at every preset.** The prototype settled each preset's own terrain, so seed 1 had other states and names at Ultra than at Normal. Now a finer world keeps Normal's land, rivers and climate (`World::normal`, `rg_pipeline::Ground`, `normal.*` in the file) and people settle on that. Afterwards `alive::move_towns` puts each town on the nearest finer spot, within 45 km, that keeps its river, lake or coast. Borders stay on Normal's rivers. Costs one more climate run (~4 s in the cloud).
- Names fade between 65° and 75° at the globe's edge, towns too; names keep clear of the legend, the degree labels and the two buttons.
- `borders.rs` `unfold` drops points where a border turns by more than a right angle, and short spurs out along a river and back.
- F12 takes the window's picture cropped to the planet, without buttons and legend, whenever people are shown.
- Saving writes `*.rgworld-unfinished`, then renames it over the old file.
- `RG_SAVE=1` and `RG_LOAD=1` for scripted checks: an Ultra world saved and loaded gives the same picture. The file is 287 MB.
- Drawing takes 0.5-1.4 ms a frame here (5 ms the first time). **Not measured on the M1; imported coasts not looked at.**

### 3.7 Done when

1. `cargo test -p rg-pipeline --release --lib alive` passes, clippy is clean.
2. A test in `rg-pipeline` shows that the terrain chunks of a world are the same bytes with and without people.
3. Screenshots for Matt: `RG_SEED=1 RG_SHOT=<png> RG_SHOT_UI=1 RG_SHOT_EXIT=1` with `RG_VIEW=map RG_MAP_WIDTH=360`; `RG_LAT=-15 RG_LON=30`; and `RG_LAT=-20 RG_LON=25 RG_DIST=3000000`.
4. Save, quit, Load latest: the same names in the same places.
5. Draft shows the sentence in 3.4 and nothing else.
6. On the M1, the frame time with people on is at most 2 ms above people off.

## 4. What runs when

Order: terrain → climate → **towns → realms → names** → features (stage 3) → roads (5) → provinces, markers (6) → religions, trade (7). Each step reads only what stands before it, so a change starts the chain at one place:

| What changed | Starts at | Costs now |
|---|---|---|
| Generate, new seed, coast edits | terrain | everything |
| Climate sliders | climate | climate + 3.3 s |
| Technology, town density, a pinned or removed town | towns | 3.3 s |
| Number of cultures, small states, reach, painted borders | realms | 1.8 s |
| A culture's sound | names | under 0.1 s |
| One name | nothing | at once |

**One entry point** (stage 2 widens stage 1's `populate`):

```rust
pub enum From { Towns, Realms, Names }
/// `old`: the people now on the same terrain. Steps before `from` are taken from it, and
/// whatever keeps its id keeps its name.
pub fn populate(w: &World, from: From, old: Option<&Alive>, on: &dyn Fn(Progress) -> bool) -> Option<Alive>;
```

- **Names stay when a border moves.** Painting a border changes a town's culture. The town keeps its name, as real towns do. "New name" in the panel gives it one in the new language. After **Generate**, `old` is `None` and all names are new, except those given by hand.
- **Thread:** `PeopleJob` in `rg-app/src/worldgen.rs`, the same pattern as `ExportJob`: it gets a clone of the world, sends back an `Alive`. The app shows the old people until it arrives. A second change while it runs sets the stop flag and starts again. A job whose world has been replaced meanwhile is dropped: the app counts worlds, and the job carries the number it started from.
- **When:** when a slider or brush is let go (`drag_stopped`), as the climate sliders do.
- **Cancel:** Esc. The old people stay, and the slider keeps its new position. The panel then says `Settings changed. [Update]`.

## 5. When the terrain changes underneath

Generated things are simply made again. Only **edits** need care. They hold ids, and an id is a cell, so its position is known even when nothing stands there any more. `society_grid()` gives the direction.

After the towns step, once per edit:

1. **Same id exists** → done. It is the same place by definition.
2. **Otherwise the nearest thing of the same kind** that no other edit holds, within 60 km for towns and state seats, 300 km for hearths, one basin for rivers. The edit gets the new id. Pairs are made in order of distance, ties by lower id, so the result doesn't depend on the order of the edits.
3. **Otherwise the edit waits.** It stays in the file, is listed in the panel under `Without a place`, and takes effect again when its place comes back.

| Edit | Then |
|---|---|
| Name of a town | moves with step 2; waiting towns offer `Put the town here` (makes a pinned town) |
| Pinned town, now under water | waits; the console says `Thisin lies under the sea now.` |
| Painted border, claim | the shape stays where it was drawn; the `StateId` in it is mapped by steps 1-2 **before** `realms` runs. Without that, a seat that moved by one cell would come back as a second state beside the new one (`cultures-and-states.md` §9) |
| A state id that finds no seat | `realms` founds the state again at its cell, as it does today. On water: it waits |
| Name of a river | by the cell of its mouth |

Nothing is thrown away silently. After Generate the console says `12 of 14 edits found their place, 2 are waiting (Peoples panel).`

**Why not move the shapes with the land?** It would need to know which land is "the same" after a new seed, and there is no answer to that. Coast edits keep their positions too, so both behave alike. This also covers tcotg's lesson that lines lost their pins: roads store the ids at their ends and are made again (roads doc).

## 6. Editing

### 6.1 Edits

The plan; what was built is in 6.3a and 6.3b.

```rust
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveEdits {
    pub names: Vec<HandName>,            // stage 2
    pub sounds: Vec<(u32, String)>,      // stage 2: CultureId, Preset::name()
    pub borders: rg_realms::Edits,       // stage 4: paint and claims (needs serde there)
    pub towns: Vec<TownEdit>,            // stage 4
    pub next_id: u32,                    // stage 4: ids for hand-made things, from 2^31
}
pub struct HandName { pub kind: String, pub id: u64, pub text: String }
pub enum TownEdit {
    /// Kept whatever the generator thinks. `population` None = let the generator decide.
    Pin { id: u32, dir: DVec3, population: Option<u32> },
    /// No town in this cell.
    Remove { id: u32 },
}
```

`TownEdit` needs one addition to `rg-settle`: `SettleInput::fixed: &[Fixed { id, dir, population }]` and `SettleInput::empty: &[u32]`. Pinned towns are placed before the generator's own, which then keep their usual distance from them. Until that exists, stage 4 can ship with borders only.

A pinned town's id is its cell's id. Two pinned towns can't share a cell; the app then says `Thisin already stands there.`

### 6.2 Undo

`history.rs` holds snapshots of `Conditioning`. People get a second history of the same kind, holding `AliveEdits` (a few KB each, 200 entries). Both share ⌘Z:

```rust
enum Edited { Coast, People }
struct UndoOrder { done: Vec<Edited>, undone: Vec<Edited> }
```

Each gesture pushes its kind; ⌘Z pops the last one and tells that history to step back; a new edit clears `undone`. So ⌘Z always takes back the last thing done, whichever tool did it. When a history drops its oldest entry, the oldest entry of its kind leaves `done` as well.

An undo runs the chain from the first step that differs: names at once, borders in 1.8 s on the thread. Settings are not undoable, like the terrain sliders.

### 6.3 Commands

```rust
/// Run the people steps again from here (settings or edits changed).
UpdatePeople(From),
/// Click in the view. None = nothing selected.
Select(Option<Thing>),                    // Thing { kind: Kind, id: u64 }
Rename { thing: Thing, text: String },    // empty text = back to the generated name
NewName(Thing),                           // next choice nobody else has (NameBook::choice)
SetSound { culture: u32, preset: String },
EditBorders(BorderEdit),                  // stage 4: Paint | Claim | RemoveLast
EditTown(TownEdit),                       // stage 4
ExportGazetteer(Scope),                   // stage 5: World | State(StateId) | Around(SettlementId, km)
```

A click selects; a drag still moves the view. egui tells them apart (`Response::clicked`). Click order: town within 10 points, else the state at the place, else nothing. While a brush is active the brush has the click.

### 6.3a Built (2026-12-24, s11): stage 2

`rg-pipeline/src/alive/edits.rs`, `rg-app/src/{people_edits.rs,ui/people_card.rs}`. Where it differs from the text above:

- **Every edit carries the world seed it was made in** (like coast strokes). On another seed it waits.
- An edit keeps the whole name (`text`, `ascii`, `say`, `gloss`), so a chosen "new name" keeps its pronunciation and meaning.
- **One function gives names, `alive::give_names`**, for generating, settling again and every edit (`set_edits`). Order: names by hand; what had a generated name in the same language keeps it; the rest get new ones. So an edit never changes anything else, and settling again with the same settings changes nothing.
- A thing keeps its name when it is settled again, unless its culture or that culture's language changed ("cultures ×" does that). Generate still names everything anew.
- Every name row stores what the name may refer to (`place`: "coast hills"), as it was at naming. Finer worlds move towns afterwards, and names made again there would otherwise differ.
- Undo entries hold the edits, all names and languages before the change. After the people were made again, or on a world without people, only the edits are taken from an entry. Instead of `UndoOrder`, every edit of both histories gets a number from one counter (`history::next_edit`): undo takes the highest, redo the lowest. A new edit of either kind ends both redo lists.
- `header.alive` carries the version as well, because a world without people has settings and edits too. `behind` in the lists: the climate was made again and the people haven't followed.
- Settling again is one job (`UpdatePeople` without `From`): 5 s in the cloud at Normal. Climate reruns use it as well.
- Edits go to the same id first, then to the closest thing of their kind (towns and states 60 km, cultures 300 km); without one they are listed in the panel and stay.

### 6.3b Built (2026-12-24, s11): stage 4

`rg-realms/src/edits.rs`, `rg-settle/src/by_hand.rs`, `rg-pipeline/src/alive/edits.rs`; app: `people_edits.rs`, `ui/people_tools.rs`, `ui/brush.rs` (shared with the coast brush). This replaces the sketches of 6.1 and 6.3 where they differ.

**Rule: an edit changes only what is around it.** The generator makes all its choices (which towns are seats, where cultures start, who is lucky) as if nothing had been edited. The edits go on top. A removed town still counts when seats are ranked, so its rank isn't handed to a town on another continent; a population typed by hand doesn't count.

- **Data:** `AliveEdits { names, sounds, borders, states, towns }`, each entry with the seed it was made in. People version 3 in the world file; 1 and 2 still open.
- **Borders** (`HandBorder`): paint for a state or a culture, for nobody, or `Generated` (rubs earlier paint out); later strokes win. A claim is weaker than paint: the state gets the whole area, and where claims of two states overlap, the closer town decides.
- **States** (`HandState { id, exists }`): any town can become a seat, any state can be dissolved. A dissolved state's towns stay, and neighbours take only what their usual reach covers, so land can become nobody's.
- **Towns** (`TownEdit`): new, kept, moved, resized, removed. A moved town is a new one `instead_of` the old: it takes the name along, and as a seat its state. An edit looks for its town within 60 km when the terrain has changed; without land there it waits and the panel says so.
- **Changes in two speeds.** Names change the world at once. Borders, states and towns change the settings, then the people are settled again in the background (about 5 s at Normal in the cloud); strokes stay visible as tinted bands until the world has caught up. Another edit restarts the job.
- **One undo** for both kinds, together with the coast edits. An undo restarts the job only if places differ.
- **Tools:** one at a time, with a bar at the top of the view. Esc puts the tool down (for a claim it drops the corners first). A claim closes on its first corner, with a double-click or Enter. Right-drag still turns the globe.
- **Colours belong to the state** (made from its id), so an edit doesn't recolour the rest of the map.
- **A starting point that is painted over** (a state's seat, a culture's hearth): the state or culture then starts from the nearest land still open to it. One stroke never wipes it out.
- **Ids:** a town's id is its cell, so a moved town has a new one. Before an edit of towns or states, `settle_ids` writes down which town each edit means now; `forget` drops what was said about an earlier town in the cell where another one arrives. A removal stays in the list when a new town is built in that cell.
- **Until the world has caught up** with a placed, moved or removed town, cards are greyed out and other edits refused (`people_edits::catching_up`): the ids on the screen could be old. After border strokes nothing is blocked, and names can always be changed meanwhile.
- **Saving in between** puts the unfinished edits into the file, marked `behind`; loading works them out.
- Known: a state founded in a hand-made town takes another colour when that town is moved. Provinces come later.

### 6.4 Names of natural features (stage 3)

| | What counts as one | Id | Named in the language of |
|---|---|---|---|
| River | a line of `vector/rivers.rs` (the larger basin goes on at a confluence), basin over 50,000 km² | cell of its mouth | the culture holding most of its length |
| Sea, bay | sea cells grow downhill in "distance from coast" to a peak; two basins merge when the strait between them is wider than 60% of the smaller one's peak distance | cell of the peak | the culture with the longest coast on it |
| Lake | connected `shown_lakes` over 2,000 km² | its lowest cell id | the culture around it |
| Range | connected cells more than 1,000 m above the mean height within 200 km, over 30,000 km² | its highest cell | the culture holding most of it |
| Region | a culture's land cut by ranges and climate groups | cell farthest from its edge | that culture |

`rg-names` gives the name; the generic word is added at drawing time and stays out of the data: `Orrun`, shown as `Orrun`, `Orrun Sea`, `Orrun Mountains`, `Lake Orrun`.

**As built** (`rg-pipeline/src/alive/nature.rs`, 2026-12-24), found on Normal's ground at 39 km like the people, so the same at every preset. The limits are chosen by eye on seed 1, not sourced:

- Rivers: basin over 50,000 km² and at least 400 km long. On finer worlds their course moves onto the finer rivers nearby.
- Fjords and their arms: at least 40 km long. They're those of the world itself, so Ultra has others than Normal (s11).
- Seas: from 150,000 km²; "ocean" from 15 M km², "bay" when under 700,000 km² and open to a larger sea. The strait rule is the one above. `Alive::water` says which sea or lake each cell belongs to.
- Lakes: from 5,000 km² (a few cells of this grid; 2,000 can't be measured on it). Their id is the widest spot.
- Ranges: higher than 900 m and 350 m above the mean of the land around, from 50,000 km²; longer than 2,200 km is cut in halves. High plains without relief are no ranges.
- Seed 1: 4 oceans, 6 seas, 9 bays, 12 lakes, 67 ranges, 271 rivers; 0.5 s more.
- Regions are not built yet.
- Open: a sea is named by the culture with most of its coast, and all rivers of one language share its few words for water (many -döt, Lath-). That reads well so far.

### 6.5 Panels

Section in the sidebar, stage 2 (`crates/rg-app/src/ui/people.rs`):

```
PEOPLES
  409 M people · 2,410 towns · 72 states · 26 cultures
  technology  [Medieval           ▾]
  towns ×       ───●──── 1.00
  cultures      ───●──── auto
  small states  ───●──── 1.00     how many states below the great ones
  reach ×       ───●──── 1.00     less = more unclaimed land
  Settings changed.  [Update]                          (only after a cancel)
  Without a place (2)  ▸
```

Technology words: `Early farming`, `Classical`, `Medieval`, `Early modern`, `Early industrial`.

Selection, a small window at the right edge of the view:

```
┌ Thisin ─────────────────── ✕ ┐   ┌ Inmér ──────────────────── ✕ ┐
│ [Thisin           ] [New name]│   │ [Inmér            ] [New name]│
│ "THEE-seen" · clear spring    │   │ "een-MEHR"                    │
│ City, 48,000 people           │   │ 50 M people · 3.1 M km²       │
│ Seat of Inmér ›               │   │ Seat: Thisin ›                │
│ River mouth, sea port         │   │ Culture: Laurin ›             │
│ 12 m · oceanic                │   │ Overlord of Veshti ›, Orl ›   │
│ [Pin] [Move] [Remove]    (st4)│   │ Neighbours: Tetis ›, Ethil ›  │
└───────────────────────────────┘   │ [Paint] [Claim]          (st4)│
                                    └───────────────────────────────┘
  Culture: name · way of life · sound [Brook ▾] (tooltip Preset::sound) · related to Tetis (sister)
```

`›` selects that thing and turns the camera to it. The window's names, numbers and words are examples.

Border brush, stage 4, built on the coast brush (`coasts::paint`, circle cursor, Esc ends it):

```
  Painting land for Inmér     size ──●── 300 km     [Inmér] [Nobody]     Esc to finish
```

The stroke becomes `Paint { area: Shape::Brush { path, radius_rad }, owner }`. During the stroke only the stroke itself is shown, tinted; the border moves when the brush is let go. `Claim` draws a polygon by clicks; double-click closes it.

## 7. Labels beyond stage 1

Stage 1 places names of states and towns (3.3). Later kinds use the same `Names::put` and its list of taken rectangles.

| Order | Kind | Look | Placed |
|---|---|---|---|
| 1 | Sea | blue-white, capitals, wide spacing | widest spot of the sea, as for states |
| 2 | State | ivory, capitals | widest spot |
| 3 | Seats, towns | ivory | beside the symbol |
| 4 | Range | brown-white, spaced | along the range's long axis, turned (`TextShape::angle`), never upside down |
| 5 | River | blue-white | along its straightest stretch longer than the name, turned |
| 6 | Landmark | pink-white | beside the symbol |
| 7 | Province | grey, small capitals | widest spot |

**As built (2026-12-24):** all of it except provinces and regions. The rules (sizes, zoom limits, keeping apart) are in `rg-pipeline/src/alive/labels.rs`, shared by the app and the exported maps. A click on any name opens its card; a click on water opens the sea's or lake's.

Letters stay on a straight line. Curved text would need a mesh per letter; it is worth it only if Matt misses it.

**A state larger than the view** has its widest spot off-screen, so its name vanishes when zooming in. From stage 3: take the widest spot among the cells that are in view (sample points 36 points apart, every frame; `Sight` in `ui/people.rs`). The same for seas and cultures.

**In exports**, names must not depend on the zoom. The SVG gets every name at one scale the user picks (`small`, `normal`, `poster` = 16, 8 and 4 km per point) as real `<text>`, one group per kind, so Matt can restyle them in Illustrator. `vector::Shape` needs a new kind for it: `Text { at, text, size_pt, angle }`.

## 8. Exports

**As built (2026-12-24):** `rg-pipeline/src/alive/atlas.rs`, `vector/`, written by the button "Export maps" (25 files, 37 s in the cloud for seed 1 at Normal). Differences from the plan below:

- States and cultures are really cut at the coast in the SVG too, with the crate `i_overlay` (9.5, MIT/Apache, pure Rust; the engine inside `geo`). Checked against the id image: outlines within 0.5% of the area.
- Cultures have their own map, `<name>_cultures.svg`, instead of a hidden layer in the first one.
- One text scale for the world map (4 km per point on an Earth) and one for the regional map; no choice in the app yet.
- Images: `_states.png`, `_cultures.png` (colours), `_states_id.png`, `_cultures_id.png` (16-bit), `_peoples.json` (names, colours, grey levels).
- GeoJSON: states, cultures, state borders and frontiers, all towns, and "places" (seas, lakes, ranges, rivers as points).
- Not tried in Illustrator itself; seen in Chromium.

**Maps (stage 3), the plan.** `export_vectors` already takes extra layers. `people_layers(&World) -> Vec<MapLayer>` gives:

- `States` (one filled area each, own colour, group = overlord), `Cultures`, `Borders` (lines), `Frontiers` (dashed lines), later `Provinces`, `Roads`, `Sea routes`;
- `Towns` and all names as points with text.

Two things are missing in the exporter. Filled areas run two cells out to sea and must be cut at the coast: put the ocean's shape on top of them in the SVG (it is an area already), and cut properly only for GeoJSON. Symbols need the `Text` shape and a `Point` shape.

**Blender and After Effects.** `export_rasters` gets `states` and `cultures` as id maps (16-bit PNG: 0 = nobody, else list position + 1) plus `peoples.json` with id, name and colour. An id map becomes a mask per state in either program.

### 8.1 Gazetteer (stage 5)

**Built (2026-12-24, s11):** `rg-pipeline/src/alive/gazetteer.rs`. "Export maps" writes the whole world (`world-<seed>_gazetteer.json`, 5 MB for seed 1); the cards of towns (300 km around) and states have "Write gazetteer". Example: `gazetteer <world> <out> [state <id> | town <id> <km>]`. It differs from the example below:

- One place, state, culture or feature per line: half the size of indented JSON.
- A route has `through` (the towns on the way) and `passes_m` (heights) in place of `along`. Without a list `routes` at the end: roads are lines in `..._roads.geojson`.
- `outside`: id and name of everything mentioned that lies outside the scope.
- Routes are listed by time, the quickest first. A mixed way ("road and ship") is listed when it is quicker than road or ship alone. `frozen_months` when ice closes a sea route.
- A crossing names its river when a named one is within 3 km, else "a river".
- People from before there were roads get no gazetteer, but a sentence that says to click Update.
- `days` are whole journeys. On a way by land and water, `ship` says how many of the days are aboard.
- `terrain.land` is judged by the relief within about 25 km (plain below 150 m, mountains from 600 m); no `relief_10km_m`. A named river counts for towns up to 30 km away.
- `north_deg` has its field beside "Write gazetteer". `fly` waits for Matt's speed, `province` for stage 6.

A JSON file that a story engine can read without seeing a map. It is made from the world each time, never kept by hand (tcotg's lesson). File: `~/RealmGenesis/export-<seed>/gazetteer.json`. Scopes: whole world, one state, or everything within N km of a town. A language model can't take in 2,410 towns at about 1.5 KB each, so the scopes matter.

```json
{
  "format": "realmgenesis.gazetteer",
  "version": 1,
  "world": { "seed": 1, "radius_km": 6371, "north_deg": 0, "scope": "around settlement 123456, 300 km" },
  "modes": {
    "walk":  { "km_per_day": 30, "on": "land" },
    "horse": { "km_per_day": 56, "on": "land" },
    "cart":  { "km_per_day": 24, "on": "road" },
    "ship":  { "km_per_day": 190, "on": "sea" },
    "fly":   { "km_per_day": 400, "on": "straight line" }
  },
  "places": [
    {
      "id": "settlement:123456",
      "name": "Thisin", "ascii": "Thisin", "say": "THEE-seen", "means": "clear spring",
      "kind": "city", "population": 48000, "seat_of": "state:123456",
      "lat": -18.21, "lon": 17.64,
      "state": "state:123456", "culture": "culture:88120", "province": "province:123456",
      "terrain": { "elevation_m": 12, "land": "plain", "relief_10km_m": 40,
                   "water": ["river mouth", "sea port"], "river": "river:123400" },
      "climate": { "koppen": "Cfb", "words": "mild and wet all year",
                   "january_c": 6, "july_c": 18, "rain_mm": 940, "wettest_month": 11 },
      "neighbours": [
        {
          "id": "settlement:123990", "name": "Tesil",
          "straight_km": 118, "bearing_deg": 62, "direction": "east-northeast",
          "routes": [
            { "by": "road", "km": 141, "days": { "walk": 5.1, "horse": 2.7, "cart": 6.4 },
              "along": ["road:123456-123990", "pass:204310"], "crosses": ["river:123400 by bridge"] },
            { "by": "fly", "km": 118, "days": { "fly": 0.3 } }
          ]
        }
      ],
      "summary": "Thisin is a city of 48,000 at the mouth of the Orrun, seat of Inmér. Tesil lies five days' walk east-northeast over the Veld Pass."
    }
  ],
  "states":   [ { "id": "state:123456", "name": "Inmér", "seat": "settlement:123456", "people": 50000000, "land_km2": 3100000, "overlord": null, "neighbours": ["state:98211"] } ],
  "cultures": [ { "id": "culture:88120", "name": "Laurin", "way": "Farmers", "related_to": "culture:71002", "relation": "sister" } ],
  "features": [ { "id": "river:123400", "name": "Orrun", "kind": "river", "km": 1240, "mouth": "sea:55010" } ],
  "routes":   [ { "id": "road:123456-123990", "from": "settlement:123456", "to": "settlement:123990", "km": 141, "class": "main" } ]
}
```

(Names and numbers are examples; the keys are the specification.)

- **Ids** are `kind:number`, the ids of 2.1. They are what a story should store: names can change.
- **Neighbours:** the 6 nearest towns by travel time, all towns one road away, and the state's seat. Not all pairs.
- **Days** come from the road network (roads doc). Until there are roads (stage 5), there is no gazetteer: straight-line days would be wrong by a factor nobody could see.
- **Bearing:** great-circle bearing at the first place, clockwise from north. `north_deg` turns the frame: tcotg's story map was drawn 50° off, and its texts say "west" in the story's frame. Set it per export, and every `bearing_deg` and `direction` is given in that frame. `lat` and `lon` never turn.
- **Ships** take different times out and home, because of the wind (roads doc §4). A sea route therefore gives the days *from this place*; `km_per_day` under `modes` is only the average.
- **`fly`** is for dragons and the like. No physics behind it: Matt sets the speed, and it is left out until he does.
- **`words` and `summary`** are fixed sentence patterns, no AI.
- Lists are sorted by id and numbers are rounded as shown, so the same world gives the same bytes.

## 9. Budgets

| | Budget | Now |
|---|---|---|
| Towns + realms + names, Normal | 5 s on the M1 | 4.2-4.8 s in the app on the shared cloud machine; M1 not measured |
| Reaction to a painted border | 2.5 s, in the background | 1.7 s (`realms`) |
| Rename | next frame | - |
| Drawing people, per frame | 2 ms on the M1 | not measured |
| `people::rebuild` | 150 ms | not measured on its own; below 0.3 s together with the names (console) |
| World file | + 12 MB | + 10-11 MB (7.9 fields, rest estimated) |
| Roads and sea routes | 3 s | see the roads doc |
| Gazetteer, whole world | 5 s | - |

If drawing is too slow: skip border pieces by a bounding circle per line first. Only then move borders to the river-ribbon pipeline of `rg-render`, which would also give them depth.

## 10. Build order

Every stage ends with something Matt can see in the app and with a version that can be shipped.

| | Matt gets | Main work | Size |
|---|---|---|---|
| **1** | Borders, towns, names on globe and map; saved | section 3; a prototype exists | small |
| **2** | Peoples panel; click a town or state to read about it; rename, new name, undo | 4, 6.1-6.3, 6.5; `PeopleJob` | medium |
| **3** | Coloured map of states and of cultures (two new layers); names of rivers, seas, ranges; all of it in the SVG for Illustrator and as masks for Blender | `Layer::{States, Cultures}` with the colours of `realms_map.rs`, cut at the real coast; 6.4, 7, 8 | medium |
| **4** | Paint borders, claim land, pin and remove towns | 6.1, 5, brush | medium |
| **5** (built) | Roads, sea routes, travel times; gazetteer | roads doc §2-4, 8.1 | large |
| **6** | Provinces; volcanoes, waterfalls, passes, bridges, lighthouses | roads doc §5-6 | medium |
| **7** | Trade and religions | roads doc §7-8 | medium |
| **8** | Armies, diplomacy, coats of arms | built (`alive-world-powers.md`) | large |

Stage 3 may go before 2 if Matt wants pictures sooner than editing. Nothing in 3 needs 2. Layers go at the **end** of `Layer::ALL`: the number keys 1-8 and `RG_LAYER` follow the order.

## 11. Tests

| Test | Stage |
|---|---|
| Save → load → save is byte-identical with people; damaged and newer files are refused with a sentence | 1 |
| Terrain bytes are the same with and without people | 1 |
| One small file per schema from 7 on still opens (fields all zero, gzipped, a few KB) | 1 |
| Same world twice gives the same people; also with 1 and with 8 threads | 1 |
| Every town, state and culture has a name; every seat is a town that exists | 1 |
| A renamed town keeps its name when a border is painted, after save and load, and after Generate with the same seed | 2 |
| ⌘Z across a coast edit and a rename takes them back in the right order | 2 |
| Normal → Ultra: every edit finds a place or is listed as waiting; none disappears | 4 |
| The order of edits in the list doesn't matter for where they end up | 4 |
| Gazetteer: every id it mentions is in it or marked as outside the scope; A→B by bearing and B→A differ by 180° at short distance; days agree with length ÷ speed | 5 |

By eye, per stage: seeds 1, 3, 50, whole map, whole globe, one close view, and a world with an imported coast.

## 12. Risks

| Risk | What to do |
|---|---|
| Ids are cells: a different town in the same cell inherits a name | Rare and harmless: same place. A hand-given name follows the place, and that is what section 5 promises |
| The fixed 39 km grid shows: round small states, borders that cut corners | Known in `cultures-and-states.md`. A finer grid would cost about four times the time per halving, and change all ids. If wanted, do it **before** the first real saved world (decision 4) |
| 10 MB of fields for every world | Acceptable against 36 MB. If not: compress the chunks (`flate2` is there); rule 5 of 2.6 allows it as version 2 |
| Generator changes make saved settings mean something else | The result is stored. Only "Update" and "Generate" use new code |
| Names clash with real or rude words | filter in `rg-names`; "New name" for the rest |
| The panel grows into a second program | Only what a stage needs; no empty sliders for later |
| Two sessions work on `app.rs` at once | Stage work lives in `ui/people.rs` and `alive.rs`; `app.rs` gets single lines |

## 13. Decisions only Matt can make

New ones:

1. **Should every new world have people from the start?** They add 3-5 s. *Recommendation:* yes; B hides them. Otherwise one checkbox above Generate.
2. **Do names stay when a border moves over a town?** *Recommendation:* yes, with "New name" to change it.
3. **Pictures or editing first (stage 3 or 2)?** *Recommendation:* 2 first: a wrong name annoys at once.
4. **Is 39 km fine enough for towns and borders for good?** It decides how the first real files look. *Recommendation:* yes; finer detail belongs in the regional bakes.
5. **Speed of a flying mount for the gazetteer?** *Recommendation:* none until he names one.

Already asked (s10 log), repeated once. The design works with either answer:

6. **Does the SVG open well in Illustrator?** *Recommendation:* open `_map.svg` before stage 3. If the groups are a nuisance, stage 3 writes one file per layer as well.
7. **Exact or smoothed coasts?** *Recommendation:* exact in the app and in the coast file, smoothed as an option in the map SVG. State areas use the same line as the map they are in.
8. **How much unclaimed land?** Now 30-45% of land with 2-5% of the people. *Recommendation:* keep it, as the deserts and ice are what is empty. `reach` changes it in the panel.
9. **About 70 states, or fewer?** *Recommendation:* keep 70; at world view the small ones have no name anyway. `small states` 0 gives about 36.
10. **The look of the regional bakes?** *Recommendation:* good enough for mountains; no plains yet. The alive world doesn't depend on it.
11. **May a bake show finer coasts than the globe?** *Recommendation:* yes, inside its window. Towns and borders stay in the globe's data, and a harbour town is moved onto the finer coast only when that window is drawn, never in the file.

## 14. Attacked as a hostile reviewer

What I changed because of it:

| Attack | Outcome |
|---|---|
| "`generate` with people makes every terrain test 3 s slower and mixes two things." | `populate` is a separate call, made by the app (3.1) |
| "Names keyed by list position: add one culture and every name on the planet changes." | Keyed by `CultureId` (2.4) |
| "All cultures share the name-book id 0, so they overwrite each other in your sorted list." | `Named::id` is the `CultureId` for peoples (3.5) |
| "A painted border names a state by its seat. The seat moves one cell, and Matt has two Inmérs." | Ids in edits are mapped before `realms` runs (5) |
| "A world without people loses its settings on save." | Settings are in the header, not in the people chunk (2.5) |
| "Loading what you understand of a newer file is friendly." | No: the next save deletes the rest. Refused with a sentence (2.6) |
| "A corrupt owner number crashes the app on load." | Checked in `from_chunks` (3.5) |
| "Off-screen dashes: 85,000 km of frontier at close zoom." | Runs are cut near the view (3.5) |
| "The horizon test for sea level hides mountain borders at the globe's edge." | Test includes the lift (3.5) |
| "Two undo stacks, one ⌘Z: it takes back the wrong thing." | One order for both (6.2) |
| "Days of travel from straight lines look exact and are wrong." | No gazetteer before roads (8.1) |
| "Your gazetteer is 3.6 MB; no story engine reads that." | Scopes: state, or around a town (8.1) |

What I couldn't remove:

- Between terrain presets towns move by up to 45 km onto the finer ground. Names, ids and borders stay (3.6), except between Draft, which has no people, and the rest.
- Greedy placement leaves some names out that a cartographer would fit in.
- The prototype was seen on one seed, by me, not by Matt.
