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
| Hand-made things (stage 4 on) | `u32`, counted up from 2³¹ | a counter in the file; never reused |

Rules:

1. **Ids go into files, edits, names and exports. List positions never do**, except inside one result (`State::culture`, `Realms::state` and so on are positions, and are only valid together with the lists they were made with).
2. The same input gives the same ids. After a terrain change a town can land one cell further and get a new id: between terrain resolutions 320 and 640 only 46-51% of towns keep theirs (`settlements.md`). Section 5 says how edits survive that.
3. Generated ids are below 6 · 257² = 396,294, so ids from 2³¹ can't collide with them.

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
| A town or state can have no culture (`NOBODY`) | use the culture with the nearest hearth (`culture_of` in 3.2) |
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

### 3.6 What a prototype showed

I built this stage in a scratch copy to test the spec (2026-12-24). **It isn't in the repository**: this task was for specs only. Whoever starts stage 1 can ask the lead for the patch (`stage-one.patch`).

It compiles, and seed 1 at Normal was looked at in the app under Xvfb: whole map, whole globe, and both zoomed in.

| Proved | How |
|---|---|
| Save → load → save gives the same bytes, and the same people | test on a small world |
| Stopping before each of the three steps | test |
| The existing file tests still pass at schema 7 | tests |
| Borders, seats, towns and names land in the right place on globe and map, relief included | screenshots |
| All 53 letters and marks I looked up (ā é ê ï û ö ü ʼ …) are in egui's built-in font | read from the font file; Ê, ê, ö, ü, ï, â seen on screen |
| People take 4.1-4.8 s in the app on the shared cloud machine | console, four runs (the crates alone: 3.3 s) |

Still to do in this stage, all seen in the screenshots:

1. **Names at the globe's edge** hang over into space. Skip a name when the angle between the point's up direction and the direction to the eye is more than 75°; fade from 65°.
2. **The legend covers names, and latitude labels cross them.** Reserve the legend's rectangle and the label positions in `taken` before placing names.
3. **Town names appear late.** At 2.4 km per point there is room for many more: set `name_km` of `Town` to 3, and let placement sort it out.
4. **A border can fold back on itself** where it crosses a river (seed 1, 18° S 18° E: a flat "Z"). It comes from `rg-realms` (`borders.rs`, `smooth`), which pulls neighbouring points to the river. Fix it there: drop a point when the line turns by more than 120° at it.
5. **F12 saves the planet without borders**, because they are drawn by egui. Let F12 take the window's picture cropped to the view, as `RG_SHOT_UI=1` already does for the whole window.
6. Not tried: frame time on the M1, Ultra, other seeds, the web build, imported coasts.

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

### 6.4 Names of natural features (stage 3)

| | What counts as one | Id | Named in the language of |
|---|---|---|---|
| River | a line of `vector/rivers.rs` (the larger basin goes on at a confluence), basin over 50,000 km² | cell of its mouth | the culture holding most of its length |
| Sea, bay | sea cells grow downhill in "distance from coast" to a peak; two basins merge when the strait between them is wider than 60% of the smaller one's peak distance | cell of the peak | the culture with the longest coast on it |
| Lake | connected `shown_lakes` over 2,000 km² | its lowest cell id | the culture around it |
| Range | connected cells more than 1,000 m above the mean height within 200 km, over 30,000 km² | its highest cell | the culture holding most of it |
| Region | a culture's land cut by ranges and climate groups | cell farthest from its edge | that culture |

`rg-names` gives the name; the generic word is added at drawing time and stays out of the data: `Orrun`, shown as `River Orrun`, `Orrun Sea`, `Orrun Mountains`. The numbers are first guesses to be tuned by eye, not sourced.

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

