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
| `alive.lists` | Bytes | UTF-8 JSON: version, settings, towns, cultures, states, borders, languages, names |
| `alive.habitability`, `alive.capacity_per_km2`, `alive.rural_per_km2`, `alive.land_km2` | F32 | 396,294 values each |
| `alive.culture`, `alive.state` | U16 | 396,294 values each; 65535 = nobody |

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

