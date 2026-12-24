//! The people of a world: towns, cultures, states, borders and names (`docs/design/alive-world.md`).
//!
//! It runs after the terrain is finished and never changes it. Everything in [`Alive`] is
//! committed: the world file stores it, nothing is worked out again on load.

use crate::{Hydrology, Progress, Stage, World};
use glam::DVec3;
use rg_geo::CubeField;
use rg_names::{Distance, Key, Kind, Name, NameBook, Preset, Request, Setting};
use rg_realms::{Borders, Culture, Edits, Kinship, RealmParams, Realms, RealmsInput, RiverStretch, State, Town, NOBODY};
use rg_settle::{PortKind, SettleInput, SettleParams, Settlement, Society, SOCIETY_RES};
use rg_world::{Chunk, ChunkKind, WorldFile};
use serde::{Deserialize, Serialize};

pub use {rg_names, rg_realms, rg_settle};

/// How far a town may move onto finer ground: about one of Normal's cells (radians, 45 km on Earth).
const REACH_RAD: f64 = 0.007;

/// Settings. The `seed` fields inside are ignored: [`populate`] puts the world's seed there.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveParams {
    pub settle: SettleParams,
    pub realms: RealmParams,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Alive {
    pub society: Society,
    pub realms: Realms,
    /// One per culture, in the order of `realms.cultures`.
    pub tongues: Vec<Tongue>,
    /// Sorted by (kind, id).
    pub names: Vec<Named>,
}

/// Where a culture's language comes from: enough to build it again for new names.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Tongue {
    /// `rg_names::Preset::name()`, such as "Brook".
    Own { preset: String },
    /// `parent` is a `CultureId`; `distance` is "Dialect", "Sister" or "Cousin".
    Daughter { parent: u32, distance: String },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Named {
    pub kind: Kind,
    /// The id of the thing: `SettlementId`, `StateId` or `CultureId` (kind `People`).
    pub id: u64,
    /// The `CultureId` whose language the name is in. It stays when a border moves.
    pub culture: u32,
    pub name: Name,
}

impl Alive {
    pub fn name(&self, kind: Kind, id: u32) -> Option<&Name> {
        let i = self.names.binary_search_by_key(&(kind, id as u64), |n| (n.kind, n.id)).ok()?;
        Some(&self.names[i].name)
    }

    /// The state that holds this place. Also answers up to two cells out to sea: ask only on land.
    pub fn state_at(&self, dir: DVec3) -> Option<&State> {
        self.realms.states.get(self.realms.state.nearest(dir) as usize)
    }
}

/// The grid that towns, cultures and states live on.
pub fn society_grid() -> rg_tectonics::grid::Grid {
    rg_tectonics::grid::Grid::new(SOCIETY_RES)
}

/// Towns need rivers, and Draft worlds have none.
pub fn can_populate(w: &World) -> bool {
    w.hydrology.is_some()
}

/// Put people on a finished world. `None` when `on` asked to stop.
/// Uses `w.params.alive`; the caller stores the result in `w.alive`.
pub fn populate(w: &World, on: &dyn Fn(Progress) -> bool) -> Option<Alive> {
    let begin = |stage| on(Progress { stage, step: 0, steps: 0 });
    let seed = w.params.tectonics.seed;
    let radius_m = w.params.tectonics.radius_m;
    // Always on Normal's ground: at every preset the same people.
    let (height_m, hy, climate_heights, climate) = match &w.normal {
        Some(n) => (&n.height_m, Some(&n.hydrology), &n.climate_heights, &n.climate),
        None => (&w.tectonics.height_m, w.hydrology.as_ref(), &w.climate_heights, &w.climate),
    };

    if !begin(Stage::Towns) {
        return None;
    }
    let mean_runoff_mm = crate::water_balance(&w.params.planet, climate, height_m).mean_land_runoff_mm;
    let input = SettleInput {
        radius_m,
        height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        drainage_km2: hy.map(|h| &h.drainage_km2),
        flow_dir: hy.map(|h| &h.flow_dir),
        mean_runoff_mm,
        climate,
        climate_heights: Some(climate_heights),
        axial_tilt_deg: w.params.planet.axial_tilt_deg,
    };
    let mut society = rg_settle::settle(&input, &SettleParams { seed, ..w.params.alive.settle });

    if !begin(Stage::Realms) {
        return None;
    }
    let town = |s: &Settlement| Town { id: s.id.0, dir: s.dir, population: s.population, capital: s.capital };
    let towns: Vec<Town> = society.settlements.iter().map(town).collect();
    // Upstream area (km², weighted by runoff) to discharge: mm/yr over km² to m³/s.
    let to_m3s = mean_runoff_mm * 1e3 / 3.156e7;
    let rivers: Vec<RiverStretch> = hy
        .iter()
        .flat_map(|h| &h.rivers)
        .map(|r| RiverStretch { from: r.from, to: r.to, discharge_m3s: (r.area_km2 as f64 * to_m3s) as f32 })
        .collect();
    let input = RealmsInput {
        radius_m,
        height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        rivers: &rivers,
        koppen: &climate.koppen,
        people: &society.people_per_cell(),
        habitability: &society.habitability,
        towns: &towns,
    };
    let mut realms = rg_realms::realms(&input, &RealmParams { seed, ..w.params.alive.realms }, &Edits::default());

    if !begin(Stage::Names) {
        return None;
    }
    let (mut book, tongues) = languages(seed, &realms.cultures);
    let names = name_everything(&mut book, &society, &realms);
    if let (Some(_), Some(fine)) = (&w.normal, &w.hydrology) {
        move_towns(&mut society, &w.tectonics.height_m, fine, to_m3s);
        for s in &mut realms.states {
            if let Some(t) = society.settlements.iter().find(|t| t.id.0 == s.id.0) {
                s.seat = t.dir;
            }
        }
    }
    Some(Alive { society, realms, tongues, names })
}

/// Normal's towns onto the coasts, lakes and rivers of a finer world: each to the nearest spot
/// that offers what the town had, within about one of Normal's cells.
fn move_towns(society: &mut Society, height_m: &CubeField<f32>, hy: &Hydrology, to_m3s: f64) {
    let (lake, flow) = (&hy.lake_depth_m, &hy.drainage_km2);
    let step = flow.spacing_rad();
    let rings = (REACH_RAD / step).ceil() as usize;
    let is_sea = |d: DVec3| height_m.sample(d) <= 0.0;
    let is_lake = |d: DVec3| !is_sea(d) && lake.nearest(d) > 0.0;
    // `n` directions on a circle around `d`.
    let ring = |d: DVec3, radius: f64, n: usize| {
        let (x, y) = d.any_orthonormal_pair();
        (0..n).map(move |i| {
            let (s, c) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos();
            (d + (x * c + y * s) * radius).normalize()
        })
    };
    let mut taken: Vec<DVec3> = Vec::new();
    for t in &mut society.settlements {
        let beside = |d: DVec3, water: &dyn Fn(DVec3) -> bool| ring(d, 1.2 * step, 8).find(|&p| water(p));
        let shore = |d: DVec3| match t.port.map(|p| p.kind) {
            Some(PortKind::Sea) => beside(d, &is_sea),
            Some(PortKind::Lake) => beside(d, &is_lake),
            _ => None,
        };
        let wants_shore = t.port.is_some_and(|p| p.kind != PortKind::River);
        // How many of its reasons to be here the town would keep; `None` where it can't stand.
        let keeps = |d: DVec3| {
            if is_sea(d) || is_lake(d) || taken.iter().any(|&o| o.dot(d) > (0.5 * step).cos()) {
                return None;
            }
            let river = t.discharge_m3s > 0.0 && flow.nearest(d) as f64 * to_m3s >= 0.5 * t.discharge_m3s as f64;
            Some(u8::from(river) + u8::from(wants_shore && shore(d).is_some()))
        };
        // The nearest of the best.
        let mut best: Option<(u8, DVec3)> = None;
        for d in std::iter::once(t.dir).chain((1..=rings).flat_map(|r| ring(t.dir, r as f64 * step, 6 * r))) {
            let d = flow.nearest_dir(d); // rivers run through the samples
            if let Some(k) = keeps(d).filter(|&k| best.is_none_or(|b| k > b.0)) {
                best = Some((k, d));
            }
        }
        // No dry spot at all: an island that the finer coast has drowned. It stays where it was.
        let Some((_, d)) = best else { continue };
        let water = shore(d).unwrap_or(d);
        if let Some(p) = &mut t.port {
            p.water = water;
        }
        t.dir = d;
        t.elevation_m = height_m.sample(d);
        taken.push(d);
    }
}

/// A language per culture: each family starts from a sound of its own, every other culture
/// speaks a daughter of its parent's language. Parents come first in the list.
fn languages(seed: u64, cultures: &[Culture]) -> (NameBook, Vec<Tongue>) {
    let mut book = NameBook::new(seed);
    let mut families = 0;
    let mut tongues = Vec::new();
    for c in cultures {
        tongues.push(match c.parent {
            None => {
                let preset = Preset::ALL[families % Preset::ALL.len()];
                families += 1;
                book.add_culture(c.id.0, preset);
                Tongue::Own { preset: preset.name().into() }
            }
            Some(p) => {
                let distance = match p.kinship {
                    Kinship::Dialect => Distance::Dialect,
                    Kinship::Sister => Distance::Sister,
                    Kinship::Cousin => Distance::Cousin,
                };
                let parent = cultures[p.culture as usize].id.0;
                book.add_related_culture(c.id.0, parent, distance);
                Tongue::Daughter { parent, distance: format!("{distance:?}") }
            }
        });
    }
    (book, tongues)
}

/// The culture living at a cell; where there is none, the one with the nearest hearth.
fn culture_of(r: &Realms, cell: usize, dir: DVec3) -> Option<&Culture> {
    let nearest = || r.cultures.iter().max_by(|a, b| a.hearth.dot(dir).total_cmp(&b.hearth.dot(dir)));
    r.cultures.get(r.culture.data[cell] as usize).or_else(nearest)
}

fn name_everything(book: &mut NameBook, s: &Society, r: &Realms) -> Vec<Named> {
    let mut wanted: Vec<(u64, Request)> = Vec::new();
    let mut want = |kind: Kind, id: u32, culture: &Culture, setting: Setting| {
        // In a name book, `People` 0 is the culture itself.
        let book_id = if kind == Kind::People { 0 } else { id as u64 };
        wanted.push((id as u64, Request { key: Key { culture: culture.id.0, kind, id: book_id }, setting }));
    };
    for t in &s.settlements {
        if let Some(c) = culture_of(r, t.id.index(), t.dir) {
            want(Kind::Settlement, t.id.0, c, setting(t));
        }
    }
    for t in &r.states {
        let c = r.cultures.get(t.culture as usize).or_else(|| culture_of(r, t.id.0 as usize, t.seat));
        if let Some(c) = c {
            want(Kind::State, t.id.0, c, Setting::default());
        }
    }
    for c in &r.cultures {
        want(Kind::People, c.id.0, c, Setting::default());
    }
    let requests: Vec<Request> = wanted.iter().map(|(_, r)| *r).collect();
    let mut names: Vec<Named> = book
        .name_all(&requests)
        .into_iter()
        .zip(&wanted)
        .map(|(name, (id, r))| Named { kind: r.key.kind, id: *id, culture: r.key.culture, name })
        .collect();
    names.sort_by_key(|n| (n.kind, n.id));
    names
}

/// What a town's name may refer to.
fn setting(t: &Settlement) -> Setting {
    let k = rg_climate::Koppen::from_u8(t.koppen).map_or("", |k| k.code());
    Setting {
        coast: t.port.is_some_and(|p| p.kind == PortKind::Sea),
        river: t.discharge_m3s > 0.0,
        hills: t.elevation_m > 500.0,
        forest: false,
        cold: k.starts_with('E') || k.starts_with('D') && k.ends_with(['c', 'd']),
        dry: k.starts_with('B'),
    }
}

// ------------------------------------------------------------------ world file

/// Version of the `alive.*` chunks.
const VERSION: u32 = 1;

/// The JSON in `alive.lists`. Keys and enum words are for ever (alive-world.md §2.6).
#[derive(Serialize, Deserialize)]
struct Lists {
    version: u32,
    total_population: f64,
    settlements: Vec<Settlement>,
    cultures: Vec<Culture>,
    states: Vec<State>,
    culture_borders: Borders,
    state_borders: Borders,
    natural_ground: f64,
    tongues: Vec<Tongue>,
    names: Vec<NameRow>,
}

#[derive(Serialize, Deserialize)]
struct NameRow {
    kind: String,
    id: u64,
    culture: u32,
    text: String,
    ascii: String,
    say: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    gloss: Option<String>,
}

pub fn to_chunks(w: &World) -> Vec<Chunk> {
    let Some(a) = &w.alive else { return Vec::new() };
    let (s, r) = (&a.society, &a.realms);
    let row = |n: &Named| NameRow {
        kind: format!("{:?}", n.kind),
        id: n.id,
        culture: n.culture,
        text: n.name.text.clone(),
        ascii: n.name.ascii.clone(),
        say: n.name.say.clone(),
        gloss: n.name.gloss.clone(),
    };
    let lists = Lists {
        version: VERSION,
        total_population: s.total_population,
        settlements: s.settlements.clone(),
        cultures: r.cultures.clone(),
        states: r.states.clone(),
        culture_borders: r.culture_borders.clone(),
        state_borders: r.state_borders.clone(),
        natural_ground: r.natural_ground,
        tongues: a.tongues.clone(),
        names: a.names.iter().map(row).collect(),
    };
    let bytes = serde_json::to_vec(&lists).expect("plain data");
    vec![
        Chunk { name: "alive.lists".into(), kind: ChunkKind::Bytes, bytes },
        Chunk::f32s("alive.habitability", &s.habitability.data),
        Chunk::f32s("alive.capacity_per_km2", &s.capacity_per_km2.data),
        Chunk::f32s("alive.rural_per_km2", &s.rural_per_km2.data),
        Chunk::f32s("alive.land_km2", &s.land_km2.data),
        Chunk::u16s("alive.culture", &r.culture.data),
        Chunk::u16s("alive.state", &r.state.data),
    ]
}

/// The people in a world file; `Ok(None)` when it has none.
pub fn from_chunks(f: &WorldFile) -> Result<Option<Alive>, String> {
    let Some(c) = f.chunk("alive.lists") else { return Ok(None) };
    let bad = |e: serde_json::Error| format!("people and states: {e}");
    let v: serde_json::Value = serde_json::from_slice(&c.bytes).map_err(bad)?;
    let version = v["version"].as_u64().unwrap_or(0);
    if version != VERSION as u64 {
        return Err(format!("this file's people and states are version {version}, and this build reads version {VERSION}. Use a newer RealmGenesis."));
    }
    let l: Lists = serde_json::from_value(v).map_err(bad)?;
    let samples = 6 * (SOCIETY_RES as usize + 1).pow(2);
    let chunk = |name: &str| f.chunk(name).ok_or(format!("missing chunk {name}"));
    let sized = |name: &str, n: usize| if n == samples { Ok(()) } else { Err(format!("{name}: {n} values, expected {samples}")) };
    let field = |name: &str| -> Result<CubeField<f32>, String> {
        let data = chunk(name)?.as_f32s().ok_or(format!("{name}: wrong type"))?;
        sized(name, data.len())?;
        Ok(CubeField { res: SOCIETY_RES, data })
    };
    let owners = |name: &str, count: usize| -> Result<CubeField<u16>, String> {
        let data = chunk(name)?.as_u16s().ok_or(format!("{name}: wrong type"))?;
        sized(name, data.len())?;
        if data.iter().any(|&o| o != NOBODY && o as usize >= count) {
            return Err(format!("{name}: names an owner that isn't in the file"));
        }
        Ok(CubeField { res: SOCIETY_RES, data })
    };
    let named = |n: NameRow| -> Result<Named, String> {
        let kind = Kind::ALL.into_iter().find(|k| format!("{k:?}") == n.kind).ok_or(format!("unknown kind of name: {}", n.kind))?;
        Ok(Named { kind, id: n.id, culture: n.culture, name: Name { text: n.text, ascii: n.ascii, say: n.say, gloss: n.gloss } })
    };
    let society = Society {
        habitability: field("alive.habitability")?,
        capacity_per_km2: field("alive.capacity_per_km2")?,
        rural_per_km2: field("alive.rural_per_km2")?,
        land_km2: field("alive.land_km2")?,
        settlements: l.settlements,
        total_population: l.total_population,
    };
    let realms = Realms {
        culture: owners("alive.culture", l.cultures.len())?,
        state: owners("alive.state", l.states.len())?,
        cultures: l.cultures,
        states: l.states,
        culture_borders: l.culture_borders,
        state_borders: l.state_borders,
        natural_ground: l.natural_ground,
    };
    let names = l.names.into_iter().map(named).collect::<Result<_, _>>()?;
    Ok(Some(Alive { society, realms, tongues: l.tongues, names }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small_world() -> World {
        let mut p = crate::WorldParams::default();
        p.tectonics.res = 48;
        p.tectonics.seed = 7;
        p.erosion.canonical_res = 48; // or it would be a Draft without rivers
        crate::generate(&p)
    }

    #[test]
    fn people_survive_the_world_file() {
        let mut w = small_world();
        w.alive = populate(&w, &|_| true);
        let a = w.alive.as_ref().unwrap();
        assert!(!a.realms.states.is_empty() && !a.society.settlements.is_empty());
        for t in &a.society.settlements {
            assert!(a.name(Kind::Settlement, t.id.0).is_some());
        }
        for t in &a.realms.states {
            assert!(a.name(Kind::State, t.id.0).is_some());
        }
        let mut first = Vec::new();
        crate::file::to_file(&w).write_to(&mut first).unwrap();
        let back = crate::file::from_file(&WorldFile::read_from(&first[..]).unwrap()).unwrap();
        assert!(back.alive == w.alive, "the people changed on the way through the file");
        let mut second = Vec::new();
        crate::file::to_file(&back).write_to(&mut second).unwrap();
        assert!(first == second);
    }

    #[test]
    fn people_leave_the_terrain_alone() {
        let mut w = small_world();
        let before = crate::file::to_file(&w).chunks;
        w.alive = populate(&w, &|_| true);
        let after = crate::file::to_file(&w).chunks;
        assert!(after.len() > before.len());
        for (b, a) in before.iter().zip(&after) {
            assert!(b.name == a.name && b.bytes == a.bytes, "{} changed", b.name);
        }
    }

    #[test]
    fn a_finer_world_has_the_same_people() {
        let coarse = small_world();
        let mut p = coarse.params.clone();
        let runoff = crate::water_balance(&p.planet, &coarse.climate, &coarse.tectonics.height_m).mean_land_runoff_mm;
        p.tectonics.res = 96;
        let mut fine = crate::generate(&p);
        let a = populate(&coarse, &|_| true).unwrap();
        fine.alive = populate(&fine, &|_| true);
        let b = fine.alive.as_ref().unwrap();
        assert!(a.names == b.names && a.tongues == b.tongues);
        assert!(a.realms.state == b.realms.state && a.realms.state_borders == b.realms.state_borders);
        // Towns may move, but only onto dry land close by.
        let (mut dry, mut river, mut on_river) = (0, 0, 0);
        let hy = fine.hydrology.as_ref().unwrap();
        for (s, t) in a.society.settlements.iter().zip(&b.society.settlements) {
            assert!(s.id == t.id && s.population == t.population);
            assert!(s.dir.angle_between(t.dir) < 2.0 * REACH_RAD.max(hy.drainage_km2.spacing_rad()));
            dry += usize::from(fine.tectonics.height_m.sample(t.dir) > 0.0 && hy.lake_depth_m.nearest(t.dir) == 0.0);
            if t.discharge_m3s > 0.0 {
                river += 1;
                on_river += usize::from(hy.drainage_km2.nearest(t.dir) as f64 * runoff * 1e3 / 3.156e7 >= 0.5 * t.discharge_m3s as f64);
            }
        }
        let n = a.society.settlements.len();
        assert!(dry * 100 >= n * 95, "{dry} of {n} towns dry");
        assert!(river > 0 && on_river * 100 >= river * 60, "{on_river} of {river} river towns on a river");
        // And the ground they stand on is in the file.
        let file = crate::file::to_file(&fine);
        let back = crate::file::from_file(&file).unwrap();
        assert!(populate(&back, &|_| true).unwrap().names == a.names);
    }

    #[test]
    fn stops_when_asked() {
        let w = small_world();
        for stop_at in [Stage::Towns, Stage::Realms, Stage::Names] {
            assert!(populate(&w, &|p| p.stage != stop_at).is_none());
        }
    }
}
