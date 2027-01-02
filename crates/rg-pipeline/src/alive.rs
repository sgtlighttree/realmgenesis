//! The people of a world: towns, cultures, states, borders and names (`docs/design/alive-world.md`).
//!
//! It runs after the terrain is finished and never changes it. Everything in [`Alive`] is
//! committed: the world file stores it, nothing is worked out again on load.

pub mod armies;
pub mod arms;
mod edits;
pub mod atlas;
pub mod gazetteer;
pub mod labels;
pub mod landmarks;
pub mod symbols;
mod map;
mod nature;
pub mod relations;
pub mod religion;
pub mod trade;
mod ways;
mod winding;
pub use winding::as_drawn;
pub(crate) use winding::roads as bend_roads;
pub(crate) use winding::Near;

use rg_terrain::{is_land, lake_share};
use rg_geo::DetMath;
pub use edits::{AliveEdits, BorderEdit, HandArms, HandArmy, HandBorder, HandBuildings, HandLandmark, HandName, HandNote, HandRelation, HandReligion, HandRoad, HandSound, HandState, Notes, TownEdit, Waiting, another_name, by_hand, note, notes, rename, set_names, set_sound, sound_by_hand, typed, unname};
pub use armies::{Army, ArmyOf, StateArmy};
pub use arms::StateArms;
pub use gazetteer::{Scope, gazetteer};
pub use landmarks::{Landmark, LandmarkKind, NamedAfter};
pub use map::{Areas, colour_of};
pub use nature::{Place, What};
pub use relations::{Reason, Relation, Stance};
pub use religion::{Belief, Religion, ReligionId};
pub use trade::{Good, Market, Trade};
pub use ways::{rivers, routes_of};

use crate::rocks::finds::{self, Deposit};
use crate::rocks::Rocks;
use crate::{Hydrology, Progress, Stage, World};
use glam::DVec3;
use rg_geo::CubeField;
use rg_names::{Distance, Key, Kind, Name, NameBook, Preset, Request, Setting};
use rg_realms::{Borders, Culture, Kinship, Province, ProvinceKind, RealmParams, Realms, RealmsInput, State, Town, NOBODY};
use rg_routes::Routes;
use rg_settle::{Port, PortKind, Settled, SettleInput, SettleParams, Settlement, SettlementId, Society, SOCIETY_RES};
use rg_world::{Chunk, ChunkKind, WorldFile};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub use {rg_arms, rg_names, rg_realms, rg_routes, rg_settle};

/// How far a town may move onto finer ground: about one of Normal's cells (radians, 45 km on Earth).
const REACH_RAD: f64 = 0.007;

/// Settings. The `seed` fields inside are ignored: [`populate`] puts the world's seed there.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveParams {
    pub settle: SettleParams,
    pub realms: RealmParams,
    pub edits: AliveEdits,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Alive {
    pub society: Society,
    pub realms: Realms,
    /// One per culture, in the order of `realms.cultures`.
    pub tongues: Vec<Tongue>,
    /// Seas, lakes, ranges, rivers and fjords with a name.
    pub nature: Vec<Place>,
    /// Which sea or lake each water cell belongs to: index into `nature`, or `NOBODY`.
    pub water: CubeField<u16>,
    /// What can be dug out of the ground, sorted by `Deposit::key`. Empty in files up to version 10.
    pub deposits: Vec<Deposit>,
    /// Roads and sea routes.
    pub routes: Routes,
    /// What the towns buy and sell, and how busy the routes are. Empty in files up to version 4.
    pub trade: Trade,
    /// Those with a parent stand after it. Empty in files up to version 4.
    pub religions: Vec<Religion>,
    /// Which of them most people follow in each cell (index into `religions`, or `NOBODY`), with
    /// a strip of coastal water, as in `Realms`.
    pub religion: CubeField<u16>,
    pub religion_borders: Borders,
    /// Sorted by `Landmark::key`. Those the user took away are in it, marked as `gone`.
    pub landmarks: Vec<Landmark>,
    /// Sorted by `Relation::states`. Empty in files up to version 6.
    pub relations: Vec<Relation>,
    /// One for each state, sorted by its id. Empty in files up to version 7.
    pub arms: Vec<StateArms>,
    /// The same.
    pub armies: Vec<StateArmy>,
    /// Sorted by (kind, id).
    pub names: Vec<Named>,
    /// The climate was made again since, and the people haven't followed it yet.
    pub behind: bool,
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
    /// The id of the thing: `SettlementId`, `StateId`, `CultureId` (kind `People`), `ProvinceId`
    /// (kind `Region`), `Place::id`, `Landmark::key` or `ReligionId`.
    pub id: u64,
    /// The `CultureId` whose language the name is in. It stays when a border moves.
    pub culture: u32,
    /// What the name may refer to, as it was when the thing was named.
    pub setting: Setting,
    pub name: Name,
}

impl Alive {
    /// Made before there were roads (files up to version 3).
    pub fn has_no_roads(&self) -> bool {
        self.routes.knots.is_empty() && !self.society.settlements.is_empty()
    }

    /// Made by an older build that didn't know all of what is made today.
    pub fn is_incomplete(&self) -> bool {
        self.has_no_roads() || self.religions.is_empty() && !self.realms.cultures.is_empty() || self.trade.markets.len() != self.society.settlements.len() || (self.realms.provinces.is_empty() || self.arms.is_empty() || self.armies.is_empty()) && !self.realms.states.is_empty()
    }

    pub fn name(&self, kind: Kind, id: u32) -> Option<&Name> {
        self.named(kind, id).map(|n| &n.name)
    }

    fn named(&self, kind: Kind, id: u32) -> Option<&Named> {
        let i = self.names.binary_search_by_key(&(kind, id as u64), |n| (n.kind, n.id)).ok()?;
        Some(&self.names[i])
    }

    /// The state that holds this place. Also answers up to two cells out to sea: ask only on land.
    pub fn state_at(&self, dir: DVec3) -> Option<&State> {
        self.realms.states.get(self.realms.state.nearest(dir) as usize)
    }

    /// The province at this place, with the same warning as for [`Self::state_at`].
    pub fn province_at(&self, dir: DVec3) -> Option<&Province> {
        self.realms.provinces.get(self.realms.province.nearest(dir) as usize)
    }

    /// The landmarks to show.
    pub fn sights(&self) -> impl Iterator<Item = &Landmark> {
        self.landmarks.iter().filter(|l| !l.gone)
    }

    /// By `Landmark::key`.
    pub fn landmark(&self, key: u32) -> Option<&Landmark> {
        self.sights().find(|l| l.key() == key)
    }

    /// As on a map: "Mount Orrun".
    pub fn landmark_title(&self, l: &Landmark) -> String {
        l.kind.title(self.name(Kind::Landmark, l.key()).map_or("", |n| &n.text))
    }

    /// What most people around this place believe. The same warning as for [`Self::state_at`].
    pub fn religion_at(&self, dir: DVec3) -> Option<&Religion> {
        self.religions.get(self.religion.nearest(dir) as usize)
    }

    /// As on a map: "Faith of Orrun".
    pub fn religion_title(&self, r: &Religion) -> String {
        r.title(self.name(Kind::Religion, r.id.0).map_or("", |n| &n.text))
    }

    /// What a town (`SettlementId`) sells and buys.
    pub fn market(&self, town: u32) -> Option<&Market> {
        self.trade.markets.iter().find(|m| m.town == town)
    }

    /// The provinces of a state (index into `realms.states`), its own seat's first.
    pub fn provinces_of(&self, state: usize) -> &[Province] {
        let all = &self.realms.provinces;
        let from = all.partition_point(|p| (p.state as usize) < state);
        &all[from..all.partition_point(|p| p.state as usize <= state)]
    }

    /// Does the state of this province have others too? If not, the state's name says it all.
    pub fn shares_state(&self, province: u32) -> bool {
        self.realms.provinces.iter().find(|p| p.id.0 == province).is_some_and(|p| self.provinces_of(p.state as usize).len() > 1)
    }

    /// The sea or lake with a name at this place.
    pub fn water_at(&self, dir: DVec3) -> Option<&Place> {
        self.nature.get(self.water.nearest(dir) as usize)
    }
}

fn nothing() -> CubeField<u16> {
    CubeField { res: SOCIETY_RES, data: vec![NOBODY; 6 * (SOCIETY_RES as usize + 1).pow(2)] }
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
    people(w, &w.params.alive, None, on)
}

/// The same for a world that was changed and made again: what is still there keeps its name. `old`
/// and `old_edits` are the people of the world before, which must have the same seed.
pub fn populate_again(w: &World, old: &Alive, old_edits: &AliveEdits, on: &dyn Fn(Progress) -> bool) -> Option<Alive> {
    people(w, &w.params.alive, Some(old.before(old_edits)), on)
}

/// Settle a world again, with these settings. What is still there and still speaks its language
/// keeps its name, and states their arms.
pub fn settle_again(w: &World, params: &AliveParams, on: &dyn Fn(Progress) -> bool) -> Option<Alive> {
    let before = w.alive.as_ref().map(|a| a.before(&w.params.alive.edits));
    match w.alive.as_ref().filter(|_| only_religions_differ(w, params)) {
        Some(a) => believe_again(w, a, params, before, on),
        None => people(w, params, before, on),
    }
}

/// Is what the user did about religions the only thing that changes? Then the rest can stay. Not
/// on a finer world: there the towns and roads have moved since the religions spread.
fn only_religions_differ(w: &World, params: &AliveParams) -> bool {
    let rest = |p: &AliveParams| {
        let mut p = p.clone();
        p.edits.religions.clear();
        p.edits.borders.retain(|b| !matches!(b.what, BorderEdit::Religion(_)));
        p
    };
    let up_to_date = w.alive.as_ref().is_some_and(|a| !a.behind && !a.is_incomplete());
    // Settled again without any change: someone wants all of it made anew.
    let changed = w.params.alive != *params;
    w.normal.is_none() && up_to_date && changed && rest(&w.params.alive) == rest(params)
}

/// The same people, but their religions spread again: a second instead of the whole time.
/// The result is that of [`people`].
fn believe_again(w: &World, a: &Alive, params: &AliveParams, before: Option<Before>, on: &dyn Fn(Progress) -> bool) -> Option<Alive> {
    if !on(Progress { stage: Stage::Names, step: 0, steps: 0 }) {
        return None;
    }
    let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
    let (height_m, hy) = (&w.tectonics.height_m, w.hydrology.as_ref());
    let mean_runoff_mm = crate::water_balance(&w.params.planet, &w.climate, height_m).mean_land_runoff_mm;
    let rivers = ways::rivers_of(hy, mean_runoff_mm);
    // What the generator had before the user changed towns isn't stored: make it again.
    let towns = if params.edits.towns_of(seed).is_empty() {
        towns_for_realms(&a.society, &a.society.settlements, &[], &[])
    } else {
        let s = settle_towns(w, height_m, hy, &w.climate, &w.climate_heights, params);
        if s.society.settlements != a.society.settlements {
            return people(w, params, before, on); // another build made these towns
        }
        towns_for_realms(&s.society, &s.generated, &s.moved, &s.replaced)
    };
    let ground = RealmsInput {
        radius_m,
        height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        rivers: &rivers,
        koppen: &w.climate.koppen,
        people: &a.society.people_per_cell(),
        habitability: &a.society.habitability,
        towns: &towns,
    };
    let (religions, religion, religion_borders) = beliefs(seed, params, &ground, &a.society, &a.realms, &a.routes);
    let rows = nameless(&a.society, &a.realms, &a.nature, &a.landmarks, &religions);
    let names = give_names(seed, radius_m, &params.edits, &a.realms, &a.landmarks, &a.tongues, rows, before);
    let mut a = Alive { religions, religion, religion_borders, names, ..a.clone() };
    last_step(&mut a, seed, radius_m, params);
    Some(a)
}

/// Which religions there are, who follows them, and where they end.
fn beliefs(seed: u64, params: &AliveParams, ground: &RealmsInput, society: &Society, realms: &Realms, routes: &Routes) -> (Vec<Religion>, CubeField<u16>, Borders) {
    let edits = params.edits.of_religions(seed, society, &realms.cultures, ground.radius_m);
    let (religions, field) = religion::religions(&religion::Input { seed, radius_km: ground.radius_m / 1000.0, society, towns: ground.towns, realms, routes, tech: params.settle.tech, edits: &edits });
    let (field, borders) = rg_realms::outline(ground, seed, &field);
    (religions, field, borders)
}

/// The towns, on the ground given: the world's own or Normal's.
fn settle_towns(w: &World, height_m: &CubeField<f32>, hy: Option<&Hydrology>, climate: &rg_climate::ClimateFields, climate_heights: &rg_climate::LatLonGrid<f32>, params: &AliveParams) -> Settled {
    let input = SettleInput {
        radius_m: w.params.tectonics.radius_m,
        height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        drainage_km2: hy.map(|h| &h.drainage_km2),
        flow_dir: hy.map(|h| &h.flow_dir),
        mean_runoff_mm: crate::water_balance(&w.params.planet, climate, height_m).mean_land_runoff_mm,
        climate,
        climate_heights: Some(climate_heights),
        axial_tilt_deg: w.params.planet.axial_tilt_deg,
    };
    let seed = w.params.tectonics.seed;
    rg_settle::settle_by_hand(&input, &SettleParams { seed, ..params.settle }, &params.edits.towns_of(seed))
}

fn people(w: &World, params: &AliveParams, before: Option<Before>, on: &dyn Fn(Progress) -> bool) -> Option<Alive> {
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
    let Settled { mut society, generated, moved, replaced, .. } = settle_towns(w, height_m, hy, climate, climate_heights, params);

    if !begin(Stage::Realms) {
        return None;
    }
    let mut towns = towns_for_realms(&society, &generated, &moved, &replaced);
    for t in towns.iter_mut().filter(|t| t.generated.is_none()) {
        t.first = params.edits.first_id(seed, t.id);
    }
    let rivers = ways::rivers_of(hy, mean_runoff_mm);
    let ground = RealmsInput {
        radius_m,
        height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        rivers: &rivers,
        koppen: &climate.koppen,
        people: &society.people_per_cell(),
        habitability: &society.habitability,
        towns: &towns,
    };
    let mut realms = rg_realms::realms(&ground, &RealmParams { seed, ..params.realms }, &params.edits.of_realms(seed, &society, radius_m, height_m));

    if !begin(Stage::Names) {
        return None;
    }
    let (mut nature, water) = match hy {
        Some(hydrology) => nature::find(&nature::Input { radius_km: radius_m / 1000.0, height_m, hydrology, realms: &realms }),
        None => (Vec::new(), nothing()),
    };
    let edits = &params.edits;
    let tongues = tongues_of(&realms.cultures, &edits.presets(seed, &realms.cultures, radius_m));

    if !begin(Stage::Roads) {
        return None;
    }
    let mut routes = ways::lay(w, &rivers, &society, &realms, params);
    let deposits = finds::find(&Rocks::of(w));
    let trade = trade::trade(&trade::Input { seed, radius_km: radius_m / 1000.0, height_m, lake_depth_m: hy.map(|h| &h.lake_depth_m), climate, deposits: &deposits, society: &society, routes: &routes });
    let (mut religions, religion, religion_borders) = beliefs(seed, params, &ground, &society, &realms, &routes);
    let (plate_id, crust, boundary) = match w.normal.as_ref().and_then(|n| n.plates.as_ref()) {
        Some(p) => (&p.plate_id, &p.crust, &p.boundary),
        None => (&w.tectonics.plate_id, &w.tectonics.crust, &w.tectonics.boundary),
    };
    let found = landmarks::find(&landmarks::Input { radius_km: radius_m / 1000.0, plate_id, crust, boundary, height_m, lake_depth_m: hy.map(|h| &h.lake_depth_m), rivers: &rivers, nature: &nature, society: &society, routes: &routes, tech: params.settle.tech });
    if let Some(h) = &w.hydrology {
        nature::add_fjords(&mut nature, &h.fjords, &realms, radius_m / 1000.0);
    }
    let mut landmarks = edits.on_landmarks(seed, &found, radius_m);
    find_cultures(&mut landmarks, &realms);
    let kept = before.as_ref().map_or((&[][..], &[][..]), |b| (b.arms, b.states));
    let arms = arms::arms(&arms::Input { seed, radius_km: radius_m / 1000.0, society: &society, realms: &realms, trade: &trade, religions: &religions, landmarks: &landmarks }, kept);
    let names = give_names(seed, radius_m, edits, &realms, &landmarks, &tongues, nameless(&society, &realms, &nature, &landmarks, &religions), before);
    if let (Some(_), Some(fine)) = (&w.normal, &w.hydrology) {
        nature::follow_finer(&mut nature, fine);
        let pinned: Vec<SettlementId> = edits.towns_of(seed).iter().filter(|t| t.at.is_some()).map(|t| t.id).collect();
        move_towns(&mut society, &pinned, &w.tectonics.height_m, fine, ways::to_m3s(mean_runoff_mm));
        let seats = realms.states.iter_mut().map(|s| (s.id.0, &mut s.seat)).chain(realms.provinces.iter_mut().map(|p| (p.id.0, &mut p.seat)));
        for (id, seat) in seats {
            if let Some(t) = society.settlements.iter().find(|t| t.id.0 == id) {
                *seat = t.dir;
            }
        }
        for r in &mut religions {
            r.at = r.id.city().and_then(|id| society.settlements.iter().find(|t| t.id.0 == id)).map_or(r.at, |t| t.dir);
        }
        let on_road = |r: &Routes| -> Vec<DVec3> { r.passes.iter().map(|p| p.at).chain(r.crossings.iter().map(|c| c.at)).collect() };
        let were = on_road(&routes);
        routes.follow(radius_m / 1000.0, |id| society.settlements.iter().find(|t| t.id.0 == id).map(|t| t.dir));
        let courses = nature::Downriver::new(fine, 4.0e3);
        for s in routes.sea.iter_mut().filter(|s| s.river) {
            // Where the finer river goes another way, the line of Normal's stays.
            let Some(course) = courses.along(&s.line) else { continue };
            let last = s.line.len() - 1;
            let mut line = vec![s.line[0]]; // the ends are towns
            line.extend(course);
            line.push(s.line[last]);
            line.dedup();
            s.line = line;
        }
        landmarks::follow_finer(&mut landmarks, &were, &on_road(&routes), &w.tectonics.height_m, fine, radius_m / 1000.0);
    }
    let mut a = Alive { society, realms, tongues, nature, water, deposits, routes, trade, religions, religion, religion_borders, landmarks, relations: Vec::new(), arms, armies: Vec::new(), names, behind: false };
    last_step(&mut a, seed, radius_m, params);
    Some(a)
}

/// The people of a world with their relations and armies made anew: for probes.
pub fn with_powers(w: &World) -> Alive {
    let mut a = w.alive.clone().expect("a world with people");
    last_step(&mut a, w.params.tectonics.seed, w.params.tectonics.radius_m, &w.params.alive);
    a
}

/// The last step, after which nothing else changes: how the states stand with each other, what
/// they show of their arms, and their soldiers. It needs only what is in `a`.
fn last_step(a: &mut Alive, seed: u64, radius_m: f64, params: &AliveParams) {
    let edits = &params.edits;
    let by_hand = edits.of_arms(seed, a, radius_m);
    a.relations = relations::relations(a, seed, radius_m, &edits.of_relations(seed, a, radius_m));
    arms::show(&mut a.arms, &a.realms, &by_hand);
    a.armies = armies::armies(a, params.settle.tech, radius_m / 1000.0, &edits.of_armies(seed, a, radius_m));
}

/// The towns as the choice of states sees them: those of the generator, also where the user took
/// one away, and those by hand.
fn towns_for_realms(society: &Society, generated: &[Settlement], moved: &[(SettlementId, SettlementId)], replaced: &[SettlementId]) -> Vec<Town> {
    let row = |s: &Settlement| Town { id: s.id.0, dir: s.dir, population: s.population, capital: s.capital, generated: None, gone: false, instead_of: None, first: None };
    // Where another town stands in a lost one's cell, both are listed: two rows with one id.
    let now = |id: SettlementId| society.settlements.iter().find(|s| s.id == id && !replaced.contains(&id));
    let by_generator = generated.iter().map(|g| match now(g.id) {
        Some(s) => Town { capital: g.capital, generated: Some(g.population), ..row(s) },
        None => Town { generated: Some(g.population), gone: true, ..row(g) },
    });
    let by_hand = society.settlements.iter().filter(|s| replaced.contains(&s.id) || generated.iter().all(|g| g.id != s.id));
    let by_hand = by_hand.map(|s| Town { instead_of: moved.iter().find(|m| m.1 == s.id).map(|m| m.0.0), ..row(s) });
    by_generator.chain(by_hand).collect()
}

/// Normal's towns onto the coasts, lakes and rivers of a finer world: each to the nearest spot
/// that offers what the town had, within about one of Normal's cells. `pinned` towns stay, unless
/// their place is water here.
fn move_towns(society: &mut Society, pinned: &[SettlementId], height_m: &CubeField<f32>, hy: &Hydrology, to_m3s: f64) {
    let (lake, flow) = (&hy.lake_depth_m, &hy.drainage_km2);
    let step = flow.spacing_rad();
    let rings = (REACH_RAD / step).ceil() as usize;
    let is_sea = |d: DVec3| !is_land(height_m, d);
    let is_lake = |d: DVec3| !is_sea(d) && lake_share(lake, d) > 0.0;
    // `n` directions on a circle around `d`.
    let ring = |d: DVec3, radius: f64, n: usize| {
        let (x, y) = d.any_orthonormal_pair();
        (0..n).map(move |i| {
            let (s, c) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos_det();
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
        let on_river = |d: DVec3| t.discharge_m3s > 0.0 && flow.nearest(d) as f64 * to_m3s >= 0.5 * t.discharge_m3s as f64;
        // How much of its reasons to be here the town would keep; `None` where it can't stand.
        let keeps = |d: DVec3| {
            if is_sea(d) || is_lake(d) || taken.iter().any(|&o| o.dot(d) > (0.5 * step).cos_det()) {
                return None;
            }
            // A port's water counts for more than its river.
            Some(u8::from(on_river(d)) + 2 * u8::from(wants_shore && shore(d).is_some()))
        };
        // The nearest of the best.
        let mut best: Option<(u8, DVec3)> = None;
        if pinned.contains(&t.id) && !is_sea(t.dir) && !is_lake(t.dir) {
            best = Some((0, t.dir));
        }
        for r in if best.is_some() { 0..0 } else { 0..4 * rings + 1 } {
            // Further than `rings` only to get out of the water.
            if r > rings && best.is_some() {
                break;
            }
            for d in ring(t.dir, r as f64 * step, (6 * r).max(1)) {
                let d = flow.nearest_dir(d); // rivers run through the samples
                if let Some(k) = keeps(d).filter(|&k| best.is_none_or(|b| k > b.0)) {
                    best = Some((k, d));
                }
            }
        }
        // No dry spot at all: an island that the finer coast has drowned. It stays where it was.
        let Some((_, d)) = best else { continue };
        t.port = match (t.port, shore(d)) {
            (Some(p), Some(water)) => Some(Port { water, ..p }),
            // It lost its shore, but may still have a river.
            (Some(_), None) if on_river(d) => Some(Port { kind: PortKind::River, water: d, sea: None }),
            _ => None,
        };
        t.dir = d;
        t.elevation_m = height_m.sample(d);
        taken.push(d);
    }
}

/// Where every culture's language comes from: each family starts from a sound of its own, every
/// other culture speaks a daughter of its parent's language. `by_hand` lists cultures whose sound
/// the user chose. Parents come first in the list.
fn tongues_of(cultures: &[Culture], by_hand: &[(u32, Preset)]) -> Vec<Tongue> {
    let mut families = 0;
    let mut tongue = |c: &Culture| {
        let own = match c.parent {
            None => {
                families += 1;
                Tongue::Own { preset: Preset::ALL[(families - 1) % Preset::ALL.len()].name().into() }
            }
            Some(p) => {
                let distance = match p.kinship {
                    Kinship::Dialect => "Dialect",
                    Kinship::Sister => "Sister",
                    Kinship::Cousin => "Cousin",
                };
                Tongue::Daughter { parent: cultures[p.culture as usize].id.0, distance: distance.into() }
            }
        };
        match by_hand.iter().find(|h| h.0 == c.id.0) {
            Some((_, p)) => Tongue::Own { preset: p.name().into() },
            None => own,
        }
    };
    cultures.iter().map(&mut tongue).collect()
}

/// The languages themselves, in a book without names.
fn book_of(seed: u64, cultures: &[Culture], tongues: &[Tongue]) -> NameBook {
    let mut book = NameBook::new(seed);
    for (c, t) in cultures.iter().zip(tongues) {
        match t {
            Tongue::Own { preset } => book.add_culture(c.id.0, edits::preset(preset).expect("checked on load")),
            Tongue::Daughter { parent, distance } => {
                let distance = match distance.as_str() {
                    "Dialect" => Distance::Dialect,
                    "Sister" => Distance::Sister,
                    _ => Distance::Cousin,
                };
                book.add_related_culture(c.id.0, *parent, distance)
            }
        };
    }
    book
}

/// The culture living at a cell; where there is none, the one with the nearest hearth.
fn culture_of(r: &Realms, cell: usize, dir: DVec3) -> Option<&Culture> {
    let nearest = || r.cultures.iter().max_by(|a, b| a.hearth.dot(dir).total_cmp(&b.hearth.dot(dir)));
    r.cultures.get(r.culture.data[cell] as usize).or_else(nearest)
}

/// Everything that gets a name, sorted by (kind, id). The names are still empty.
fn nameless(s: &Society, r: &Realms, nature: &[Place], landmarks: &[Landmark], religions: &[Religion]) -> Vec<Named> {
    let empty = Name { text: String::new(), ascii: String::new(), say: String::new(), gloss: None };
    let row = |kind, id: u32, c: &Culture, setting| Named { kind, id: id as u64, culture: c.id.0, setting, name: empty.clone() };
    let mut rows: Vec<Named> = Vec::new();
    for t in &s.settlements {
        rows.extend(culture_of(r, t.id.index(), t.dir).map(|c| row(Kind::Settlement, t.id.0, c, setting(t))));
    }
    for t in &r.states {
        let c = r.cultures.get(t.culture as usize).or_else(|| culture_of(r, t.id.0 as usize, t.seat));
        rows.extend(c.map(|c| row(Kind::State, t.id.0, c, Setting::default())));
    }
    for p in &r.provinces {
        let place = s.settlements.iter().find(|t| t.id.0 == p.id.0).map(setting).unwrap_or_default();
        rows.extend(culture_of(r, p.id.0 as usize, p.seat).map(|c| row(Kind::Region, p.id.0, c, place)));
    }
    rows.extend(r.cultures.iter().map(|c| row(Kind::People, c.id.0, c, Setting::default())));
    rows.extend(nature.iter().map(|p| Named { kind: p.what.kind(), id: p.id as u64, culture: p.culture, setting: Setting::default(), name: empty.clone() }));
    rows.extend(landmark_rows(landmarks));
    rows.extend(religions.iter().map(|r| Named { kind: Kind::Religion, id: r.id.0 as u64, culture: r.culture, setting: Setting::default(), name: empty.clone() }));
    rows.sort_by_key(|n| (n.kind, n.id));
    rows
}

fn landmark_rows(landmarks: &[Landmark]) -> impl Iterator<Item = Named> {
    let name = Name { text: String::new(), ascii: String::new(), say: String::new(), gloss: None };
    landmarks.iter().filter(|l| !l.gone).map(move |l| Named { kind: Kind::Landmark, id: l.key() as u64, culture: l.culture, setting: Setting::default(), name: name.clone() })
}

/// Whose language each landmark has its name from. Where nobody lives, nothing has a name, so
/// there are no landmarks either.
fn find_cultures(landmarks: &mut Vec<Landmark>, r: &Realms) {
    if r.cultures.is_empty() {
        landmarks.clear();
    }
    for l in landmarks {
        l.culture = culture_of(r, l.cell as usize, l.at).map_or(0, |c| c.id.0);
    }
}

/// The people as they were, to keep names and arms from.
struct Before<'a> {
    names: &'a [Named],
    arms: &'a [StateArms],
    states: &'a [State],
    cultures: &'a [Culture],
    tongues: &'a [Tongue],
    edits: &'a AliveEdits,
}

impl Alive {
    fn before<'a>(&'a self, edits: &'a AliveEdits) -> Before<'a> {
        Before { names: &self.names, cultures: &self.realms.cultures, tongues: &self.tongues, edits, arms: &self.arms, states: &self.realms.states }
    }
}

impl Before<'_> {
    /// Did this culture speak the same language then? A daughter's depends on its parents'.
    fn same_language(&self, culture: u32, cultures: &[Culture], tongues: &[Tongue]) -> bool {
        let of = |cs: &[Culture], ts: &[Tongue]| cs.iter().position(|c| c.id.0 == culture).map(|i| ts[i].clone());
        match (of(self.cultures, self.tongues), of(cultures, tongues)) {
            (Some(a), Some(b)) if a == b => match a {
                Tongue::Own { .. } => true,
                Tongue::Daughter { parent, .. } => self.same_language(parent, cultures, tongues),
            },
            _ => false,
        }
    }
}

/// How far the place where a people began can move when people settle again, for it to stay the
/// same people.
const HEARTH_MOVES_M: f64 = 600_000.0;

/// The one place where things get their names. In this order: the names given by hand; what
/// had a generated name in the same language keeps it; the rest get new ones. Some provinces are
/// called after their seat, some landmarks after a town or river, and old beliefs after their people.
#[allow(clippy::too_many_arguments)]
fn give_names(seed: u64, radius_m: f64, edits: &AliveEdits, realms: &Realms, landmarks: &[Landmark], tongues: &[Tongue], mut rows: Vec<Named>, before: Option<Before>) -> Vec<Named> {
    let cultures = &realms.cultures;
    let mut book = book_of(seed, cultures, tongues);
    let by_hand = edits.placed(seed, &rows, radius_m);
    let named_after: BTreeMap<u64, (Kind, u64)> = {
        let is_there = |t: &(Kind, u64)| rows.binary_search_by_key(t, |n| (n.kind, n.id)).is_ok();
        let after = landmarks.iter().filter_map(|l| {
            let thing = match l.after? {
                NamedAfter::Town(id) => (Kind::Settlement, id as u64),
                NamedAfter::River(id) => (Kind::River, id as u64),
            };
            Some((l.key() as u64, thing))
        });
        after.filter(|a| is_there(&a.1)).collect()
    };
    let old_people = |n: &Named| ReligionId(n.id as u32).people().map(|c| (Kind::People, c as u64));
    let borrowed = |n: &Named| {
        let is = match n.kind {
            Kind::Region => !has_own_name(realms, n.id),
            Kind::Landmark => named_after.contains_key(&n.id),
            Kind::Religion => old_people(n).is_some(),
            _ => false,
        };
        is && !by_hand.iter().any(|(_, id)| *id == (n.kind, n.id))
    };
    for (i, id) in &by_hand {
        let e = &edits.names[*i];
        if let Some(n) = rows.iter().find(|n| (n.kind, n.id) == *id) {
            book.restore(n.key(), Name { text: e.text.clone(), ascii: e.ascii.clone(), say: e.say.clone(), gloss: e.gloss.clone() });
        }
    }
    if let Some(b) = before {
        // Nobody renames a town because it rains more: a culture is known by the cell where it began, so
        // a little more rain can make it another one. Only a language that the user changed brings
        // new names.
        let sounds = |e: &AliveEdits| e.sounds.iter().filter(|s| s.seed == seed).cloned().collect::<Vec<_>>();
        let all = sounds(b.edits) == sounds(edits);
        let same: Vec<u32> = cultures.iter().map(|c| c.id.0).filter(|&c| b.same_language(c, cultures, tongues)).collect();
        let not_generated: Vec<(Kind, u64)> = b.edits.placed(seed, b.names, radius_m).iter().chain(&by_hand).map(|p| p.1).collect();
        for n in rows.iter().filter(|n| !borrowed(n)) {
            let id = (n.kind, n.id);
            let Ok(i) = b.names.binary_search_by_key(&id, |o| (o.kind, o.id)) else { continue };
            if (all || b.names[i].culture == n.culture && same.contains(&n.culture)) && !not_generated.contains(&id) {
                book.restore(n.key(), b.names[i].name.clone());
            }
        }
        // A people whose hearth moved a little is still that people.
        // (One that was named by hand gets that name from its edit, wherever that finds it.)
        let by_itself = |o: &Culture| !not_generated.contains(&(Kind::People, o.id.0 as u64));
        let mut gone: Vec<&Culture> = b.cultures.iter().filter(|o| cultures.iter().all(|c| c.id != o.id) && by_itself(o)).collect();
        for c in cultures.iter().filter(|c| all && b.cultures.iter().all(|o| o.id != c.id)) {
            let far_m = |k: usize| gone[k].hearth.distance(c.hearth) * radius_m;
            let Some(k) = (0..gone.len()).min_by(|&i, &j| far_m(i).total_cmp(&far_m(j))).filter(|&k| far_m(k) < HEARTH_MOVES_M) else { continue };
            let was = (Kind::People, gone.swap_remove(k).id.0 as u64);
            let row = rows.iter().find(|n| (n.kind, n.id) == (Kind::People, c.id.0 as u64));
            if let (Some(n), Ok(i)) = (row.filter(|n| !by_hand.iter().any(|h| h.1 == (n.kind, n.id))), b.names.binary_search_by_key(&was, |o| (o.kind, o.id))) {
                book.restore(n.key(), b.names[i].name.clone());
            }
        }
    }
    let wanted: Vec<Request> = rows.iter().filter(|n| !borrowed(n)).map(Named::request).collect();
    let mut names = book.name_all(&wanted).into_iter();
    for i in 0..rows.len() {
        // Towns, states, rivers and peoples come before landmarks and religions in the list; provinces
        // get their names from towns and states.
        let n = &rows[i];
        rows[i].name = match n.kind {
            _ if !borrowed(n) => names.next().expect("one for each"),
            Kind::Landmark | Kind::Religion => {
                let after = old_people(n).filter(|_| n.kind == Kind::Religion).unwrap_or_else(|| named_after[&n.id]);
                // Only in a damaged file it isn't there.
                let i = rows.binary_search_by_key(&after, |n| (n.kind, n.id));
                i.map_or(Name { text: String::new(), ascii: String::new(), say: String::new(), gloss: None }, |i| rows[i].name.clone())
            }
            _ => province_name(realms, &rows, n.id),
        };
    }
    rows
}

/// About as many are called after their town (Utrecht) as have a name of their own (Brabant). The
/// id alone decides, so that a border that moves doesn't rename them.
fn has_own_name(realms: &Realms, province: u64) -> bool {
    let is_crownland = realms.states.iter().any(|s| s.id.0 as u64 == province);
    !is_crownland && ((province as u32).wrapping_mul(0x9E37_79B9) >> 16).is_multiple_of(2)
}

/// "March of Tesil". The towns and states in `rows` have their names already.
fn province_name(realms: &Realms, rows: &[Named], id: u64) -> Name {
    // A state founded where no town stands still has a name.
    let seat = [Kind::Settlement, Kind::State].into_iter().find_map(|kind| rows.iter().find(|n| (n.kind, n.id) == (kind, id)));
    let (text, ascii) = seat.map_or(("", ""), |n| (&n.name.text, &n.name.ascii));
    let (before, after) = match realms.provinces.iter().find(|p| p.id.0 as u64 == id).map(|p| (p.kind, p.parts)) {
        Some((ProvinceKind::Crownland, _)) => ("", " Crownland"),
        Some((ProvinceKind::March, _)) => ("March of ", ""),
        Some((ProvinceKind::Island, 1)) => ("Isle of ", ""),
        Some((ProvinceKind::Island, _)) => ("Isles of ", ""),
        _ => ("", " Province"),
    };
    Name { text: format!("{before}{text}{after}"), ascii: format!("{before}{ascii}{after}"), say: String::new(), gloss: None }
}

impl Named {
    fn key(&self) -> Key {
        // In a name book, `People` 0 is the culture itself.
        Key { culture: self.culture, kind: self.kind, id: if self.kind == Kind::People { 0 } else { self.id } }
    }

    fn request(&self) -> Request {
        Request { key: self.key(), setting: self.setting }
    }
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

/// Köppen's classes in plain words.
pub fn climate_words(koppen: u8) -> &'static str {
    match crate::koppen_code(koppen) {
        "Af" | "Am" => "rainforest climate",
        "Aw" => "savanna climate",
        "BWh" => "hot desert",
        "BWk" => "cold desert",
        "BSh" => "hot steppe",
        "BSk" => "cold steppe",
        "Csa" | "Csb" | "Csc" => "mild, dry summers",
        "Cwa" | "Cwb" | "Cwc" => "mild, dry winters",
        "Cfa" => "hot, wet summers",
        "Cfb" | "Cfc" => "mild and wet all year",
        "ET" => "tundra",
        "EF" => "ice",
        code if code.starts_with('D') => "snowy winters",
        _ => "",
    }
}

// ------------------------------------------------------------------ world file

/// Version of the `alive.*` chunks. Raise it for every new field, so that an older build refuses
/// the file instead of dropping what it doesn't know when it saves.
/// 2: rivers, seas, lakes and mountain ranges. 3: borders, states and towns by hand.
/// 4: roads and sea routes. 5: provinces, landmarks, trade and religions. 6: notes and roads by hand.
/// 7: relations. 8: arms. 9: armies. 10: fjords. 11: deposits.
pub(crate) const VERSION: u32 = 11;

/// The JSON in `alive.lists`. Keys and enum words are for ever (alive-world.md §2.6).
#[derive(Serialize, Deserialize)]
struct Lists {
    version: u32,
    total_population: f64,
    settlements: Vec<Settlement>,
    cultures: Vec<Culture>,
    states: Vec<State>,
    #[serde(default)]
    provinces: Vec<Province>,
    culture_borders: Borders,
    state_borders: Borders,
    #[serde(default)]
    province_borders: Borders,
    natural_ground: f64,
    tongues: Vec<Tongue>,
    #[serde(default)]
    nature: Vec<Place>,
    #[serde(default)]
    deposits: Vec<Deposit>,
    #[serde(default)]
    landmarks: Vec<Landmark>,
    #[serde(default)]
    relations: Vec<Relation>,
    #[serde(default)]
    arms: Vec<StateArms>,
    #[serde(default)]
    armies: Vec<StateArmy>,
    #[serde(default)]
    trade: Trade,
    #[serde(default)]
    religions: Vec<Religion>,
    #[serde(default)]
    religion_borders: Borders,
    names: Vec<NameRow>,
    #[serde(default)]
    behind: bool,
}

#[derive(Serialize, Deserialize)]
struct NameRow {
    kind: String,
    id: u64,
    culture: u32,
    /// `Setting` as words: "coast hills".
    #[serde(default)]
    place: String,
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
        place: place_words(n.setting),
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
        provinces: r.provinces.clone(),
        culture_borders: r.culture_borders.clone(),
        state_borders: r.state_borders.clone(),
        province_borders: r.province_borders.clone(),
        natural_ground: r.natural_ground,
        tongues: a.tongues.clone(),
        nature: a.nature.clone(),
        deposits: a.deposits.clone(),
        landmarks: a.landmarks.clone(),
        relations: a.relations.clone(),
        arms: a.arms.clone(),
        armies: a.armies.clone(),
        trade: a.trade.clone(),
        religions: a.religions.clone(),
        religion_borders: a.religion_borders.clone(),
        names: a.names.iter().map(row).collect(),
        behind: a.behind,
    };
    let bytes = serde_json::to_vec(&lists).expect("plain data");
    let mut chunks = vec![
        Chunk { name: "alive.lists".into(), kind: ChunkKind::Bytes, bytes },
        Chunk::f32s("alive.habitability", &s.habitability.data),
        Chunk::f32s("alive.capacity_per_km2", &s.capacity_per_km2.data),
        Chunk::f32s("alive.rural_per_km2", &s.rural_per_km2.data),
        Chunk::f32s("alive.land_km2", &s.land_km2.data),
        Chunk::u16s("alive.culture", &r.culture.data),
        Chunk::u16s("alive.state", &r.state.data),
        Chunk::u16s("alive.province", &r.province.data),
        Chunk::u16s("alive.religion", &a.religion.data),
        Chunk::u16s("alive.water", &a.water.data),
    ];
    chunks.extend(ways::to_chunks(&a.routes));
    chunks
}

/// Do the lists refer only to things that are in the file?
fn check(l: &Lists) -> Result<(), String> {
    let (cultures, states) = (l.cultures.len(), l.states.len());
    let cell = |id: u32| SettlementId::is_cell(id as u64);
    let owner = |o: u16, n: usize| o == NOBODY || (o as usize) < n;
    let borders = |b: &Borders, n: usize| b.lines.iter().all(|b| b.line.len() >= 2 && owner(b.left, n) && owner(b.right, n));
    let known = |id: &u32| l.cultures.iter().any(|c| c.id.0 == *id);
    let ok = [
        ("towns", l.settlements.iter().all(|t| cell(t.id.0))),
        ("cultures", l.cultures.iter().enumerate().all(|(i, c)| cell(c.id.0) && (c.family as usize) < cultures && c.parent.is_none_or(|p| (p.culture as usize) < i))),
        ("states", l.states.iter().all(|s| cell(s.id.0) && owner(s.culture, cultures) && s.overlord.is_none_or(|o| (o as usize) < states) && s.detached.iter().all(|d| cell(d.cell)))),
        ("provinces", l.provinces.iter().all(|p| cell(p.id.0) && (p.state as usize) < states) && l.provinces.is_sorted_by_key(|p| p.state)),
        ("borders", borders(&l.culture_borders, cultures) && borders(&l.state_borders, states) && borders(&l.province_borders, l.provinces.len())),
        ("languages", l.tongues.len() == cultures && l.tongues.iter().all(|t| match t {
            Tongue::Own { preset } => Preset::ALL.iter().any(|p| p.name() == preset),
            Tongue::Daughter { parent, distance } => known(parent) && ["Dialect", "Sister", "Cousin"].contains(&distance.as_str()),
        })),
        ("rivers, seas and mountains", l.nature.iter().all(|p| cell(p.id) && known(&p.culture) && p.into.is_none_or(|i| (i as usize) < l.nature.len()) && p.line.len() >= match p.what { What::River | What::Mountains => 2, _ => 0 })),
        ("landmarks", l.landmarks.iter().all(|m| cell(m.cell) && known(&m.culture) && (m.at.length() - 1.0).abs() < 1e-3) && l.landmarks.is_sorted_by_key(|m| m.key())),
        ("deposits", l.deposits.iter().all(|d| cell(d.cell) && (d.at.length() - 1.0).abs() < 1e-3) && l.deposits.is_sorted_by(|a, b| a.key() < b.key())),
        ("religions", l.religions.iter().enumerate().all(|(i, r)| cell(r.id.city().or(r.id.people()).unwrap_or(u32::MAX)) && r.id.people().is_none_or(|c| known(&c)) && known(&r.culture) && r.parent.is_none_or(|p| (p as usize) < i)) && borders(&l.religion_borders, l.religions.len())),
        ("goods", l.trade.markets.is_empty() || l.trade.markets.len() == l.settlements.len() && l.trade.markets.iter().zip(&l.settlements).all(|(m, t)| m.town == t.id.0)),
        ("relations", l.relations.is_sorted_by_key(|r| r.states) && l.relations.iter().all(|r| r.states[0] < r.states[1] && r.states.iter().all(|id| l.states.iter().any(|s| s.id == *id)))),
        ("arms", l.arms.is_empty() || l.arms.len() == l.states.len() && l.arms.is_sorted_by(|a, b| a.state < b.state) && l.arms.iter().all(|a| l.states.iter().any(|s| s.id == a.state))),
        ("armies", l.armies.is_empty() || l.armies.len() == l.states.len() && l.armies.is_sorted_by(|a, b| a.state < b.state) && l.armies.iter().all(|a| l.states.iter().any(|s| s.id == a.state) && a.field.iter().all(|f| f.men <= armies::MOST && match f.place {
            armies::Place::Town(id) => cell(id.0),
            armies::Place::At(d) => (d.length() - 1.0).abs() < 1e-3,
        }))),
        ("names", l.names.iter().all(|n| known(&n.culture))),
    ];
    match ok.iter().find(|(_, ok)| !ok) {
        Some((what, _)) => Err(format!("people and states: the {what} in this file don't fit together")),
        None => Ok(()),
    }
}

/// Of the lists, and of the settings in the header.
pub(crate) fn check_version(v: &serde_json::Value) -> Result<(), String> {
    match v["version"].as_u64().unwrap_or(0) {
        v if (1..=VERSION as u64).contains(&v) => Ok(()),
        v => Err(format!("this file's people and states are version {v}, and this build reads version {VERSION}. Use a newer RealmGenesis.")),
    }
}

fn place_words(s: Setting) -> String {
    let words = [(s.coast, "coast"), (s.river, "river"), (s.hills, "hills"), (s.forest, "forest"), (s.cold, "cold"), (s.dry, "dry")];
    words.into_iter().filter(|w| w.0).map(|w| w.1).collect::<Vec<_>>().join(" ")
}

fn place_from(words: &str) -> Setting {
    let has = |word| words.split(' ').any(|w| w == word);
    Setting { coast: has("coast"), river: has("river"), hills: has("hills"), forest: has("forest"), cold: has("cold"), dry: has("dry") }
}

/// The people in a world file; `Ok(None)` when it has none.
pub fn from_chunks(f: &WorldFile) -> Result<Option<Alive>, String> {
    let Some(c) = f.chunk("alive.lists") else { return Ok(None) };
    let bad = |e: serde_json::Error| format!("people and states: {e}");
    let v: serde_json::Value = serde_json::from_slice(&c.bytes).map_err(bad)?;
    check_version(&v)?;
    let l: Lists = serde_json::from_value(v).map_err(bad)?;
    check(&l)?;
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
        Ok(Named { kind, id: n.id, culture: n.culture, setting: place_from(&n.place), name: Name { text: n.text, ascii: n.ascii, say: n.say, gloss: n.gloss } })
    };
    let routes = if l.version < 4 { Routes::default() } else { ways::from_chunks(&chunk("alive.routes")?.bytes, &chunk("alive.route_points")?.as_f32s().ok_or("alive.route_points: wrong type")?)? };
    let water = if l.version < 2 { nothing() } else { owners("alive.water", l.nature.len())? };
    let society = Society {
        habitability: field("alive.habitability")?,
        capacity_per_km2: field("alive.capacity_per_km2")?,
        rural_per_km2: field("alive.rural_per_km2")?,
        land_km2: field("alive.land_km2")?,
        settlements: l.settlements,
        total_population: l.total_population,
    };
    let old = l.version < 5;
    let religion = if l.religions.is_empty() { nothing() } else { owners("alive.religion", l.religions.len())? };
    let realms = Realms {
        culture: owners("alive.culture", l.cultures.len())?,
        state: owners("alive.state", l.states.len())?,
        province: if old { nothing() } else { owners("alive.province", l.provinces.len())? },
        cultures: l.cultures,
        states: l.states,
        provinces: l.provinces,
        culture_borders: l.culture_borders,
        state_borders: l.state_borders,
        province_borders: l.province_borders,
        natural_ground: l.natural_ground,
    };
    let mut names = l.names.into_iter().map(named).collect::<Result<Vec<_>, _>>()?;
    names.sort_by_key(|n| (n.kind, n.id)); // the order of `Kind` may differ between builds
    Ok(Some(Alive { society, realms, tongues: l.tongues, nature: l.nature, water, deposits: l.deposits, routes, trade: l.trade, religions: l.religions, religion, religion_borders: l.religion_borders, landmarks: l.landmarks, relations: l.relations, arms: l.arms, armies: l.armies, names, behind: l.behind }))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use rg_routes::{RoadClass, RoadEdit, RoadEnd};
    use std::sync::OnceLock;

    /// The same for all tests, made once.
    pub(crate) fn small_world() -> World {
        static MADE: OnceLock<World> = OnceLock::new();
        let make = || {
            let mut p = crate::WorldParams::default();
            p.tectonics.res = 48;
            p.tectonics.seed = 7;
            p.erosion.canonical_res = 48; // or it would be a Draft without rivers
            crate::generate(&p)
        };
        MADE.get_or_init(make).clone()
    }

    /// The same with its people.
    pub(crate) fn peopled_world() -> World {
        static MADE: OnceLock<World> = OnceLock::new();
        let make = || {
            let mut w = small_world();
            w.alive = populate(&w, &|_| true);
            w
        };
        MADE.get_or_init(make).clone()
    }

    /// Too cold and dry for anyone: there are volcanoes, but nobody to name them.
    #[test]
    fn nobody_can_live_everywhere() {
        let mut w = small_world();
        w.params.alive.realms.generated = false;
        for people in [populate(&w, &|_| true), settle_again(&w, &w.params.alive, &|_| true)] {
            let a = people.unwrap();
            assert!(a.realms.cultures.is_empty() && a.landmarks.is_empty() && a.religions.is_empty() && !a.is_incomplete());
        }
    }

    #[test]
    fn people_survive_the_world_file() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        assert!(!a.realms.states.is_empty() && !a.society.settlements.is_empty());
        for t in &a.society.settlements {
            assert!(a.name(Kind::Settlement, t.id.0).is_some());
        }
        for t in &a.realms.states {
            assert!(a.name(Kind::State, t.id.0).is_some());
        }
        assert!(a.realms.provinces.len() >= a.realms.states.len() && !a.is_incomplete());
        for (k, s) in a.realms.states.iter().enumerate() {
            assert!(a.provinces_of(k)[0].id.0 == s.id.0 && a.provinces_of(k).iter().all(|p| p.state == k as u16));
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
        // Fjords are lines of the world itself, so a finer one has others.
        let but_fjords = |a: &Alive| a.names.iter().filter(|n| n.kind != Kind::Fjord).cloned().collect::<Vec<_>>();
        assert!(but_fjords(&a) == but_fjords(b) && a.tongues == b.tongues && a.relations == b.relations && a.arms == b.arms && a.armies == b.armies);
        assert!(a.realms.state == b.realms.state && a.realms.state_borders == b.realms.state_borders);
        // Towns may move, but only onto dry land close by.
        let (mut dry, mut river, mut on_river) = (0, 0, 0);
        let hy = fine.hydrology.as_ref().unwrap();
        for (s, t) in a.society.settlements.iter().zip(&b.society.settlements) {
            assert!(s.id == t.id && s.population == t.population);
            // Four rings of samples at most, and half a cell for the nearest sample.
            assert!(s.dir.angle_between(t.dir) < 5.0 * REACH_RAD.max(hy.drainage_km2.spacing_rad()));
            dry += usize::from(is_land(&fine.tectonics.height_m, t.dir) && lake_share(&hy.lake_depth_m, t.dir) <= 0.0);
            if t.discharge_m3s > 0.0 {
                river += 1;
                on_river += usize::from(hy.drainage_km2.nearest(t.dir) as f64 * runoff * 1e3 / 3.156e7 >= 0.5 * t.discharge_m3s as f64);
            }
        }
        let n = a.society.settlements.len();
        assert!(dry * 100 >= n * 95, "{dry} of {n} towns dry");
        for t in &b.society.settlements {
            let Some(p) = t.port.filter(|p| p.kind == PortKind::Sea) else { continue };
            assert!(!is_land(&fine.tectonics.height_m, p.water) || !is_land(&fine.tectonics.height_m, t.dir), "a harbor on dry land");
        }
        assert!(river > 0 && on_river * 100 >= river * 60, "{on_river} of {river} river towns on a river");
        // And the ground they stand on is in the file.
        let names = b.names.clone();
        let file = crate::file::to_file(&fine);
        // Names made again there are the same, though the towns stand somewhere else now.
        let town = a.society.settlements[3].id.0;
        rename(&mut fine, Kind::Settlement, town, typed("Elsewhere").unwrap());
        unname(&mut fine, Kind::Settlement, town);
        assert!(fine.alive.as_ref().unwrap().names == names);
        assert!(settle_again(&fine, &fine.params.alive, &|_| true).unwrap() == *fine.alive.as_ref().unwrap());
        let back = crate::file::from_file(&file).unwrap();
        assert!(populate(&back, &|_| true).unwrap().names == names);
    }

    /// One of everything that is stored as a word, so that renaming it in the code shows.
    fn one_of_each() -> serde_json::Value {
        use armies::{Garrison, GarrisonReason};
        use rg_arms::{Arms, Band, Charge, Charges, Chief, Edge, Field, Ordinary, Partition, Shield, Tincture};
        use rg_realms::{Border, BorderKind, CultureId, Detached, Parent, ProvinceId, Shape, StateId, To, WayOfLife};
        use rg_settle::{HandTown, SettlementClass, Site, TechLevel};
        let at = DVec3::new(0.0, 0.6, 0.8);
        let sites = [Site::Inland, Site::Riverside, Site::Confluence, Site::LakeShore, Site::LakeOutlet, Site::Coast, Site::Harbour, Site::RiverMouth];
        let classes = [SettlementClass::SmallTown, SettlementClass::Town, SettlementClass::City, SettlementClass::GreatCity];
        let ports = [None, Some(PortKind::Sea), Some(PortKind::Lake), Some(PortKind::River)];
        let town = |(i, &site): (usize, &Site)| Settlement {
            id: SettlementId(i as u32),
            dir: at,
            population: 1000,
            rank: i as u32 + 1,
            class: classes[i % 4],
            capital: i == 0,
            site,
            port: ports[i % 4].map(|kind| Port { kind, water: at, sea: (kind == PortKind::Sea).then_some(0) }),
            harbour: 0.5,
            discharge_m3s: 60.0,
            elevation_m: 12.0,
            koppen: 5,
        };
        let ways = [WayOfLife::Farmers, WayOfLife::RiverPeople, WayOfLife::Seafarers, WayOfLife::Highlanders, WayOfLife::Nomads, WayOfLife::Woodlanders];
        let kin = [Kinship::Dialect, Kinship::Sister, Kinship::Cousin];
        let culture = |(i, &way): (usize, &WayOfLife)| Culture {
            id: CultureId(i as u32),
            hearth: at,
            way,
            expansion: 1.0,
            parent: (i > 0).then(|| Parent { culture: 0, kinship: kin[i % 3] }),
            family: 0,
            land_km2: 2.0,
            people: 3.0,
        };
        let cultures: Vec<Culture> = ways.iter().enumerate().map(culture).collect();
        let border = |kind| Border { line: vec![at, DVec3::Z], left: 0, right: NOBODY, kind, natural: 0.25 };
        let borders = Borders { lines: vec![border(BorderKind::Land), border(BorderKind::Frontier), border(BorderKind::Water)] };
        let detached = vec![Detached { cell: 7, dir: at, land_km2: 1.0, by_hand: true }];
        let state = State { id: StateId(0), moved_from: Some(StateId(1)), seat: at, culture: 0, great: true, strength: 1.0, land_km2: 5.0, people: 6.0, overlord: Some(0), detached };
        let tongues = tongues_of(&cultures, &[]);
        let name = |k: &Kind| NameRow { kind: format!("{k:?}"), id: 1, culture: 0, place: "coast river hills forest cold dry".into(), text: "Thî".into(), ascii: "Thi".into(), say: "THEE".into(), gloss: Some("water".into()) };
        let arms: Vec<(Arms, Arms)> = {
            let tincture = |k: usize| Tincture::ALL[k % 8];
            let one = |k: usize| Arms {
                shield: Shield::ALL[k % 5],
                field: if k.is_multiple_of(2) { Field::Plain(tincture(k / 2)) } else { Field::Parted(Partition::ALL[k / 2 % 11], tincture(k), tincture(k + 1)) },
                band: Some(Band { ordinary: Ordinary::ALL[k % 6], edge: Edge::ALL[k % 3], tincture: tincture(k), upon: Some((Charge::Star, tincture(k))) }),
                charges: Some(Charges { charge: Charge::ALL[k], count: 3, tincture: tincture(k) }),
                chief: Some(Chief { tincture: tincture(k), upon: Some((Charge::ALL[k], tincture(k))) }),
                bordure: Some(tincture(k)),
            };
            let bare = |k: usize| Arms { band: None, charges: None, chief: None, bordure: None, ..one(k) };
            (0..Charge::ALL.len()).map(|k| (one(k), bare(k))).collect()
        };
        let lists = Lists {
            version: VERSION,
            nature: [What::Ocean, What::Sea, What::Bay, What::Lake, What::River, What::Mountains, What::Fjord].map(|what| Place { what, id: 2, culture: 0, at, room_km: 3.0, line: vec![at, at], area_km2: 4.0, summit_m: 5.0, into: Some(0) }).into(),
            deposits: finds::tests::one_of_each(at),
            landmarks: LandmarkKind::ALL.map(|kind| Landmark { kind, cell: 3, at, culture: 0, after: Some(if kind == LandmarkKind::Ferry { NamedAfter::Town(1) } else { NamedAfter::River(2) }), why: "A reason.".into(), note: "A note.".into(), by_hand: true, gone: true }).into(),
            behind: true,
            total_population: 9.0,
            settlements: sites.iter().enumerate().map(town).collect(),
            cultures,
            relations: Stance::ALL.iter().zip([Reason::SameCulture, Reason::KinCulture, Reason::SameReligion, Reason::OtherReligion, Reason::SplitReligion, Reason::NaturalBorder, Reason::OpenBorder { km: 600.0 }, Reason::Claim { by: StateId(0), provinces: vec![4] }, Reason::Unequal { stronger: StateId(2) }, Reason::History, Reason::Overlord(StateId(2))].chunks(2)).map(|(&stance, some)| Relation { states: [StateId(0), StateId(2)], stance, reasons: some.iter().map(|r| (r.clone(), -1)).collect(), by_hand: true }).collect(),
            arms: [StateId(0), StateId(2)].iter().zip(&arms).map(|(&state, &(own, shown))| StateArms { state, own, why: "its harbour".into(), shown, by_hand: true }).collect(),
            armies: vec![
                StateArmy {
                    state: StateId(0),
                    garrisons: [GarrisonReason::Seat, GarrisonReason::March, GarrisonReason::Border(StateId(2)), GarrisonReason::Pass(StateId(2)), GarrisonReason::Crossing(StateId(2)), GarrisonReason::Harbour(StateId(2)), GarrisonReason::LargeTown].map(|reason| Garrison { town: SettlementId(3), men: 200, reason }).to_vec(),
                    posts: 40,
                    field: vec![Army { of: ArmyOf::AtHome, place: armies::Place::Town(SettlementId(3)), men: 900, by_hand: false }, Army { of: ArmyOf::Against(StateId(2)), place: armies::Place::At(at), men: 900, by_hand: true }],
                },
                StateArmy { state: StateId(2), garrisons: vec![], posts: 0, field: vec![Army { of: ArmyOf::New(1), place: armies::Place::At(at), men: 5, by_hand: true }] },
            ],
            states: vec![state.clone(), State { id: StateId(2), ..state }],
            provinces: [ProvinceKind::Crownland, ProvinceKind::Plain, ProvinceKind::March, ProvinceKind::Island].map(|kind| Province { id: ProvinceId(4), seat: at, state: 0, kind, land_km2: 7.0, people: 8.0, parts: 2 }).into(),
            culture_borders: borders.clone(),
            state_borders: borders.clone(),
            province_borders: borders.clone(),
            trade: Trade { markets: sites.iter().enumerate().map(|(i, _)| Market { town: i as u32, rank: 1, sells: Good::ALL.map(|good| trade::Deal { good, with: 1 }).into(), buys: Vec::new() }).collect(), roads: vec![0.5], sea: vec![1.0] },
            religions: Belief::ALL.map(|belief| Religion { id: ReligionId(5), at, culture: 0, parent: None, belief, by_hand: true, land_km2: 1.0, people: 2.0 }).into(),
            religion_borders: borders,
            natural_ground: 0.5,
            tongues,
            names: Kind::ALL.iter().map(name).collect(),
        };
        check(&lists).unwrap();
        let edits = AliveEdits {
            names: vec![HandName { seed: 1, kind: "State".into(), id: 0, text: "Thî".into(), ascii: "Thi".into(), say: String::new(), gloss: None }],
            sounds: vec![HandSound { seed: 1, culture: 0, preset: "Loom".into() }],
            borders: {
                let (brush, ring) = (Shape::Brush { path: vec![at], radius_rad: 0.5 }, Shape::Polygon(vec![at, DVec3::Z, DVec3::X]));
                let whats = [BorderEdit::State(To::Owner(StateId(3))), BorderEdit::State(To::Nobody), BorderEdit::Culture(To::Generated), BorderEdit::Culture(To::Owner(CultureId(4))), BorderEdit::Claim(StateId(5)), BorderEdit::Province(To::Owner(ProvinceId(9))), BorderEdit::Religion(To::Owner(ReligionId(3)))];
                whats.into_iter().map(|what| HandBorder { seed: 1, area: if what == BorderEdit::Claim(StateId(5)) { ring.clone() } else { brush.clone() }, what }).collect()
            },
            landmarks: vec![HandLandmark { seed: 1, kind: LandmarkKind::Ruin, cell: 5, at, added: true, gone: false, note: "Haunted.".into() }],
            states: vec![HandState { seed: 1, id: StateId(6), exists: false }],
            religions: vec![HandReligion { seed: 1, town: 6, exists: true }],
            notes: vec![HandNote { seed: 1, kind: "River".into(), id: 5, text: "Holy.".into() }],
            roads: [RoadEdit::Build { from: 1, to: 2, class: RoadClass::Side }, RoadEdit::Remove { at, ends: [RoadEnd::Town(1), RoadEnd::Fork(at)] }].map(|what| HandRoad { seed: 1, what }).into(),
            relations: vec![HandRelation { seed: 1, states: [StateId(0), StateId(2)], stance: Stance::Allied }],
            armies: [ArmyOf::AtHome, ArmyOf::Against(StateId(0)), ArmyOf::New(4)].map(|of| HandArmy { seed: 1, state: StateId(2), of, at: Some(at), men: Some(0) }).to_vec(),
            arms: arms.iter().flat_map(|a| [a.0, a.1]).map(|arms| HandArms { seed: 1, state: StateId(2), arms, drawn: true }).collect(),
            buildings: [rg_scenery::Style::Gabled, rg_scenery::Style::Hipped, rg_scenery::Style::Flat, rg_scenery::Style::Huts, rg_scenery::Style::Longhouses, rg_scenery::Style::TreeCity, rg_scenery::Style::Modern, rg_scenery::Style::Future]
                .map(|style| HandBuildings { seed: 1, town: 3, state: true, style, share: 0.5 }).to_vec(),
            towns: vec![TownEdit { seed: 1, town: HandTown { id: SettlementId(7), instead_of: Some(SettlementId(8)), at: Some(at), population: Some(9) }, first: Some(SettlementId(3)) }],
        };
        let tech = [TechLevel::EarlyFarming, TechLevel::Classical, TechLevel::Medieval, TechLevel::EarlyModern, TechLevel::EarlyIndustrial];
        serde_json::json!({
            "lists": lists,
            "routes": ways::tests::one_of_each(),
            "settings": AliveParams { edits, ..Default::default() },
            "technology": tech,
            "presets": Preset::ALL.map(|p| p.name()),
        })
    }

    /// If this fails, files that people have saved can't be read any more: keep the old words
    /// (`#[serde(rename = "…")]`), or raise `VERSION` and keep a way to read the old one.
    /// `BLESS=1` writes the sample again: only before real files of that version exist.
    #[test]
    fn the_words_in_the_file_stay() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/alive-11.json");
        let now = serde_json::to_string_pretty(&one_of_each()).unwrap() + "\n";
        if std::env::var_os("BLESS").is_some() {
            std::fs::create_dir_all(std::path::Path::new(path).parent().unwrap()).unwrap();
            std::fs::write(path, &now).unwrap();
        }
        let kept = std::fs::read_to_string(path).unwrap();
        let kept: serde_json::Value = serde_json::from_str(&kept).unwrap();
        assert_eq!(serde_json::from_str::<serde_json::Value>(&now).unwrap(), kept);
        let lists: Lists = serde_json::from_value(kept["lists"].clone()).unwrap();
        assert_eq!(serde_json::to_value(&lists).unwrap(), kept["lists"]);
        ways::from_chunks(kept["routes"].to_string().as_bytes(), &[0.6, 0.8, 0.0].repeat(8)).unwrap();

        // Older files. Version 1 has no rivers and seas: the app offers to make the people again.
        for (version, text) in [(1, include_str!("../tests/data/alive-1.json")), (2, include_str!("../tests/data/alive-2.json")), (3, include_str!("../tests/data/alive-3.json")), (4, include_str!("../tests/data/alive-4.json")), (5, include_str!("../tests/data/alive-5.json")), (6, include_str!("../tests/data/alive-6.json")), (7, include_str!("../tests/data/alive-7.json")), (8, include_str!("../tests/data/alive-8.json")), (9, include_str!("../tests/data/alive-9.json")), (10, include_str!("../tests/data/alive-10.json"))] {
            let old: serde_json::Value = serde_json::from_str(text).unwrap();
            check_version(&old["lists"]).unwrap();
            let lists: Lists = serde_json::from_value(old["lists"].clone()).unwrap();
            check(&lists).unwrap();
            assert_eq!(lists.nature.is_empty(), version < 2);
            let settings: AliveParams = serde_json::from_value(old["settings"].clone()).unwrap();
            assert!(settings.edits.borders.is_empty() == (version < 3) && !settings.edits.names.is_empty());
        }
    }

    #[test]
    fn damaged_and_newer_files_are_refused() {
        let file = |v: &serde_json::Value| WorldFile { header: serde_json::json!({}), chunks: vec![Chunk { name: "alive.lists".into(), kind: ChunkKind::Bytes, bytes: serde_json::to_vec(&v["lists"]).unwrap() }] };
        let refuse = |change: &dyn Fn(&mut serde_json::Value), says: &str| {
            let mut v = one_of_each();
            change(&mut v["lists"]);
            let e = from_chunks(&file(&v)).unwrap_err();
            assert!(e.contains(says), "{e}");
        };
        refuse(&|l| l["version"] = (VERSION + 1).into(), "newer RealmGenesis");
        refuse(&|l| l["state_borders"]["lines"][0]["line"] = serde_json::json!([]), "borders");
        refuse(&|l| l["cultures"][1]["parent"]["culture"] = 4.into(), "cultures");
        refuse(&|l| l["states"][0]["overlord"] = 9.into(), "states");
        refuse(&|l| l["provinces"][0]["state"] = 1.into(), "provinces");
        refuse(&|l| l["tongues"][1]["Daughter"]["parent"] = 99.into(), "languages");
        refuse(&|l| l["deposits"][1]["cell"] = 0.into(), "deposits");
        refuse(&|l| l["deposits"][1]["why"] = "magic".into(), "unknown kind of deposit");
        refuse(&|l| l["settlements"][0]["id"] = 4_000_000.into(), "towns");
        refuse(&|_| (), "missing chunk"); // the lists are fine, the fields aren't there
    }

    #[test]
    fn stops_when_asked() {
        let w = small_world();
        for stop_at in [Stage::Towns, Stage::Realms, Stage::Names, Stage::Roads] {
            assert!(populate(&w, &|p| p.stage != stop_at).is_none());
        }
    }
}
