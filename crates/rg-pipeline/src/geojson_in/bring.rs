//! Writing what was found into the world's settings, as things made by hand.

use super::{Area, Choice, Found, LeftOut, LonLat, NamedPlace, dir, leave_out, raster};
use crate::alive::rg_realms::{Shape as Ground, StateId, To};
use crate::alive::rg_settle::{HandTown, SettlementId};
use crate::alive::{BorderEdit, HandBorder, HandLandmark, HandName, HandState, Landmark, TownEdit, society_grid, typed};
use crate::by_hand::{self, Lake, NARROWEST_LAKE_KM, River, Shape, WIDEST_LAKE_KM};
use crate::{World, WorldParams};
use glam::DVec3;
use rg_geo::DetMath;
use rg_names::Kind;
use rg_tectonics::grid::Grid;
use rg_tectonics::mask::Placement;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Every drawn river gets water of its own, enough to be shown, and the world makes the small ones
/// by itself. So only the longest come in. Own choices.
const MOST_RIVERS: usize = 200;
const SHORTEST_RIVER_KM: f64 = 100.0;
/// Closer points say nothing to cells of 31 km.
const RIVER_STEP_KM: f64 = 5.0;
/// The same for borders, whose cells are about 40 km wide.
const BORDER_STEP_KM: f64 = 10.0;
const MOST_BORDER_POINTS: f64 = 600.0;
/// A lake of which the file gives no depth gets what the app's lake tool begins with.
const LAKE_DEPTH_M: f64 = 200.0;

/// What came in, as sentences for the user.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    pub done: Vec<String>,
    /// What the file had and the world couldn't take, also what was left out while reading.
    pub left_out: Vec<LeftOut>,
    /// Things that came in but need a look.
    pub notes: Vec<String>,
    /// The ground is another one: the world has to be made again. Otherwise it is enough to settle
    /// the people again.
    pub ground: bool,
}

/// Put the chosen parts into `params`, for the world of its seed. `world`: the shown one, if it
/// has this seed; it tells which towns and landmarks are there already.
///
/// Nothing is checked against the ground: it may be another one by the time the world is made.
/// Towns in the sea wait, as they do after any change of the land.
pub fn bring_in(found: &Found, choice: Choice, params: &mut WorldParams, world: Option<&World>) -> Result<Report, String> {
    let mut b = Bring {
        seed: params.tectonics.seed,
        radius_km: params.tectonics.radius_m / 1000.0,
        grid: society_grid(),
        world: world.filter(|w| w.params.tectonics.seed == params.tectonics.seed),
        coast: None,
        report: Report { left_out: found.left_out.clone(), ..Report::default() },
    };
    // Into a copy, so that an error changes nothing.
    let mut new = params.clone();
    if choice.land && !found.land.is_empty() {
        b.land(found, &mut new)?;
    }
    if choice.lakes {
        b.lakes(&found.lakes, &mut new);
    }
    if choice.rivers {
        b.rivers(&found.rivers, &mut new);
    }
    if choice.towns {
        b.towns(&found.towns, &mut new);
    }
    if choice.states {
        b.states(found, choice.towns, &mut new);
    }
    if choice.landmarks {
        b.landmarks(&found.landmarks, &mut new);
    }
    if choice.names {
        b.names(&found.names, &mut new);
    }
    *params = new;
    Ok(b.report)
}

struct Bring<'a> {
    seed: u64,
    radius_km: f64,
    /// Towns, states and landmarks are numbered by its cells.
    grid: Grid,
    world: Option<&'a World>,
    /// The coast that comes in with the file.
    coast: Option<Vec<f32>>,
    report: Report,
}

/// "1 town", "2 towns".
fn count(n: usize, one: &str) -> String {
    format!("{n} {one}{}", if n == 1 { "" } else { "s" })
}

impl Bring<'_> {
    fn leave_out(&mut self, what: &str, why: &str, n: usize) {
        leave_out(&mut self.report.left_out, what, why, n);
    }

    fn cell(&self, p: LonLat) -> u32 {
        SettlementId::at(&self.grid, dir(p)).0
    }

    fn km(&self, a: DVec3, b: DVec3) -> f64 {
        a.angle_between(b) * self.radius_km
    }

    fn land(&mut self, found: &Found, params: &mut WorldParams) -> Result<(), String> {
        let coverage = raster::coverage(&found.land);
        if coverage.iter().all(|c| *c < 0.5) {
            return Err("The land in this file is too small to see: the map of coasts has a point every 10 km.".into());
        }
        let png = raster::png(&coverage)?;
        let mut mask = crate::import::mask_from_bytes(png, "png", Placement::WorldEquirect)?;
        mask.name = "Land from GeoJSON".into();
        let c = &mut params.tectonics.conditioning;
        c.masks.push(Arc::new(mask));
        c.strict = true;
        self.coast = Some(coverage);
        self.report.ground = true;
        self.report.done.push(format!("The coasts of {}. Everything else becomes sea.", count(found.land.len(), "area")));
        Ok(())
    }

    /// Is this land, as far as that is known?
    fn is_land(&self, p: LonLat) -> Option<bool> {
        if let Some(c) = &self.coast {
            let x = ((p[0] + 180.0) / 360.0).rem_euclid(1.0) * raster::WIDTH as f64;
            let y = (90.0 - p[1]) / 180.0 * raster::HEIGHT as f64;
            return Some(c[(y as usize).min(raster::HEIGHT - 1) * raster::WIDTH + (x as usize).min(raster::WIDTH - 1)] >= 0.5);
        }
        self.world.map(|w| rg_terrain::is_land(&w.tectonics.height_m, dir(p)))
    }

    fn lakes(&mut self, lakes: &[Area], params: &mut WorldParams) {
        let (mut done, mut small) = (0, 0);
        for l in lakes {
            // Of several parts the largest is the lake.
            let bands = l.parts.iter().filter_map(|p| band(&p[0], self.radius_km));
            let Some(band) = bands.max_by(|p, q| p.area_km2.total_cmp(&q.area_km2)) else {
                small += 1;
                continue;
            };
            let depth_m = l.depth_m.unwrap_or(LAKE_DEPTH_M).clamp(5.0, by_hand::DEEPEST_LAKE_M);
            let lake = Lake { path: band.path, width_km: band.width_km, depth_m };
            if !self.draw(Shape::Lake(lake), params) {
                continue;
            }
            done += 1;
            if !is_numbered(&l.name, "lake") {
                let cell = SettlementId::at(&self.grid, band.middle).0;
                self.name(params, Kind::Lake, cell, &l.name);
            }
        }
        self.leave_out("Small lakes", "A lake by hand is at least 80 km wide. The world makes its own small ones.", small);
        if done > 0 {
            self.report.done.push(format!("{}, as bands of the same area and length.", count(done, "lake")));
        }
    }

    /// Add to the drawings of the terrain. Too many are refused there; they are counted here.
    fn draw(&mut self, shape: Shape, params: &mut WorldParams) -> bool {
        let edits = &mut params.tectonics.by_hand;
        match edits.add(shape, self.seed) {
            Ok(_) => {
                self.report.ground = true;
                true
            }
            Err(why) => {
                self.leave_out("Lakes and rivers", &why, 1);
                false
            }
        }
    }

    fn rivers(&mut self, rivers: &[super::River], params: &mut WorldParams) {
        let mut lines: Vec<(f64, &str, Vec<LonLat>, Vec<DVec3>)> = Vec::new();
        let mut short = 0;
        for r in rivers {
            let mut line = r.line.clone();
            // From the source to the mouth. A line that begins in the sea was drawn upstream.
            if let (Some(false), Some(true)) = (self.is_land(line[0]), self.is_land(line[line.len() - 1])) {
                line.reverse();
            }
            let all: Vec<DVec3> = line.iter().map(|p| dir(*p)).collect();
            let length: f64 = all.windows(2).map(|w| self.km(w[0], w[1])).sum();
            if length < SHORTEST_RIVER_KM {
                short += 1;
                continue;
            }
            let path = self.thin(&all, RIVER_STEP_KM, false);
            lines.push((length, &r.name, line, path));
        }
        // The long ones first: where two meet, the later one ends.
        lines.sort_by(|p, q| q.0.total_cmp(&p.0));
        let more = lines.len().saturating_sub(MOST_RIVERS);
        lines.truncate(MOST_RIVERS);
        let mut done = 0;
        for (_, name, line, path) in lines {
            if !self.draw(Shape::River(River { path }), params) {
                continue;
            }
            done += 1;
            if !is_numbered(name, "river") {
                let mouth = self.cell(line[line.len() - 1]);
                self.name(params, Kind::River, mouth, name);
            }
        }
        self.leave_out("Short rivers", "Under 100 km, the world makes its own.", short);
        self.leave_out("More rivers", "The 200 longest come in. The world adds its own to them.", more);
        if done > 0 {
            self.report.done.push(format!("{}, from source to mouth.", count(done, "river")));
        }
    }

    /// Fewer points, each at least `step_km` from the last. Ends stay.
    fn thin(&self, all: &[DVec3], step_km: f64, ring: bool) -> Vec<DVec3> {
        let mut out = vec![all[0]];
        for p in &all[1..] {
            if self.km(out[out.len() - 1], *p) >= step_km {
                out.push(*p);
            }
        }
        let last = all[all.len() - 1];
        if !ring && out[out.len() - 1] != last {
            if out.len() > 1 {
                out.pop();
            }
            out.push(last);
        }
        out
    }

    fn towns(&mut self, towns: &[super::Town], params: &mut WorldParams) {
        let mut by_cell: BTreeMap<u32, &super::Town> = BTreeMap::new();
        let (mut close, mut wet) = (0, 0);
        for t in towns {
            let cell = self.cell(t.at);
            let weight = |t: &super::Town| (t.capital, t.people.unwrap_or(0));
            match by_cell.get(&cell) {
                Some(other) if weight(other) >= weight(t) => close += 1,
                Some(_) => {
                    close += 1;
                    by_cell.insert(cell, t);
                }
                None => _ = by_cell.insert(cell, t),
            }
        }
        let mut capitals = 0;
        for (&cell, t) in &by_cell {
            wet += usize::from(self.is_land(t.at) == Some(false));
            let (id, at) = (SettlementId(cell), Some(dir(t.at)));
            let edits = &mut params.alive.edits;
            // A town by hand that stands there already becomes this one.
            match edits.towns.iter_mut().find(|e| e.seed == self.seed && e.town.id == id && e.town.at.is_some()) {
                Some(e) => (e.town.at, e.town.population) = (at, t.people.or(e.town.population)),
                None => edits.towns.push(TownEdit { seed: self.seed, town: HandTown { id, instead_of: None, at, population: t.people }, first: None }),
            }
            self.name(params, Kind::Settlement, cell, &t.name);
            if t.capital {
                self.found_state(params, cell);
                capitals += 1;
            }
        }
        self.leave_out("Towns beside another", "Towns need about 40 km between them. The larger one comes in.", close);
        if !by_cell.is_empty() {
            let seats = if capitals > 0 { format!(", {capitals} of them the seat of a state") } else { String::new() };
            self.report.done.push(format!("{}{seats}. The world's own towns stay too.", count(by_cell.len(), "town")));
        }
        if wet > 0 {
            self.report.notes.push(format!("{} in the sea. {} there is land.", if wet == 1 { "1 town lies".into() } else { format!("{wet} towns lie") }, if wet == 1 { "It waits until" } else { "They wait until" }));
        }
    }

    fn found_state(&self, params: &mut WorldParams, seat: u32) {
        let states = &mut params.alive.edits.states;
        states.retain(|s| s.seed != self.seed || s.id != StateId(seat));
        states.push(HandState { seed: self.seed, id: StateId(seat), exists: true });
    }

    /// A state is its seat and the land that it is painted over.
    fn states(&mut self, found: &Found, with_towns: bool, params: &mut WorldParams) {
        // (cell, name, people, capital, place) of every town there will be.
        let mut towns: Vec<(u32, String, u32, bool, DVec3)> = Vec::new();
        if with_towns {
            towns.extend(found.towns.iter().map(|t| (self.cell(t.at), t.name.clone(), t.people.unwrap_or(0), t.capital, dir(t.at))));
        }
        let first_of_world = towns.len();
        if let Some(a) = self.world.and_then(|w| w.alive.as_ref()) {
            let name = |id| a.name(Kind::Settlement, id).map_or(String::new(), |n| n.text.clone());
            let seat = |id| a.realms.states.iter().any(|s| s.id.0 == id);
            towns.extend(a.society.settlements.iter().map(|t| (t.id.0, name(t.id.0), t.population, seat(t.id.0), t.dir)));
        }
        let mut ready: Vec<(f64, u32, &str, Vec<Vec<DVec3>>)> = Vec::new();
        let (mut nameless, mut holes, mut small) = (0, 0, 0);
        for s in &found.states {
            holes += s.parts.iter().filter(|p| p.len() > 1).count();
            let mut area = 0.0;
            let mut rings = Vec::new();
            for p in &s.parts {
                let all: Vec<DVec3> = p[0].iter().map(|p| dir(*p)).collect();
                let around: f64 = all.windows(2).map(|w| self.km(w[0], w[1])).sum();
                let ring = self.thin(&all, BORDER_STEP_KM.max(around / MOST_BORDER_POINTS), true);
                if ring.len() < 3 {
                    small += 1;
                    continue;
                }
                area += flat_area_km2(&p[0], self.radius_km).0;
                rings.push(ring);
            }
            let inside = |at: DVec3| rings.iter().any(|r| Ground::Polygon(r.clone()).contains(at));
            // Our own number first, then the name of the seat, then the chief town inside.
            let known = s.seat_id.and_then(|id| towns.iter().find(|t| t.0 == id && inside(t.4)));
            let called = || towns.iter().find(|t| !s.seat.is_empty() && t.1 == s.seat && inside(t.4));
            let chief = || {
                let of = |list: &'_ [(u32, String, u32, bool, DVec3)]| list.iter().enumerate().filter(|t| inside(t.1.4)).max_by_key(|t| (t.1.3, t.1.2)).map(|t| t.0);
                of(&towns[..first_of_world]).or_else(|| of(&towns[first_of_world..]).map(|k| k + first_of_world)).map(|k| &towns[k])
            };
            match known.or_else(called).or_else(chief) {
                Some(t) if !ready.iter().any(|r| r.1 == t.0) => ready.push((area, t.0, &s.name, rings)),
                _ => nameless += 1,
            }
        }
        // The small ones last: paint that comes later lies on top, and a small state can lie in a
        // hole of a large one.
        ready.sort_by(|p, q| q.0.total_cmp(&p.0));
        let done = ready.len();
        for (_, seat, name, rings) in ready {
            self.found_state(params, seat);
            self.name(params, Kind::State, seat, name);
            let id = StateId(seat);
            let borders = &mut params.alive.edits.borders;
            // What was painted for it before is about other borders.
            borders.retain(|b| b.seed != self.seed || b.what != BorderEdit::State(To::Owner(id)));
            borders.extend(rings.into_iter().map(|r| HandBorder { seed: self.seed, what: BorderEdit::State(To::Owner(id)), area: Ground::Polygon(r) }));
        }
        self.leave_out("States without a seat", "A state needs a town inside it that rules no other. Bring the towns in too.", nameless);
        self.leave_out("Small parts of states", "Under about 20 km across; they go to the state beside them.", small);
        if holes > 0 {
            self.report.notes.push("Free land inside a state can't be kept: it belongs to the state, unless another one lies there.".into());
        }
        if done > 0 {
            self.report.done.push(format!("{} with their borders, to about 40 km. The world's own states stay around them.", count(done, "state")));
        }
    }

    fn landmarks(&mut self, marks: &[super::Mark], params: &mut WorldParams) {
        let (mut done, mut twice) = (0, 0);
        let mut seen = std::collections::BTreeSet::new();
        for m in marks {
            let cell = self.cell(m.at);
            if !seen.insert((format!("{:?}", m.kind), cell)) {
                twice += 1;
                continue;
            }
            // One that the world has there already only gets its name.
            let own = self.world.and_then(|w| w.alive.as_ref()).and_then(|a| a.sights().find(|l| !l.by_hand && (l.kind, l.cell) == (m.kind, cell)));
            let added = own.is_none();
            let edits = &mut params.alive.edits;
            edits.landmarks.retain(|e| (e.seed, e.kind, e.cell, e.added) != (self.seed, m.kind, cell, added));
            if added || !m.note.is_empty() {
                edits.landmarks.push(HandLandmark { seed: self.seed, kind: m.kind, cell, at: own.map_or(dir(m.at), |l| l.at), added, gone: false, note: m.note.clone() });
            }
            let key = Landmark { kind: m.kind, cell, at: dir(m.at), culture: 0, after: None, why: String::new(), note: String::new(), by_hand: added, gone: false }.key();
            self.name(params, Kind::Landmark, key, &m.name);
            done += 1;
        }
        self.leave_out("Landmarks beside another", "Two of the same kind need about 40 km between them.", twice);
        if done > 0 {
            self.report.done.push(format!("{}.", count(done, "landmark")));
        }
    }

    fn names(&mut self, names: &[NamedPlace], params: &mut WorldParams) {
        for n in names {
            let id = n.id.filter(|id| SettlementId::is_cell(*id as u64)).unwrap_or_else(|| self.cell(n.at));
            self.name(params, n.kind, id, &n.name);
        }
        if !names.is_empty() {
            self.report.done.push(format!("{} of seas, lakes, ranges and rivers. Each goes to the nearest of its kind.", count(names.len(), "name")));
        }
    }

    /// A name by hand. Without one, the world thinks of its own.
    fn name(&self, params: &mut WorldParams, kind: Kind, id: u32, text: &str) {
        let Some(n) = typed(text) else { return };
        let (word, id) = (format!("{kind:?}"), id as u64);
        let names = &mut params.alive.edits.names;
        names.retain(|e| e.seed != self.seed || e.kind != word || e.id != id);
        names.push(HandName { seed: self.seed, kind: word, id, text: n.text, ascii: n.ascii, say: n.say, gloss: n.gloss });
    }
}

/// Our export calls things without a name "River 12". That is no name to keep.
fn is_numbered(name: &str, word: &str) -> bool {
    name.to_lowercase().strip_prefix(word).is_some_and(|rest| rest.trim().chars().all(|c| c.is_ascii_digit()))
}

/// A lake as the tool draws one: a line and the width around it.
struct Band {
    path: Vec<DVec3>,
    width_km: f64,
    middle: DVec3,
    area_km2: f64,
}

/// The area of a ring and its middle, km, on a flat map that is true to area along its own middle
/// latitude. Good enough for lakes and for which of two states is larger.
fn flat_area_km2(ring: &[LonLat], radius_km: f64) -> (f64, LonLat) {
    let n = ring.len() as f64;
    let mid = [ring.iter().map(|p| p[0]).sum::<f64>() / n, ring.iter().map(|p| p[1]).sum::<f64>() / n];
    let flat = to_flat(mid, radius_km);
    let twice: f64 = (0..ring.len()).map(|k| (flat(ring[k]), flat(ring[(k + 1) % ring.len()]))).map(|(p, q)| p[0] * q[1] - p[1] * q[0]).sum();
    (0.5 * twice.abs(), mid)
}

/// East and north of `mid`, km.
fn to_flat(mid: LonLat, radius_km: f64) -> impl Fn(LonLat) -> [f64; 2] {
    let (north, east) = (radius_km.to_radians(), radius_km.to_radians() * mid[1].to_radians().cos_det());
    move |p| [(p[0] - mid[0]) * east, (p[1] - mid[1]) * north]
}

/// The band with the area and length of this outline. `None`: too small for one.
fn band(ring: &[LonLat], radius_km: f64) -> Option<Band> {
    use std::f64::consts::{FRAC_PI_4, PI};
    let (area_km2, mid) = flat_area_km2(ring, radius_km);
    if area_km2 < FRAC_PI_4 * NARROWEST_LAKE_KM * NARROWEST_LAKE_KM {
        return None;
    }
    // Its long axis: the way its points are spread most.
    let flat = to_flat(mid, radius_km);
    let points: Vec<[f64; 2]> = ring.iter().map(|p| flat(*p)).collect();
    let sum = |f: fn(&[f64; 2]) -> f64| points.iter().map(f).sum::<f64>();
    let angle = 0.5 * (2.0 * sum(|p| p[0] * p[1])).atan2_det(sum(|p| p[0] * p[0] - p[1] * p[1]));
    let axis = [angle.cos_det(), angle.sin_det()];
    let along = |p: &[f64; 2]| p[0] * axis[0] + p[1] * axis[1];
    let (low, high) = points.iter().map(along).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
    let length = high - low;
    // A band of length L and width w, with round ends, covers (L - w) w + π w² / 4.
    let k = 1.0 - FRAC_PI_4;
    let under = length * length - 4.0 * k * area_km2;
    let width = if under > 0.0 { (length - under.sqrt()) / (2.0 * k) } else { (4.0 * area_km2 / PI).sqrt() };
    let width_km = width.clamp(NARROWEST_LAKE_KM, WIDEST_LAKE_KM);
    // Where the width had to change, the length follows, so that the area stays.
    let between = ((area_km2 - FRAC_PI_4 * width_km * width_km) / width_km).max(0.0);
    let centre = 0.5 * (low + high);
    let east = radius_km.to_radians() * mid[1].to_radians().cos_det().max(0.01);
    let at = |t: f64| dir([mid[0] + t * axis[0] / east, mid[1] + t * axis[1] / radius_km.to_radians()]);
    let steps = (between / 50.0).ceil() as usize;
    let path = if steps == 0 { vec![at(centre)] } else { (0..=steps).map(|s| at(centre + between * (s as f64 / steps as f64 - 0.5))).collect() };
    Some(Band { path, width_km, middle: at(centre), area_km2 })
}
