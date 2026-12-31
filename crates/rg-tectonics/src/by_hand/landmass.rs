//! A landmass that the author moved, turned or made larger or smaller
//! (`docs/design/move-land.md`): which land it is, and where each of its places goes.
//!
//! Only shapes in here. `crate::moved` lifts the crust off and sets it down.

use super::{ByHand, Edit, NARROWEST_KM, NARROWEST_LAKE_KM, Shape, WIDEST_KM, WIDEST_LAKE_KM};
use crate::grid::Grid;
use crate::mask::Stroke;
use glam::DVec3;
use rg_geo::{CubeField, DetMath};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// A landmass taken from one place to another.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Move {
    pub land: Region,
    /// Its middle before and after (unit vectors).
    pub from: DVec3,
    pub to: DVec3,
    /// Degrees clockwise about its middle, seen from above. 0 = what faced north still does.
    #[serde(default)]
    pub turn_deg: f64,
    /// 1 = as large as it was.
    #[serde(default = "one")]
    pub size: f64,
}

fn one() -> f64 {
    1.0
}

/// How much smaller and larger land can be made.
pub const SMALLEST: f64 = 0.5;
pub const LARGEST: f64 = 2.0;

/// A part of the globe: a landmass with its islands and the sea around it. The cut runs through water,
/// so it can be coarse: a coast that differs a little at a finer preset still lies on its own side.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Region {
    /// How many samples of a cube grid with [`REGION_RES`] cells per edge lie outside, then inside,
    /// then outside again, and so on.
    runs: Vec<u32>,
}

/// 78 km on Earth.
const REGION_RES: u32 = 128;

/// A [`Region`] ready to be asked.
pub struct Inside(CubeField<u8>);

impl Inside {
    pub fn holds(&self, d: DVec3) -> bool {
        self.0.nearest(d) > 0
    }

    /// Whether most of a line lies in it.
    fn holds_most(&self, path: &[DVec3]) -> bool {
        2 * path.iter().filter(|p| self.holds(**p)).count() > path.len()
    }
}

impl Region {
    fn of(inside: impl Fn(DVec3) -> bool) -> Self {
        let (mut runs, mut now) = (vec![0], false);
        for (_, _, _, _, d) in CubeField::<u8>::new(REGION_RES).iter_samples() {
            if inside(d) != now {
                now = !now;
                runs.push(0);
            }
            let last = runs.len() - 1;
            runs[last] += 1;
        }
        Self { runs }
    }

    pub fn open(&self) -> Inside {
        let mut field = CubeField::<u8>::new(REGION_RES);
        let mut at = 0;
        for (k, &run) in self.runs.iter().enumerate() {
            let end = (at + run as usize).min(field.data.len());
            field.data[at..end].fill((k % 2) as u8);
            at = end;
        }
        Inside(field)
    }

    fn is_whole(&self) -> bool {
        let all = CubeField::<u8>::new(REGION_RES).data.len() as u64;
        self.runs.len() > 1 && self.runs.iter().map(|&r| r as u64).sum::<u64>() == all
    }
}

/// The way from the old place to the new one, and back. A turn of the globe (north stays north), then a stereographic
/// scaling about the new middle: it keeps every shape and angle, and however large the land, no part
/// of it can come out on top of another. (Its edges grow a little less than its middle.)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Way {
    /// The rows of the turn.
    rows: [DVec3; 3],
    to: DVec3,
    size: f64,
}

impl Way {
    pub fn of(m: &Move) -> Self {
        let to = m.to.normalize();
        let (east, north) = compass(m.from.normalize());
        let (east_now, north_now) = compass(to);
        // Clockwise, seen from above.
        let (s, c) = m.turn_deg.to_radians().sin_cos_det();
        let (east_now, north_now) = (east_now * c - north_now * s, north_now * c + east_now * s);
        let turned = |v: DVec3| east_now * v.dot(east) + north_now * v.dot(north) + to * v.dot(m.from.normalize());
        let [x, y, z] = [DVec3::X, DVec3::Y, DVec3::Z].map(turned);
        Self { rows: [DVec3::new(x.x, y.x, z.x), DVec3::new(x.y, y.y, z.y), DVec3::new(x.z, y.z, z.z)], to, size: m.size }
    }

    /// Where a place of the land goes.
    pub fn there(&self, d: DVec3) -> DVec3 {
        let [a, b, c] = self.rows;
        scaled(DVec3::new(a.dot(d), b.dot(d), c.dot(d)), self.to, self.size)
    }

    /// Where the ground at `d` came from.
    pub fn back(&self, d: DVec3) -> DVec3 {
        let q = scaled(d, self.to, 1.0 / self.size);
        let [a, b, c] = self.rows;
        (a * q.x + b * q.y + c * q.z).normalize()
    }

    /// How much larger things are at `d`, a place after the move.
    pub fn grown(&self, d: DVec3) -> f64 {
        let q = scaled(d, self.to, 1.0 / self.size);
        let far = (1.0 - q.dot(self.to)) / (1.0 + q.dot(self.to)).max(1e-9); // tan² of half the angle
        self.size * (1.0 + far) / (1.0 + self.size * self.size * far)
    }
}

/// East and north at a place. At the poles, north is where it was on the way there from the south
/// along 0° (or from the north).
fn compass(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::Z.cross(d).try_normalize().unwrap_or(DVec3::Y);
    (east, d.cross(east))
}

/// `v` turned with the globe so that `now` comes to lie at `then`, the shortest way.
fn turned(v: DVec3, now: DVec3, then: DVec3) -> DVec3 {
    let (axis, c) = (now.cross(then), now.dot(then));
    v * c + axis.cross(v) + axis * (axis.dot(v) / (1.0 + c).max(1e-9))
}

/// `d` seen from `middle`, `size` times as far off (in stereographic projection).
fn scaled(d: DVec3, middle: DVec3, size: f64) -> DVec3 {
    let c = d.dot(middle);
    let side = d - middle * c;
    let long = side.length();
    if size == 1.0 || long < 1e-12 || c < -0.999_999_9 {
        return d.normalize();
    }
    let k = size * long / (1.0 + c); // tan of half the angle
    let (cos, sin) = ((1.0 - k * k) / (1.0 + k * k), 2.0 * k / (1.0 + k * k));
    (middle * cos + side * (sin / long)).normalize()
}

impl Move {
    /// Moves on so that the ground at `now` comes to lie at `then`. `keep_north`: without turning, if
    /// that can be. Near the poles north soon points elsewhere, and land that kept to it would spin
    /// under the mouse; there, and where it can't be, the globe carries it over and it turns with it.
    pub fn drag(&mut self, now: DVec3, then: DVec3, keep_north: bool) {
        let place = Way::of(self).back(now);
        if keep_north {
            let mut to = self.to;
            for _ in 0..20 {
                let there = Way::of(&Move { to, ..self.clone() }).there(place);
                if (there - then).length() < 1e-7 {
                    self.to = to;
                    return;
                }
                to = turned(to, there, then).normalize();
            }
        }
        let (east, north) = compass(self.to);
        let (s, c) = self.turn_deg.to_radians().sin_cos_det();
        let ahead = turned(north * c + east * s, now, then);
        self.to = turned(self.to, now, then).normalize();
        let (east, north) = compass(self.to);
        self.turn_deg = ahead.dot(east).atan2_det(ahead.dot(north)).to_degrees();
    }

    pub(super) fn check(&self) -> Result<(), String> {
        if !self.land.is_whole() {
            return Err("The move doesn't say which land it means.".into());
        }
        if [self.from, self.to].iter().any(|d| !d.is_finite() || (d.length() - 1.0).abs() > 1e-3) {
            return Err("The land has to move from one place on the globe to another.".into());
        }
        if !(SMALLEST..=LARGEST).contains(&self.size) || !self.turn_deg.is_finite() {
            return Err(format!("Land can be made {} to {} times as large.", SMALLEST, LARGEST));
        }
        Ok(())
    }
}

/// A landmass found by a click.
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub land: Region,
    /// Its middle.
    pub middle: DVec3,
    /// With the islands that go along.
    pub km2: f64,
    pub islands: usize,
}

/// Islands this near go along...
const NEAR_KM: f64 = 250.0;
/// ...if they are at most this large against the landmass, and no other land of that size is nearer.
const ISLAND: f64 = 0.25;
/// How far out the sea belongs to a landmass.
const SEA_KM: f64 = 400.0;

/// The landmass at `at` in a world with these heights, m. None at sea.
pub fn find(height_m: &CubeField<f32>, at: DVec3, radius_m: f64) -> Option<Found> {
    let grid = Grid::new(height_m.res.min(320));
    let land: Vec<bool> = grid.dir.iter().map(|&d| height_m.sample(d) > 0.0).collect();
    // On a small island the nearest node can be in the water.
    let click = grid.nearest_node(at);
    let near = |a: usize| (grid.dir[a] - at).length();
    let start = std::iter::once(click).chain(grid.neighbors(click).iter().map(|&b| b as usize)).filter(|&a| land[a]).min_by(|&a, &b| near(a).total_cmp(&near(b)))?;
    let (piece, km2) = pieces(&grid, &land, radius_m);
    let main = piece[start] as usize;

    let rad = |km: f64| (km * 1000.0 / radius_m) as f32;
    // Water between two nodes on land is up to a cell narrower than they are apart.
    let near_rad = rad(NEAR_KM) + grid.spacing_rad() as f32;
    let small = |p: usize| km2[p] <= ISLAND * km2[main];
    let mut ours = BTreeSet::from([main]);
    // An island of an island counts, but not a chain without end.
    for _ in 0..3 {
        let nodes = |of: &dyn Fn(usize) -> bool| -> Vec<u32> { (0..grid.n).filter(|&a| land[a] && of(piece[a] as usize)).map(|a| a as u32).collect() };
        let to_us = grid.nearest_source(&nodes(&|p| ours.contains(&p)), near_rad);
        let to_others = grid.nearest_source(&nodes(&|p| !ours.contains(&p) && !small(p)), near_rad);
        let (mut us, mut others) = (vec![f32::MAX; km2.len()], vec![f32::MAX; km2.len()]);
        for a in (0..grid.n).filter(|&a| land[a]) {
            let p = piece[a] as usize;
            if to_us.src[a] != u32::MAX {
                us[p] = us[p].min(to_us.dist_rad[a]);
            }
            if to_others.src[a] != u32::MAX {
                others[p] = others[p].min(to_others.dist_rad[a]);
            }
        }
        let more: Vec<usize> = (1..km2.len()).filter(|&p| !ours.contains(&p) && small(p) && us[p] < others[p]).collect();
        if more.is_empty() {
            break;
        }
        ours.extend(more);
    }

    let (inside, outside): (Vec<u32>, Vec<u32>) = (0..grid.n as u32).filter(|&a| land[a as usize]).partition(|&a| ours.contains(&(piece[a as usize] as usize)));
    let to_us = grid.nearest_source(&inside, rad(SEA_KM));
    let to_others = grid.nearest_source(&outside, rad(SEA_KM));
    let holds = |d: DVec3| {
        let a = grid.nearest_node(d);
        to_us.src[a] != u32::MAX && (to_others.src[a] == u32::MAX || to_us.dist_rad[a] < to_others.dist_rad[a])
    };
    let middle = inside.iter().map(|&a| grid.dir[a as usize] * grid.weight[a as usize] as f64).sum::<DVec3>();
    let whole: f64 = ours.iter().map(|&p| km2[p]).sum();
    // Land all around the globe has no middle; then it is held where it was clicked.
    let share = whole / (4.0 * std::f64::consts::PI * (radius_m / 1000.0).powi_det(2));
    let middle = if middle.length() > 0.05 * share { middle.normalize() } else { at.normalize() };
    Some(Found { land: Region::of(holds), middle, km2: whole, islands: ours.len() - 1 })
}

/// The connected pieces of `land`: the number of each node's, from 1 (0 = sea), and their areas, km².
pub fn pieces(grid: &Grid, land: &[bool], radius_m: f64) -> (Vec<u32>, Vec<f64>) {
    let globe = 4.0 * std::f64::consts::PI * (radius_m / 1000.0).powi_det(2);
    let (mut piece, mut km2) = (vec![0u32; grid.n], vec![0.0]);
    for start in 0..grid.n {
        if !land[start] || piece[start] != 0 {
            continue;
        }
        let id = km2.len() as u32;
        km2.push(0.0);
        piece[start] = id;
        let mut todo = vec![start];
        while let Some(a) = todo.pop() {
            km2[id as usize] += grid.weight[a] as f64 * globe;
            for &b in grid.neighbors(a) {
                let b = b as usize;
                if land[b] && piece[b] == 0 {
                    piece[b] = id;
                    todo.push(b);
                }
            }
        }
    }
    (piece, km2)
}

impl ByHand {
    /// The moves on this world, in the order they were made.
    pub fn moves(&self, seed: u64) -> impl Iterator<Item = (u32, &Move)> {
        self.on(seed).filter_map(|e| match &e.shape {
            Shape::Move(m) => Some((e.id, m)),
            _ => None,
        })
    }

    /// Everything but the moves, each where it lies now: what was drawn on land before that land moved
    /// went along. What is stored doesn't change, so a move can be switched off again.
    pub fn placed(&self, seed: u64) -> ByHand {
        let mut out: Vec<Edit> = Vec::new();
        for e in self.on(seed) {
            let Shape::Move(m) = &e.shape else {
                out.push(e.clone());
                continue;
            };
            let (inside, way) = (m.land.open(), Way::of(m));
            for shape in out.iter_mut().map(|e| &mut e.shape).filter(|s| inside.holds_most(s.path())) {
                carry(shape, &way);
            }
        }
        ByHand { edits: out }
    }

    /// Where the ground at `d` lay before the first move that took it. `d` itself on ground that never
    /// moved.
    pub fn origins(&self, seed: u64) -> impl Fn(DVec3) -> DVec3 + Send + Sync + use<> {
        let mut moves: Vec<(Inside, Way)> = self.moves(seed).map(|(_, m)| (m.land.open(), Way::of(m))).collect();
        moves.reverse();
        move |d| {
            moves.iter().fold(d, |d, (inside, way)| {
                let was = way.back(d);
                if inside.holds(was) { was } else { d }
            })
        }
    }

    /// A coast stroke as the planet has to know it before any land moves: what was painted on moved
    /// land is taken back to where that land came from. None: it was painted where the moved land had
    /// been, which can't be done.
    pub fn before_moves(&self, stroke: &Stroke, seed: u64) -> Option<Stroke> {
        let mut out = stroke.clone();
        let last = stroke.after.unwrap_or(0);
        let moves: Vec<&Move> = self.moves(seed).filter(|(id, _)| *id <= last).map(|(_, m)| m).collect();
        for m in moves.into_iter().rev() {
            let (inside, way) = (m.land.open(), Way::of(m));
            let was: Vec<DVec3> = out.path.iter().map(|&d| way.back(d)).collect();
            if inside.holds_most(&was) {
                let grown = out.path.iter().map(|&d| way.grown(d)).sum::<f64>() / out.path.len() as f64;
                out.radius_km /= grown;
                out.path = was;
            } else if inside.holds_most(&out.path) {
                return None;
            }
        }
        Some(out)
    }

    /// A coast stroke where it lies now: with the land that moved after it was painted.
    pub fn after_moves(&self, stroke: &Stroke, seed: u64) -> Stroke {
        let mut out = stroke.clone();
        for (_, m) in self.moves(seed).filter(|(id, _)| *id > stroke.after.unwrap_or(0)) {
            if m.land.open().holds_most(&out.path) {
                let way = Way::of(m);
                out.path.iter_mut().for_each(|d| *d = way.there(*d));
                out.radius_km *= way.grown(out.path[out.path.len() / 2]);
            }
        }
        out
    }

    /// The number of the last move on this world, for [`Stroke::after`].
    pub fn last_move(&self, seed: u64) -> Option<u32> {
        self.moves(seed).last().map(|m| m.0)
    }
}

fn carry(shape: &mut Shape, way: &Way) {
    let middle = way.there(shape.path()[shape.path().len() / 2]);
    let grown = way.grown(middle);
    let path = match shape {
        Shape::Relief(r) => {
            r.width_km = (r.width_km * grown).clamp(NARROWEST_KM, WIDEST_KM);
            &mut r.path
        }
        Shape::Lake(l) => {
            l.width_km = (l.width_km * grown).clamp(NARROWEST_LAKE_KM, WIDEST_LAKE_KM);
            &mut l.path
        }
        Shape::River(r) => &mut r.path,
        Shape::Move(_) => return,
    };
    path.iter_mut().for_each(|d| *d = way.there(*d));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::by_hand::{Age, Relief, ReliefKind};
    use crate::mask::{StrokeOp, dir_of};

    const R: f64 = 6.371e6;

    /// Round pieces of land: latitude, longitude, radius in degrees.
    fn world(lands: &[(f64, f64, f64)]) -> CubeField<f32> {
        CubeField::from_fn(160, |d| if lands.iter().any(|&(lat, lon, r)| d.dot(dir_of(lat, lon)) > r.to_radians().cos_det()) { 300.0 } else { -3000.0 })
    }

    fn at(m: DVec3, lat: f64, lon: f64) -> bool {
        m.dot(dir_of(lat, lon)) > 0.9995
    }

    #[test]
    fn finds_land_across_the_poles_and_the_date_line() {
        for (lat, lon) in [(90.0, 0.0), (-90.0, 0.0), (0.0, 180.0), (35.0, -179.0), (45.0, 45.0)] {
            let w = world(&[(lat, lon, 15.0), (-lat + 5.0, lon + 90.0, 8.0)]);
            let f = find(&w, dir_of(lat, lon + 3.0), R).unwrap();
            assert!(at(f.middle, lat, lon), "{lat} {lon}: middle {:?}", f.middle);
            // A cap of 15 degrees.
            let cap = 2.0 * std::f64::consts::PI * 6371.0f64.powi_det(2) * (1.0 - 15f64.to_radians().cos_det());
            assert!((f.km2 / cap - 1.0).abs() < 0.03, "{lat} {lon}: {:.0} km², not {cap:.0}", f.km2);
            let inside = f.land.open();
            assert!(inside.holds(dir_of(lat, lon)) && !inside.holds(dir_of(-lat + 5.0, lon + 90.0)));
        }
    }

    #[test]
    fn no_land_in_the_open_sea() {
        assert_eq!(find(&world(&[(0.0, 0.0, 10.0)]), dir_of(0.0, 60.0), R), None);
    }

    /// Islands close by go along, one that belongs to another continent doesn't.
    #[test]
    fn islands_go_with_the_land_they_are_near_to() {
        let w = world(&[(0.0, 0.0, 12.0), (0.0, 14.5, 1.0), (0.0, 26.5, 1.0), (0.0, 40.0, 12.0)]);
        let f = find(&w, dir_of(0.0, 0.0), R).unwrap();
        let inside = f.land.open();
        assert_eq!(f.islands, 1);
        assert!(inside.holds(dir_of(0.0, 14.5)) && !inside.holds(dir_of(0.0, 26.5)) && !inside.holds(dir_of(0.0, 40.0)));
        // The island alone, when it is what was clicked.
        let f = find(&w, dir_of(0.0, 14.5), R).unwrap();
        assert!(f.islands == 0 && !f.land.open().holds(dir_of(0.0, 5.0)));
    }

    #[test]
    fn one_land_can_be_most_of_the_planet() {
        // Everything but a round sea.
        let w = CubeField::from_fn(160, |d| if d.dot(dir_of(-20.0, 100.0)) < 0.5 { 300.0 } else { -3000.0 });
        let f = find(&w, dir_of(20.0, -80.0), R).unwrap();
        assert!(at(f.middle, 20.0, -80.0) && f.km2 > 3.0e8);
        let way = Way::of(&Move { land: f.land, from: f.middle, to: dir_of(60.0, 10.0), turn_deg: 40.0, size: 2.0 });
        // No two places land on each other, and the way back is the way there.
        for d in [dir_of(20.0, -80.0), dir_of(80.0, 100.0), dir_of(-70.0, 0.0), dir_of(0.0, 30.0)] {
            assert!((way.back(way.there(d)) - d).length() < 1e-9);
        }
    }

    #[test]
    fn a_way_goes_where_it_says() {
        let land = Region::of(|d| d.x > 0.9);
        let m = Move { land, from: dir_of(0.0, 0.0), to: dir_of(0.0, 90.0), turn_deg: 90.0, size: 2.0 };
        m.check().unwrap();
        let way = Way::of(&m);
        assert!((way.there(m.from) - m.to).length() < 1e-12);
        // What lay to its north now lies to its east (clockwise), and twice as far.
        let north = way.there(dir_of(2.0, 0.0));
        assert!((north - dir_of(0.0, 94.0)).length() < 1e-3, "{north:?}");
        assert!((way.grown(m.to) - 2.0).abs() < 1e-9);
        let step = (way.there(dir_of(20.0, 0.01)) - way.there(dir_of(20.0, 0.0))).length() / (dir_of(20.0, 0.01) - dir_of(20.0, 0.0)).length();
        assert!((way.grown(way.there(dir_of(20.0, 0.0))) / step - 1.0).abs() < 1e-3);
        // North stays north, unless it is turned.
        let way = Way::of(&Move { from: dir_of(50.0, 20.0), to: dir_of(-10.0, 160.0), turn_deg: 0.0, size: 1.0, ..m.clone() });
        assert!((way.there(dir_of(55.0, 20.0)) - dir_of(-5.0, 160.0)).length() < 1e-9);
        // Carried over the pole, what was north is south, and the ground stays under the mouse.
        let mut over = Move { from: dir_of(80.0, 0.0), to: dir_of(80.0, 0.0), turn_deg: 0.0, size: 1.0, ..m.clone() };
        over.drag(over.to, dir_of(80.0, 179.999), false);
        assert!((over.turn_deg.abs() - 180.0).abs() < 0.1);
        for keep in [true, false] {
            let mut on = m.clone();
            let place = dir_of(8.0, 6.0);
            on.drag(Way::of(&on).there(place), dir_of(30.0, 20.0), keep);
            assert!((Way::of(&on).there(place) - dir_of(30.0, 20.0)).length() < 1e-6);
            assert_eq!(on.turn_deg == m.turn_deg, keep);
        }
        // Around the globe and over the poles.
        for to in [dir_of(0.0, 180.0), dir_of(90.0, 0.0), dir_of(-90.0, 0.0)] {
            let way = Way::of(&Move { to, turn_deg: 0.0, ..m.clone() });
            assert!((way.there(m.from) - to).length() < 1e-9);
            assert!((way.back(way.there(dir_of(7.0, 9.0))) - dir_of(7.0, 9.0)).length() < 1e-9);
        }
    }

    #[test]
    fn strokes_go_along_and_come_back() {
        let mut all = ByHand::default();
        let range = |lat: f64, lon: f64| Shape::Relief(Relief { kind: ReliefKind::Range, path: vec![dir_of(lat, lon), dir_of(lat, lon + 3.0)], width_km: 300.0, height_m: 3000.0, age: Age::Young });
        let near = |lat: f64, lon: f64| Region::of(move |d| d.dot(dir_of(lat, lon)) > 0.95);
        all.add(range(0.0, 0.0), 1).unwrap(); // on the land
        all.add(range(0.0, 100.0), 1).unwrap(); // elsewhere
        let first = all.add(Shape::Move(Move { land: near(0.0, 0.0), from: dir_of(0.0, 0.0), to: dir_of(40.0, 60.0), turn_deg: 0.0, size: 1.5 }), 1).unwrap();
        all.add(range(0.0, 0.0), 1).unwrap(); // where it had been
        let now = all.placed(1);
        assert_eq!(now.edits.len(), 3);
        assert!((now.edits[0].shape.path()[0] - dir_of(40.0, 60.0)).length() < 1e-9);
        assert_eq!((&now.edits[1], &now.edits[2]), (&all.edits[1], &all.edits[3]));
        let Shape::Relief(r) = &now.edits[0].shape else { panic!() };
        assert!((r.width_km - 450.0).abs() < 1.0);
        // Moved on by a second move, and all the way back.
        all.add(Shape::Move(Move { land: near(40.0, 60.0), from: dir_of(40.0, 60.0), to: dir_of(-30.0, 170.0), turn_deg: 70.0, size: 1.0 }), 1).unwrap();
        assert!((all.placed(1).edits[0].shape.path()[0] - dir_of(-30.0, 170.0)).length() < 1e-9);
        let origin = all.origins(1);
        assert!((origin(dir_of(-30.0, 170.0)) - dir_of(0.0, 0.0)).length() < 1e-9);
        assert_eq!(origin(dir_of(0.0, 100.0)), dir_of(0.0, 100.0));
        // Off: as if it had never been.
        all.edits.iter_mut().filter(|e| matches!(e.shape, Shape::Move(_))).for_each(|e| e.enabled = false);
        assert_eq!(all.placed(1).edits[0], all.edits[0]);

        // Coast strokes painted after the first move.
        all.edits.iter_mut().for_each(|e| e.enabled = true);
        let paint = |lat: f64, lon: f64, after| Stroke { after, seed: Some(1), ..Stroke::new(vec![dir_of(lat, lon)], 150.0, StrokeOp::Land) };
        let back = all.before_moves(&paint(40.0, 60.0, Some(first)), 1).unwrap();
        assert!((back.path[0] - dir_of(0.0, 0.0)).length() < 1e-9 && (back.radius_km - 100.0).abs() < 0.1);
        assert!((all.after_moves(&paint(0.0, 0.0, None), 1).path[0] - dir_of(-30.0, 170.0)).length() < 1e-9);
        assert_eq!(all.before_moves(&paint(0.0, 0.0, Some(first)), 1), None);
        assert_eq!(all.before_moves(&paint(0.0, 0.0, None), 1), Some(paint(0.0, 0.0, None)));
        assert_eq!(all.before_moves(&paint(0.0, 100.0, Some(first)), 1).unwrap().path, paint(0.0, 100.0, None).path);
    }
}
