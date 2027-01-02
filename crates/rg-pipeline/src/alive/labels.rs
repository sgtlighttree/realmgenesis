//! How towns and names look on a map, and where a name finds a place. The app and the exported
//! maps both use this, so they agree. Lengths are in points: the units of the text size.

use super::{Alive, rg_names::Kind, society_grid};
use glam::{DVec2, DVec3};
use super::LandmarkKind;
use rg_realms::NOBODY;
use rg_geo::CubeField;
use rg_settle::{Settlement, SettlementClass};

/// How a town is drawn. The last two numbers are zoom levels: ground km per point at which the
/// symbol, and then its name, appears.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Look {
    pub square: bool,
    pub size: f64,
    pub font: f64,
    pub symbol_km: f64,
    pub name_km: f64,
}

const GREAT_SEAT: Look = Look { square: true, size: 6.0, font: 13.0, symbol_km: 40.0, name_km: 12.0 };
const SMALL_SEAT: Look = Look { square: true, size: 4.5, font: 12.0, symbol_km: 20.0, name_km: 6.0 };

fn look_of(class: SettlementClass) -> Look {
    let look = |size, font, symbol_km, name_km| Look { square: false, size, font, symbol_km, name_km };
    match class {
        SettlementClass::GreatCity => look(6.0, 13.0, 12.0, 8.0),
        SettlementClass::City => look(5.0, 12.0, 6.0, 4.0),
        SettlementClass::Town => look(4.0, 11.0, 3.0, 3.0),
        SettlementClass::SmallTown => look(3.0, 11.0, 1.5, 1.0),
    }
}

/// Seats of large states, seats of small ones, then the rest, largest first: the order in which
/// their names get a place.
pub fn towns(a: &Alive) -> Vec<(&Settlement, Look)> {
    let mut out: Vec<(u8, &Settlement, Look)> = Vec::new();
    for t in &a.society.settlements {
        let (order, look) = match a.realms.states.iter().find(|s| s.id.0 == t.id.0) {
            Some(s) if s.great => (0, GREAT_SEAT),
            Some(_) => (1, SMALL_SEAT),
            None => (2, look_of(t.class)),
        };
        out.push((order, t, look));
    }
    out.sort_by_key(|t| t.0); // stable: largest first within each group
    out.into_iter().map(|t| (t.1, t.2)).collect()
}

/// How a landmark is drawn: from further away when the user has put it there.
pub fn landmark(kind: LandmarkKind, by_hand: bool) -> Look {
    let look = |symbol_km, name_km| Look { square: false, size: 11.0, font: 11.0, symbol_km, name_km };
    match kind {
        _ if by_hand => look(8.0, 6.0),
        LandmarkKind::Volcano => look(6.0, 4.5),
        LandmarkKind::Waterfall | LandmarkKind::Gorge => look(4.5, 3.0),
        LandmarkKind::Pass | LandmarkKind::HotSpring | LandmarkKind::Lighthouse => look(2.5, 2.0),
        LandmarkKind::Bridge | LandmarkKind::Ferry => look(1.5, 1.0),
        _ => look(4.0, 3.0),
    }
}

/// Where the name of a state or culture goes.
pub struct Area {
    /// `StateId`, `CultureId`, `ReligionId` or `ProvinceId`.
    pub id: u32,
    /// The place on its land farthest from any border or coast. The seat, when it is too small
    /// to have an inside.
    pub at: DVec3,
    /// From there to the nearest border or coast.
    pub room_km: f64,
}

/// All states, cultures (`Kind::People`), religions or provinces (`Kind::Region`), most people first.
/// Only what is on the map counts (`shown`), so a state that reaches into it has its name there.
pub fn areas(a: &Alive, kind: Kind, radius_km: f64, shown: impl Fn(DVec3) -> bool) -> Vec<Area> {
    let (field, all) = holders(a, kind);
    let grid = society_grid();
    let owner = |n: usize| {
        let k = grid.node_sample[n] as usize;
        if a.society.land_km2.data[k] > 0.0 && shown(grid.dir[n]) { field.data[k] } else { NOBODY }
    };
    let edge = |n: &usize| owner(*n) == NOBODY || grid.neighbors(*n).iter().any(|&m| owner(m as usize) != owner(*n));
    let edges: Vec<u32> = (0..grid.n).filter(edge).map(|n| n as u32).collect();
    let far = grid.nearest_source(&edges, 1.0);
    let mut out: Vec<Area> = all.iter().map(|&(id, at, _)| Area { id, at, room_km: 0.0 }).collect();
    for n in 0..grid.n {
        let room_km = far.dist_rad[n] as f64 * radius_km;
        if let Some(best) = out.get_mut(owner(n) as usize).filter(|b| room_km > b.room_km) {
            (best.at, best.room_km) = (grid.dir[n], room_km);
        }
    }
    by_people(all, out)
}

/// [`areas`] on a map of a few hundred km, where the cells of `areas` (39 km) are too coarse: at
/// `points`, which cover it in `rows` of equal length, `step_km` apart.
pub fn areas_close(a: &Alive, kind: Kind, points: &[DVec3], rows: usize, step_km: f64) -> Vec<Area> {
    let (field, all) = holders(a, kind);
    let cols = points.len() / rows;
    let owner: Vec<u16> = points
        .iter()
        .map(|&d| {
            let k = field.nearest_index(d);
            if a.society.land_km2.data[k] > 0.0 { field.data[k] } else { NOBODY }
        })
        .collect();
    let at = |k: usize| DVec2::new((k % cols) as f64, (k / cols) as f64);
    let edge = |k: usize| {
        let (x, y) = (k % cols, k / cols);
        let inner = x > 0 && y > 0 && x + 1 < cols && y + 1 < rows;
        !inner || owner[k] == NOBODY || [k - 1, k + 1, k - cols, k + cols].iter().any(|&j| owner[j] != owner[k])
    };
    let edges: Vec<DVec2> = (0..points.len()).filter(|&k| edge(k)).map(at).collect();
    let mut out: Vec<Area> = all.iter().map(|&(id, at, _)| Area { id, at, room_km: 0.0 }).collect();
    for k in (0..points.len()).filter(|&k| owner[k] != NOBODY) {
        let room_km = edges.iter().map(|e| e.distance_squared(at(k))).fold(f64::INFINITY, f64::min).sqrt() * step_km;
        if let Some(best) = out.get_mut(owner[k] as usize).filter(|b| room_km > b.room_km) {
            (best.at, best.room_km) = (points[k], room_km);
        }
    }
    by_people(all, out)
}

/// Id, seat and people of each state, culture, religion or province, and who holds what.
fn holders(a: &Alive, kind: Kind) -> (&CubeField<u16>, Vec<(u32, DVec3, f64)>) {
    let r = &a.realms;
    match kind {
        Kind::People => (&r.culture, r.cultures.iter().map(|c| (c.id.0, c.hearth, c.people)).collect()),
        Kind::Religion => (&a.religion, a.religions.iter().map(|r| (r.id.0, r.at, r.people)).collect()),
        Kind::Region => (&r.province, r.provinces.iter().map(|p| (p.id.0, p.seat, p.people)).collect()),
        _ => (&r.state, r.states.iter().map(|s| (s.id.0, s.seat, s.people)).collect()),
    }
}

fn by_people(all: Vec<(u32, DVec3, f64)>, out: Vec<Area>) -> Vec<Area> {
    let mut order: Vec<(f64, Area)> = all.iter().map(|s| s.2).zip(out).collect();
    order.sort_by(|p, q| q.0.total_cmp(&p.0));
    order.into_iter().map(|p| p.1).collect()
}

/// The largest names of areas and of seas: on the screen, on the exported world map and on a
/// regional one, whose points are larger.
pub const ON_SCREEN: [f64; 2] = [26.0, 22.0];
pub const ON_WORLD_MAP: [f64; 2] = [72.0, 48.0];
pub const ON_REGIONAL_MAP: [f64; 2] = [34.0, 26.0];

/// Text sizes for the room there is. `None`: too small for a name.
pub fn area_size(room: f64, largest: [f64; 2]) -> Option<f64> {
    (room >= 10.0).then(|| (room * 0.3).clamp(12.0, largest[0]))
}

/// Provinces and their names appear from this many km per point.
pub const PROVINCE_KM: f64 = 6.0;

/// From how far away roads and routes are shown, km per point.
pub const MAIN_ROAD_KM: f64 = 16.0;
pub const SIDE_ROAD_KM: f64 = 6.0;
pub const TRAIL_KM: f64 = 4.0;

pub fn province_size(room: f64) -> Option<f64> {
    (room >= 10.0).then(|| (room * 0.18).clamp(10.0, 14.0))
}

pub fn sea_size(room: f64, largest: [f64; 2]) -> Option<f64> {
    (room >= 14.0).then(|| (room * 0.16).clamp(11.0, largest[1]))
}

pub fn lake_size(room: f64) -> Option<f64> {
    (room >= 7.0).then(|| (room * 0.3).clamp(11.0, 16.0))
}

/// `half`: half the length of the range.
pub fn range_size(half: f64) -> f64 {
    (half * 0.09).clamp(11.0, 17.0)
}

pub const RIVER_SIZE: f64 = 11.0;

/// Large rivers have their name from far away, small ones from close by.
pub fn river_shows(basin_km2: f64, km_per_pt: f64) -> bool {
    km_per_pt < basin_km2.sqrt() / 150.0
}

/// A fjord's name appears when the fjord is about as long as its name.
pub fn fjord_shows(half_length_km: f64, km_per_pt: f64) -> bool {
    half_length_km / km_per_pt > 35.0
}

/// How many lines a name in the middle of something may move up or down when it is in the way,
/// nearest first.
pub fn lines(room: f64, size: f64) -> impl Iterator<Item = f64> {
    [0.0, -1.0, 1.0, -2.0, 2.0, -3.0, 3.0].into_iter().filter(move |k: &f64| k.abs() < 1.5 || k.abs() * size * 1.3 < room * 0.7)
}

/// The straightest stretches of a course that are `width` long, for a name beside them: the
/// middle of the name and the direction it runs in. y points down, as on a screen.
pub fn beside(course: &[DVec2], width: f64, size: f64) -> Vec<(DVec2, DVec2)> {
    let mut found: Vec<(f64, DVec2, DVec2)> = Vec::new();
    let mut end = 0;
    for start in 0..course.len() {
        while end < course.len() && course[start].distance(course[end]) < width {
            end += 1;
        }
        let Some(&b) = course.get(end) else { break };
        let a = course[start];
        // On a flat map, a river across the edge would jump a whole world.
        if a.distance(b) > width * 2.0 {
            continue;
        }
        let along = (b - a).normalize_or(DVec2::X);
        // The side that is up.
        let up = if along.x < 0.0 { DVec2::new(-along.y, along.x) } else { DVec2::new(along.y, -along.x) };
        let off = course[start..=end].iter().map(|&p| (p - a).dot(up));
        let (low, high) = off.fold((0.0f64, 0.0f64), |(l, h), o| (l.min(o), h.max(o)));
        if high - low < size * 2.0 {
            found.push((high - low, a + (b - a) * 0.5 + up * (high + size * 0.75), along));
        }
    }
    found.sort_by(|p, q| p.0.total_cmp(&q.0));
    found.into_iter().take(6).map(|f| (f.1, f.2)).collect()
}

/// An upright box: two opposite corners, the smaller coordinates first.
pub type Box2 = [DVec2; 2];

/// Keeps names from running into each other.
pub struct Boxes {
    /// Names stay inside.
    pub frame: Box2,
    pub taken: Vec<Box2>,
}

impl Boxes {
    /// Claim the place of a text around `centre`, turned by `angle` (radians, clockwise with y
    /// down). Returns the boxes it covers, or `None` when something is there already.
    pub fn take(&mut self, centre: DVec2, size: DVec2, angle: f64) -> Option<Vec<Box2>> {
        // A turned name takes a row of small boxes, not one large one.
        let count = if angle == 0.0 { 1 } else { (size.x / size.y).ceil().max(1.0) as usize };
        let half = DVec2::new(size.x / count as f64, size.y) * 0.5;
        let along = DVec2::from_angle(angle);
        let middle = |k: usize| centre + along * ((2 * k + 1) as f64 * half.x - size.x * 0.5);
        let boxes: Vec<Box2> = (0..count).map(middle).map(|m| [m - half, m + half]).collect();
        let [lo, hi] = self.frame;
        let free = |b: &Box2| b[0].cmpge(lo).all() && b[1].cmple(hi).all() && !self.taken.iter().any(|t| t[0].cmple(b[1]).all() && b[0].cmple(t[1]).all());
        if !boxes.iter().all(free) {
            return None;
        }
        const GAP: DVec2 = DVec2::splat(3.0);
        self.taken.extend(boxes.iter().map(|b| [b[0] - GAP, b[1] + GAP]));
        Some(boxes)
    }
}

/// `to`, or the same place once more around the world, whichever is closer to `from`. `around` is
/// the width of the whole world.
pub fn short_way(from: f64, to: f64, around: f64) -> f64 {
    from + (to - from + 0.5 * around).rem_euclid(around) - 0.5 * around
}

/// The angle for a text along `d`: never upside down.
pub fn upright(d: DVec2) -> f64 {
    if d.x < 0.0 { (-d).to_angle() } else { d.to_angle() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_dont_run_into_each_other() {
        let mut b = Boxes { frame: [DVec2::ZERO, DVec2::splat(200.0)], taken: Vec::new() };
        let size = DVec2::new(60.0, 12.0);
        assert_eq!(b.take(DVec2::new(100.0, 100.0), size, 0.0).unwrap().len(), 1);
        assert!(b.take(DVec2::new(130.0, 108.0), size, 0.0).is_none());
        assert!(b.take(DVec2::new(10.0, 50.0), size, 0.0).is_none(), "outside the frame");
        // A diagonal name fits where its one large box would not.
        assert!(b.take(DVec2::new(140.0, 136.0), size, 0.7).unwrap().len() > 3);
    }

    #[test]
    fn river_names_stand_on_straight_stretches() {
        // A zigzag, then a straight run from right to left.
        let mut course: Vec<DVec2> = (0..10).map(|k| DVec2::new(k as f64 * 10.0, if k % 2 == 0 { 0.0 } else { 40.0 })).collect();
        course.extend((0..10).map(|k| DVec2::new(90.0 - 10.0 * k as f64, 60.0)));
        let (at, along) = beside(&course, 50.0, 10.0)[0];
        assert!(at.y < 60.0 && at.y > 40.0, "above the line: {at}");
        assert!(along.x < 0.0 && upright(along).abs() < 1e-9);
        assert!(beside(&course[..3], 50.0, 10.0).is_empty());
    }

    #[test]
    fn the_short_way_crosses_the_edge() {
        assert_eq!(short_way(350.0, 10.0, 360.0), 370.0);
        assert_eq!(short_way(10.0, 350.0, 360.0), -10.0);
        assert_eq!(short_way(10.0, 40.0, 360.0), 40.0);
    }
}
