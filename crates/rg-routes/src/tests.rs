use crate::*;
use glam::DVec3;
use rg_climate::{ClimateFields, LatLonGrid};
use rg_geo::CubeField;
use rg_realms::RiverStretch;
use std::collections::BTreeSet;

const RADIUS_M: f64 = 6_371_000.0;

fn dir(lat: f64, lon: f64) -> DVec3 {
    let (lat, lon) = (lat.to_radians(), lon.to_radians());
    DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}

/// A planet made for the test: a height for every place, a steady wind, mild everywhere.
struct Made {
    height: CubeField<f32>,
    states: CubeField<u16>,
    climate: ClimateFields,
    rivers: Vec<RiverStretch>,
    towns: Vec<TownAt>,
}

impl Made {
    fn new(height: impl Fn(DVec3) -> f64 + Sync, wind: [f32; 2]) -> Self {
        let (width, high) = (72, 36);
        let n = (width * high) as usize;
        Made {
            height: CubeField::from_fn(512, |d| height(d) as f32),
            states: CubeField { res: 16, data: vec![0; 6 * 17 * 17] },
            climate: ClimateFields {
                width,
                height: high,
                temp_c: vec![[15.0; 12]; n],
                precip_mm: vec![[60.0; 12]; n],
                koppen: LatLonGrid::filled(width, high, rg_climate::Koppen::Cfb as u8),
                wind_u: vec![[wind[0]; 12]; n],
                wind_v: vec![[wind[1]; 12]; n],
            },
            rivers: Vec::new(),
            towns: Vec::new(),
        }
    }

    fn town(&mut self, lat: f64, lon: f64, population: u32, seat: bool) -> u32 {
        let id = self.towns.len() as u32 + 1;
        self.towns.push(TownAt { id, dir: dir(lat, lon), population, seat, harbour: None, only_trails: false });
        id
    }

    fn routes(&self) -> Routes {
        routes(&RoutesInput {
            radius_m: RADIUS_M,
            height_m: &self.height,
            lake_depth_m: None,
            rivers: &self.rivers,
            climate: &self.climate,
            towns: &self.towns,
            states: &self.states,
            roads: true,
        })
    }
}

/// Land between 20° south and 20° north, 0° to 60° east.
fn block(d: DVec3) -> f64 {
    let (lat, lon) = (d.z.asin().to_degrees(), d.y.atan2(d.x).to_degrees());
    if lat.abs() < 20.0 && (0.0..60.0).contains(&lon) { 200.0 } else { -3000.0 }
}

/// Towns all over the west of the block, in a fixed disorder.
fn scattered(m: &mut Made) {
    for k in 0..60 {
        let at = |step: f64| (k as f64 * step).fract();
        m.town(-12.0 + 24.0 * at(0.618_034), 2.0 + 28.0 * at(0.754_878), 2_000 + 977 * k, k % 12 == 0);
    }
}

#[test]
fn a_flat_road_of_30_km_takes_a_day() {
    let hours = land::walk_h(0.0, 30.0);
    assert!((hours - travel::WALK_H_PER_DAY).abs() < 0.12, "{hours} h");
    assert!(land::walk_h(1500.0, 30.0) > 1.15 * hours);
}

#[test]
fn all_towns_of_a_landmass_are_joined() {
    let mut m = Made::new(block, [5.0, 0.0]);
    scattered(&mut m);
    let r = m.routes();
    let networks = travel::Travel::networks(&r);
    let of_towns: BTreeSet<u32> = r.knots.iter().zip(&networks).filter(|(k, _)| k.town.is_some()).map(|(_, &n)| n).collect();
    assert_eq!(of_towns.len(), 1);
    assert_eq!(r.knots.iter().filter(|k| k.town.is_some()).count(), 60);
    for road in &r.roads {
        assert!(road.line.iter().all(|&d| block(d) > 0.0), "a road in the sea");
        let [a, b] = road.ends.map(|e| r.knots[e as usize].at);
        assert!(road.line[0] == a && road.line[road.line.len() - 1] == b);
        assert!(road.km >= a.distance(b) * 6371.0 * 0.999);
    }
    // To the nearest towns one doesn't go far out of the way.
    let travel = travel::Travel::new(&r);
    let mut detours: Vec<f64> = Vec::new();
    for t in &m.towns {
        for j in travel.from_town(t.id, travel::By::Land, |_, n| n == 4) {
            let to = m.towns.iter().find(|o| o.id == j.to).unwrap();
            detours.push(j.road_km / (t.dir.angle_between(to.dir) * 6371.0));
        }
    }
    detours.sort_by(f64::total_cmp);
    let median = detours[detours.len() / 2];
    assert!((1.0..1.4).contains(&median), "{median}");
    assert!(r.roads.iter().any(|r| r.class == RoadClass::Main));
}

#[test]
fn the_order_of_the_towns_doesnt_matter() {
    let mut m = Made::new(block, [5.0, 0.0]);
    scattered(&mut m);
    let one = m.routes();
    m.towns.reverse();
    m.towns.swap(3, 30);
    assert_eq!(one, m.routes());
}

/// Every place where a road crosses a river has a bridge or ferry, compared with trying all rivers.
#[test]
fn no_crossing_is_missed() {
    let mut m = Made::new(block, [5.0, 0.0]);
    scattered(&mut m);
    // Rivers from north to south, each with its own discharge, in stretches of about 10 km.
    for k in 0..9 {
        let lon = 4.0 + 2.8 * k as f64;
        let at = |s: f64| dir(20.0 - s, lon + 0.6 * (s * 0.9).sin());
        m.rivers.extend((0..400).map(|s| RiverStretch { from: at(s as f64 * 0.1), to: at((s + 1) as f64 * 0.1), discharge_m3s: 60.0 * 1.6f32.powi(k) }));
    }
    let r = m.routes();
    let mut odd = 0;
    for (k, road) in r.roads.iter().enumerate() {
        for q in (0..9).map(|k| 60.0 * 1.6f32.powi(k)) {
            let (mut hits, d) = (0, road.line[0]);
            let (east, north) = land::tangents(d);
            let flat = |p: DVec3| glam::DVec2::new(p.dot(east) / p.dot(d), p.dot(north) / p.dot(d)); // straight lines stay straight
            for w in road.line.windows(2) {
                hits += m.rivers.iter().filter(|r| r.discharge_m3s == q && r.from.dot(d) > 0.5 && land::crossing(flat(w[0]), flat(w[1]), flat(r.from), flat(r.to)).is_some()).count();
            }
            let found = r.crossings.iter().filter(|c| c.road == k as u32 && c.discharge_m3s == q).count();
            assert_eq!(found % 2, hits % 2, "road {k} over {q} m³/s: {found} of {hits}");
            odd += hits % 2;
        }
    }
    assert!(odd > 20, "only {odd}");
    assert!(r.crossings.iter().any(|c| c.kind == CrossingKind::Ferry) && r.crossings.iter().any(|c| c.kind == CrossingKind::Bridge));
}

/// A wall of mountains with one gap: the road takes the gap, and a road over the wall has a pass.
#[test]
fn roads_look_for_the_gap() {
    let wall = |gap: bool| {
        move |d: DVec3| {
            let (lat, lon) = (d.z.asin().to_degrees(), d.y.atan2(d.x).to_degrees());
            let ridge = 3500.0 * (1.0 - ((lon - 30.0) / 0.4).abs()).max(0.0);
            block(d) + if gap && (0.5..2.5).contains(&lat) || block(d) < 0.0 { 0.0 } else { ridge }
        }
    };
    let over = |gap: bool| {
        let mut m = Made::new(wall(gap), [5.0, 0.0]);
        m.town(0.0, 27.0, 30_000, true);
        m.town(0.0, 33.0, 30_000, true);
        m.routes()
    };
    let (through, across) = (over(true), over(false));
    assert!(through.passes.is_empty());
    assert_eq!(across.passes.len(), 1);
    assert!(across.passes[0].height_m > 2500.0, "{}", across.passes[0].height_m);
    // Where the wall stands, the road is in the gap.
    let at_wall: Vec<f64> = through.roads.iter().flat_map(|r| &r.line).filter(|d| (d.y.atan2(d.x).to_degrees() - 30.0).abs() < 0.3).map(|d| d.z.asin().to_degrees()).collect();
    assert!(at_wall.len() > 5 && at_wall.iter().all(|lat| (0.5..2.5).contains(lat)), "{at_wall:?}");
}

/// Two islands, a steady wind from the west.
#[test]
fn ships_are_faster_with_the_wind() {
    let islands = |d: DVec3| if d.dot(dir(0.0, 10.0)).max(d.dot(dir(0.0, 25.0))) > 2f64.to_radians().cos() { 200.0 } else { -3000.0 };
    let mut m = Made::new(islands, [8.0, 0.0]);
    m.town(0.0, 11.5, 60_000, true);
    m.town(0.0, 23.5, 60_000, true);
    m.towns[0].harbour = Some((dir(0.0, 12.3), 0));
    m.towns[1].harbour = Some((dir(0.0, 22.7), 0));
    let r = m.routes();
    assert_eq!((r.roads.len(), r.sea.len()), (0, 1));
    let s = &r.sea[0];
    let (east, west) = if r.knots[s.ends[0] as usize].town == Some(1) { (s.out_days, s.home_days) } else { (s.home_days, s.out_days) };
    assert!(west > 1.8 * east, "{east} days east, {west} days west");
    // From town to town, not only from harbour to harbour (1,156 km).
    assert!((1334.0..1400.0).contains(&s.km), "{} km", s.km);
    assert_eq!(s.months, 0xFFF);
    let j = &travel::Travel::new(&r).from_town(1, travel::By::Both, |_, _| false)[0];
    assert!(j.to == 2 && j.ship_days == j.walk_days && (j.walk_days - east - travel::HARBOUR_DAYS).abs() < 1e-9);
}

#[test]
fn of_three_ways_the_longest_goes() {
    let ways = [((0, 1), 5), ((1, 2), 6), ((0, 2), 9), ((2, 3), 9)].into_iter().collect();
    assert_eq!(roads::without_longest(&ways), [(5, 0, 1), (6, 1, 2), (9, 2, 3)]);
    // Equal lengths: one goes, always the same.
    let ways = [((0, 1), 5), ((1, 2), 5), ((0, 2), 5)].into_iter().collect();
    assert_eq!(roads::without_longest(&ways), [(5, 0, 1), (5, 0, 2)]);
}
