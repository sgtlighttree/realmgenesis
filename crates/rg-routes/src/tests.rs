use rg_geo::DetMath;
use crate::*;
use glam::DVec3;
use rg_climate::{ClimateFields, LatLonGrid};
use rg_geo::CubeField;
use rg_realms::RiverStretch;
use std::collections::BTreeSet;

const RADIUS_M: f64 = 6_371_000.0;

fn dir(lat: f64, lon: f64) -> DVec3 {
    let (lat, lon) = (lat.to_radians(), lon.to_radians());
    DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det())
}

/// A planet made for the test: a height for every place, a steady wind, mild everywhere.
struct Made {
    height: CubeField<f32>,
    states: CubeField<u16>,
    climate: ClimateFields,
    rivers: Vec<RiverStretch>,
    towns: Vec<TownAt>,
    edits: Vec<RoadEdit>,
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
                current_u: Vec::new(),
                current_v: Vec::new(),
                before_paint: None,
            },
            rivers: Vec::new(),
            towns: Vec::new(),
            edits: Vec::new(),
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
            edits: &self.edits,
        })
    }
}

/// Land between 20° south and 20° north, 0° to 60° east.
fn block(d: DVec3) -> f64 {
    let (lat, lon) = (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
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

/// The roads between two towns, without others on the way.
fn between(r: &Routes, a: u32, b: u32) -> Vec<&Road> {
    let ends = |r: &Routes, road: &Road| road.ends.map(|e| r.knots[e as usize].town);
    r.roads.iter().filter(|road| ends(r, road) == [Some(a), Some(b)] || ends(r, road) == [Some(b), Some(a)]).collect()
}

/// How many roads of `before` aren't in `after`, and how far the furthest of them is from `at`, km.
fn lost(before: &Routes, after: &Routes, at: DVec3) -> (usize, f64) {
    let lines: Vec<&Vec<DVec3>> = after.roads.iter().map(|r| &r.line).collect();
    let gone: Vec<&Road> = before.roads.iter().filter(|r| !lines.contains(&&r.line)).collect();
    let far = |r: &&Road| r.line.iter().map(|d| d.angle_between(at) * 6371.0).fold(f64::INFINITY, f64::min);
    (gone.len(), gone.iter().map(far).fold(0.0, f64::max))
}

#[test]
fn roads_by_hand() {
    let mut m = Made::new(block, [5.0, 0.0]);
    scattered(&mut m);
    let island = m.town(0.0, 100.0, 5_000, false); // in the sea: nothing leads there
    let before = m.routes();

    // Take one away: that one goes, all others stay as they are.
    let road = before.roads.iter().find(|r| r.ends.iter().all(|&e| before.knots[e as usize].town.is_some()) && r.class == RoadClass::Side).unwrap();
    let [a, b] = road.ends.map(|e| before.knots[e as usize].town.unwrap());
    let middle = road.line[road.line.len() / 2];
    m.edits = vec![RoadEdit::Remove { at: middle, ends: [RoadEnd::Town(b), RoadEnd::Town(a)] }];
    let without = m.routes();
    assert!(!between(&before, a, b).is_empty() && between(&without, a, b).is_empty());
    assert_eq!(lost(&before, &without, middle), (1, 0.0));

    // It is still gone when one of its towns has moved by 80 km.
    let i = m.towns.iter().position(|t| t.id == a).unwrap();
    let home = m.towns[i].dir;
    m.towns[i].dir = (home + (home - middle).normalize() * 80.0 / 6371.0).normalize();
    assert!(between(&m.routes(), a, b).is_empty());
    m.towns[i].dir = home;

    // Built again after that, it is there again.
    m.edits.push(RoadEdit::Build { from: a, to: b, class: RoadClass::Main });
    assert_eq!(between(&m.routes(), a, b)[0].class, RoadClass::Main);

    // A stretch from a town to a fork, or between forks.
    let fork = before.roads.iter().find(|r| r.ends.iter().any(|&e| before.knots[e as usize].town.is_none())).unwrap();
    let middle = fork.line[fork.line.len() / 2];
    let gone = |r: &Road| {
        let end = |e: u32| before.knots[e as usize].town.map_or(RoadEnd::Fork(before.knots[e as usize].at), RoadEnd::Town);
        RoadEdit::Remove { at: r.line[r.line.len() / 2], ends: r.ends.map(end) }
    };
    m.edits = vec![gone(fork)];
    let (_, far) = lost(&before, &m.routes(), middle);
    assert!(m.routes().roads.iter().all(|r| r.line != fork.line) && far < 300.0, "{far}");

    // Two of the three at one fork: the third stays, though it has become one with them in between.
    let at_fork = |e: u32| before.roads.iter().filter(move |r| r.ends.contains(&e)).collect::<Vec<_>>();
    let mut three = (0..before.knots.len() as u32).filter(|&e| before.knots[e as usize].town.is_none()).map(at_fork).find(|r| r.len() == 3 && r.iter().all(|o| o.class == r[0].class && o.km > 10.0)).unwrap();
    three.sort_by(|p, q| q.km.total_cmp(&p.km));
    m.edits = vec![gone(three[0]), gone(three[1])];
    let after = m.routes();
    let nearest = |r: &Road| after.roads.iter().flat_map(|o| &o.line).map(|p| p.distance(r.line[r.line.len() / 2]) * 6371.0).fold(f64::INFINITY, f64::min);
    let km = [0, 1, 2].map(|k| nearest(three[k]));
    assert!(km[0] > 20.0 && km[1] > 20.0 && km[2] < 10.0, "{km:?}");

    // A town that is founded on the way later: its own roads were never pointed at.
    m.edits = Vec::new();
    let middle = road.line[road.line.len() / 2];
    let new = m.town(middle.z.asin_det().to_degrees(), middle.y.atan2_det(middle.x).to_degrees(), 9_000, false);
    let with_town = m.routes();
    m.edits = vec![gone(road)];
    assert!(between(&with_town, a, b).is_empty());
    assert_eq!(with_town, m.routes());
    m.towns.retain(|t| t.id != new);

    // A new one between two towns far apart is about straight, though roads lead round about.
    let (p, q) = (m.towns[3], *m.towns.iter().find(|t| (600.0..900.0).contains(&(t.dir.angle_between(m.towns[3].dir) * 6371.0))).unwrap());
    m.edits = vec![RoadEdit::Build { from: p.id, to: q.id, class: RoadClass::Main }];
    let with = m.routes();
    let km = |r: &Routes| travel::Travel::new(r).from_town(p.id, travel::By::Land, |t, _| t == q.id).pop().unwrap().road_km;
    let straight = p.dir.angle_between(q.dir) * 6371.0;
    println!("straight {straight:.0} km, before {:.0}, with the new road {:.0}", km(&before), km(&with));
    assert!(km(&with) < 1.15 * straight);

    // No way over the sea, and a town that is no more: nothing happens.
    m.edits = vec![RoadEdit::Build { from: 1, to: island, class: RoadClass::Side }, RoadEdit::Build { from: 1, to: 999, class: RoadClass::Side }, RoadEdit::Remove { at: dir(0.0, -90.0), ends: [RoadEnd::Town(999), RoadEnd::Fork(dir(1.0, -90.0))] }];
    assert_eq!(before, m.routes());
}

/// A road that ends on the other bank has crossed the river an odd number of times. Checked by
/// which side of the river its ends are on, so without the code under test. Half of the rivers
/// run exactly through the points where roads turn.
#[test]
fn no_crossing_is_missed() {
    let mut m = Made::new(block, [5.0, 0.0]);
    scattered(&mut m);
    let (grid, count) = (rg_tectonics::grid::Grid::new(512), 10);
    // From north to south, each with its own discharge.
    let courses: Vec<Vec<DVec3>> = (0..count)
        .map(|k| {
            let lon = 4.0 + 2.4 * k as f64;
            let wavy = |s: usize| dir(20.0 - 0.1 * s as f64, lon + 0.6 * (0.09 * s as f64).sin_det());
            let mut line: Vec<DVec3> = (0..=400).map(wavy).collect();
            if k % 2 == 0 {
                // A column of the grid here is a meridian.
                line = (0..=400).map(|s| grid.dir[grid.nearest_node(dir(20.0 - 0.1 * s as f64, lon))]).collect();
                line.dedup();
            }
            line
        })
        .collect();
    let flow = |k: usize| 60.0 * 1.6f32.powi_det(k as i32);
    for (k, line) in courses.iter().enumerate() {
        m.rivers.extend(line.windows(2).map(|w| RiverStretch { from: w[0], to: w[1], discharge_m3s: flow(k) }));
    }
    let r = m.routes();
    let place = |d: DVec3| (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
    // Degrees east of the river, at the same latitude.
    let east_of = |line: &[DVec3], d: DVec3| {
        let (lat, lon) = place(d);
        let k = line.partition_point(|p| place(*p).0 > lat).clamp(1, line.len() - 1);
        let (p, q) = (place(line[k - 1]), place(line[k]));
        lon - (p.1 + (q.1 - p.1) * (p.0 - lat) / (p.0 - q.0))
    };
    let mut odd = [0; 2];
    for (k, line) in courses.iter().enumerate() {
        for (n, road) in r.roads.iter().enumerate() {
            let ends = [road.line[0], road.line[road.line.len() - 1]].map(|d| east_of(line, d));
            if ends.iter().any(|e| e.abs() < 0.02) {
                continue; // it ends on the river
            }
            let found = r.crossings.iter().filter(|c| c.road == n as u32 && c.discharge_m3s == flow(k)).count();
            let other_side = (ends[0] > 0.0) != (ends[1] > 0.0);
            assert_eq!(found % 2 == 1, other_side, "road {n} over river {k}: {found}, ends {ends:?} degrees east");
            odd[k % 2] += other_side as i32;
        }
    }
    assert!(odd[0] > 20 && odd[1] > 20, "only {odd:?}");
    assert!(r.crossings.iter().any(|c| c.kind == CrossingKind::Ferry) && r.crossings.iter().any(|c| c.kind == CrossingKind::Bridge));
}

/// Over a river and back is no crossing; over two like rivers side by side is two.
#[test]
fn only_real_returns_cancel() {
    let river = |lon: f64| RiverStretch { from: dir(1.0, lon), to: dir(-1.0, lon), discharge_m3s: 500.0 };
    let [a, b, c] = [9.9, 10.1, 10.3].map(|lon| dir(0.0, lon));
    let (first, second) = (river(10.0), river(10.2));
    let over = |p, q, r| land::crossing(p, q, r).unwrap();
    let later = |m: land::Met| land::Met { t: m.t + 1.0, ..m };
    assert!(land::without_returns(vec![over(a, b, &first), later(over(b, a, &first))], 2.0).is_empty());
    assert_eq!(land::without_returns(vec![over(a, b, &first), later(over(b, c, &second))], 2.0).len(), 2);
    assert!(land::crossing(a, b, &second).is_none());
}

/// The same land across the 180° meridian and over a pole.
#[test]
fn seam_and_pole_are_like_everywhere() {
    for middle in [dir(0.0, 180.0), DVec3::Z] {
        let (x, y) = middle.any_orthonormal_pair();
        let mut m = Made::new(move |d| if d.dot(middle) > 16f64.to_radians().cos_det() { 200.0 } else { -3000.0 }, [5.0, 0.0]);
        for k in 0..24 {
            let ((s, c), far) = ((k as f64 * 2.399).sin_cos_det(), (k as f64 / 24.0).sqrt() * 0.24);
            let at = (middle + (x * c + y * s) * far).normalize();
            m.towns.push(TownAt { id: k + 1, dir: at, population: 5000 + k, seat: k % 8 == 0, harbour: None, only_trails: false });
        }
        let r = m.routes();
        let travel = travel::Travel::new(&r);
        for t in &m.towns {
            let near = travel.from_town(t.id, travel::By::Land, |_, _| false);
            assert_eq!(near.len(), 23);
            let to = m.towns.iter().find(|o| o.id == near[0].to).unwrap();
            assert!(near[0].road_km < 1.6 * 6371.0 * t.dir.angle_between(to.dir), "{} to {}: {} km", t.id, to.id, near[0].road_km);
        }
        for road in &r.roads {
            assert!(road.line.windows(2).all(|w| w[0].distance(w[1]) * 6371.0 < 60.0), "a jump");
        }
    }
}

/// Towns that move take their roads, bridges and ships along.
#[test]
fn routes_follow_their_towns() {
    let island = |d: DVec3| if d.dot(dir(0.0, 10.0)).max(d.dot(dir(0.0, 25.0))) > 4f64.to_radians().cos_det() { 200.0 } else { -3000.0 };
    let mut m = Made::new(island, [8.0, 0.0]);
    m.town(0.0, 8.0, 60_000, true);
    m.town(0.5, 13.5, 60_000, true);
    m.town(0.0, 22.0, 60_000, true);
    m.towns[1].harbour = Some((dir(0.5, 14.2), 0));
    m.towns[2].harbour = Some((dir(0.0, 20.8), 0));
    m.rivers = (0..40).map(|s| RiverStretch { from: dir(2.0 - 0.1 * s as f64, 13.2), to: dir(1.9 - 0.1 * s as f64, 13.2), discharge_m3s: 500.0 }).collect();
    let old = m.routes();
    assert!(old.roads.len() == 1 && old.sea.len() == 1 && old.crossings.len() == 1, "{old:?}");
    let mut new = old.clone();
    let to = |id: u32| Some(if id == 2 { dir(0.2, 13.3) } else { m.towns[id as usize - 1].dir });
    new.follow(6371.0, to);
    for r in [&old, &new] {
        let lines = r.roads.iter().map(|x| (x.ends, &x.line, x.km)).chain(r.sea.iter().map(|x| (x.ends, &x.line, x.km)));
        for (ends, line, km) in lines {
            assert_eq!([line[0], line[line.len() - 1]], ends.map(|e| r.knots[e as usize].at));
            assert!((lines::length_km(line, 6371.0) - km).abs() < 0.1);
        }
        let near = r.roads[0].line.windows(2).map(|w| w[0].distance(r.crossings[0].at) + w[1].distance(r.crossings[0].at) - w[0].distance(w[1])).fold(f64::INFINITY, f64::min);
        assert!(near * 6371.0 < 1.0, "the bridge is {} km off its road", near * 6371.0);
    }
    let pace = |r: &Road| r.walk_h / r.km;
    assert!((pace(&old.roads[0]) / pace(&new.roads[0]) - 1.0).abs() < 1e-3 && old.roads[0].km != new.roads[0].km);
    let mut same = old.clone();
    same.follow(6371.0, |_| None);
    assert!(same == old);
}

/// A wall of mountains with one gap: the road takes the gap, and a road over the wall has a pass.
#[test]
fn roads_look_for_the_gap() {
    let wall = |gap: bool| {
        move |d: DVec3| {
            let (lat, lon) = (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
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
    let at_wall: Vec<f64> = through.roads.iter().flat_map(|r| &r.line).filter(|d| (d.y.atan2_det(d.x).to_degrees() - 30.0).abs() < 0.3).map(|d| d.z.asin_det().to_degrees()).collect();
    assert!(at_wall.len() > 5 && at_wall.iter().all(|lat| (0.5..2.5).contains(lat)), "{at_wall:?}");
}

/// Two islands, a steady wind from the west.
#[test]
fn ships_are_faster_with_the_wind() {
    let islands = |d: DVec3| if d.dot(dir(0.0, 10.0)).max(d.dot(dir(0.0, 25.0))) > 2f64.to_radians().cos_det() { 200.0 } else { -3000.0 };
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

/// Four towns on a river that runs west along the equator; the lowest step is a rapid.
#[test]
fn boats_go_from_town_to_town_but_not_over_rapids() {
    let height = |d: DVec3| if block(d) > 0.0 { let lon = d.y.atan2_det(d.x).to_degrees(); 100.0 + 2.0 * lon + if lon > 10.0 { 500.0 } else { 0.0 } } else { -3000.0 };
    let mut m = Made::new(height, [0.0, 0.0]);
    let at = |lon: f64| dir(0.0, lon).as_vec3().as_dvec3();
    m.rivers = (0..160).map(|k| RiverStretch { from: at(42.0 - k as f64 * 0.25), to: at(41.75 - k as f64 * 0.25), discharge_m3s: 400.0 }).collect();
    // The third stands 100 km off the river.
    let towns = [(0.05, 40.0), (0.05, 30.0), (0.9, 25.0), (0.05, 20.0), (0.05, 5.0)].map(|(lat, lon)| m.town(lat, lon, 9_000, false));
    let r = m.routes();
    let ends: Vec<_> = r.sea.iter().map(|s| s.ends.map(|e| r.knots[e as usize].town.unwrap())).collect();
    assert_eq!(BTreeSet::from_iter(ends), BTreeSet::from([[towns[0], towns[1]], [towns[1], towns[3]]]));
    let s = &r.sea[0];
    assert!(s.river && (1112.0..1125.0).contains(&s.km) && s.home_days > 2.0 * s.out_days, "{s:?}");
    // A winter with ice.
    let cold = |m: usize| if m < 3 { -8.0 } else { 9.0 };
    m.climate.temp_c.fill(std::array::from_fn(cold));
    assert!(m.routes().sea.iter().all(|s| s.months == 0xFF8));
}

#[test]
fn of_three_ways_the_longest_goes() {
    let ways = [((0, 1), 5), ((1, 2), 6), ((0, 2), 9), ((2, 3), 9)].into_iter().collect();
    assert_eq!(roads::without_longest(&ways), [(5, 0, 1), (6, 1, 2), (9, 2, 3)]);
    // Equal lengths: one goes, always the same.
    let ways = [((0, 1), 5), ((1, 2), 5), ((0, 2), 5)].into_iter().collect();
    assert_eq!(roads::without_longest(&ways), [(5, 0, 1), (5, 0, 2)]);
}
