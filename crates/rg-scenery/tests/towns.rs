//! What must hold for every town and every tile.
#![allow(clippy::disallowed_methods)] // Only checks; nothing here is part of a world.

use glam::{DVec2, DVec3};
use rg_scenery::land::soft;
use rg_scenery::town::{tile_at, village, VILLAGE_LEVEL};
use rg_scenery::{kit, scene, Climate, Detail, Frame, Land, Site, Style, Town, LEVEL, MOST_FAR, MOST_NEAR};

const RADIUS: f64 = 6.371e6;

/// Hills with a river through them and a sea in the east.
struct Ground(Frame);

impl Ground {
    fn dry(&self, p: DVec2) -> f64 {
        ((p.x + 90.0 + 0.3 * p.y).abs() - 20.0).min(480.0 - p.x + 80.0 * soft(p, 400.0, 3))
    }
}

impl Land for Ground {
    fn height_m(&self, d: DVec3) -> f64 {
        let p = self.0.at(d);
        if self.dry(p) < 0.0 { 0.0 } else { 3.0 + 30.0 * (1.0 + soft(p, 700.0, 1)) }
    }
    fn water(&self, d: DVec3) -> bool {
        self.dry(self.0.at(d)) < 0.0
    }
    fn woods(&self, d: DVec3) -> f32 {
        if self.0.at(d).y > 0.0 { 1.0 } else { 0.1 }
    }
    fn climate(&self, _: DVec3) -> Climate {
        Climate::Mild
    }
}

fn towns() -> Vec<(Ground, Town)> {
    let middle = DVec3::new(-0.4, 0.5, 0.3).normalize();
    [(120, Style::Huts), (900, Style::Longhouses), (4000, Style::Flat), (9000, Style::Gabled), (40_000, Style::Hipped), (30_000, Style::TreeCity), (50_000, Style::Modern), (50_001, Style::Future)]
        .into_iter()
        .map(|(people, style)| {
            let land = Ground(Frame::new(middle, RADIUS));
            let big = people > 2000;
            let site = Site { middle, radius_m: RADIUS, seed: people as u64, people, style, roads: vec![0.3, 2.0, 4.4], walls: big, capital: big, share: 0.8 };
            let town = Town::new(&site, &land);
            (land, town)
        })
        .collect()
}

fn corners(s: &rg_scenery::town::Stands, half: DVec2) -> ([DVec2; 4], DVec2) {
    let x = DVec2::new(s.turn.cos(), s.turn.sin());
    let (a, b) = (x * half.x * s.size[0] as f64, x.perp() * half.y * s.size[1] as f64);
    ([s.at - a - b, s.at + a - b, s.at + a + b, s.at - a + b], x)
}

#[test]
fn houses_stand_dry_and_apart() {
    let feet = kit::footprints();
    for (land, town) in towns() {
        let houses: Vec<_> = town.stands.iter().filter(|s| s.near && s.model <= kit::id::LONGHOUSE).map(|s| corners(s, feet[s.model as usize].as_dvec2())).collect();
        assert!(houses.len() > 10, "{} houses", houses.len());
        for (k, (c, x)) in houses.iter().enumerate() {
            assert!(c.iter().all(|p| !land.water(town.frame.dir(*p))), "a house in the water");
            for (o, y) in &houses[..k] {
                if c[0].distance(o[0]) > 60.0 {
                    continue;
                }
                // Apart along one of the four axes, give or take a hand's breadth.
                let apart = [*x, x.perp(), *y, y.perp()].into_iter().any(|axis| {
                    let span = |q: &[DVec2; 4]| q.iter().fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.dot(axis)), h.max(p.dot(axis))));
                    let (a, b) = (span(c), span(o));
                    a.1 < b.0 + 0.25 || b.1 < a.0 + 0.25
                });
                assert!(apart, "two houses in one place: {c:?} {o:?}");
            }
        }
    }
}

#[test]
fn a_town_has_enough_room_for_its_people() {
    // Trees and towers hold many more.
    for (people, (_, town)) in [120, 900, 4000, 9000, 40_000].into_iter().zip(towns()) {
        let houses = town.stands.iter().filter(|s| s.near && s.model <= kit::id::LONGHOUSE).count();
        let each = people as f64 / houses as f64;
        println!("{people} people, {houses} houses, {each:.1} in each");
        assert!((2.0..12.0).contains(&each), "{each:.1} people to a house");
    }
}

#[test]
fn every_piece_is_on_exactly_one_tile() {
    for (land, town) in towns() {
        let tiles = town.tiles(LEVEL);
        for detail in [Detail::Near, Detail::Far] {
            let (mut pieces, mut covers) = (0, 0);
            for &tile in &tiles {
                let mut part = rg_scenery::Scene::default();
                town.add_to(tile, detail, &mut part);
                let frame = Frame::of_tile(tile, RADIUS);
                for p in &part.pieces {
                    let d = frame.dir(DVec2::new(p.at[0] as f64, p.at[1] as f64));
                    // Bridges between the towers of a tree city hang high.
                    let most = if p.model == kit::id::ROPE_BRIDGE { 60.0 } else { 40.0 };
                    assert!((land.height_m(d) as f32 - p.ground_m).abs() < most, "model {}", p.model);
                }
                pieces += part.pieces.len();
                covers += part.covers.len() / 3;
            }
            let near = detail == Detail::Near;
            assert_eq!(pieces, town.stands.iter().filter(|s| if near { s.near } else { s.far }).count());
            assert_eq!(covers, town.lies.iter().filter(|l| near || l.far).count());
        }
    }
}

#[test]
fn scenes_are_the_same_every_time_and_within_limits() {
    for ((land, town), (_, again)) in towns().into_iter().zip(towns()) {
        for tile in town.tiles(LEVEL).into_iter().step_by(2) {
            for (detail, most) in [(Detail::Near, MOST_NEAR), (Detail::Far, MOST_FAR)] {
                let one = scene(tile, RADIUS, detail, &land, &[&town]);
                assert_eq!(one, scene(tile, RADIUS, detail, &land, &[&again]));
                assert!(one.pieces.len() <= most, "{} pieces", one.pieces.len());
                assert!(one.pieces.is_sorted_by_key(|p| p.model) && one.pieces.iter().all(|p| p.model < kit::id::COUNT));
                for c in one.covers.chunks(3) {
                    let p = [0, 1, 2].map(|k| glam::Vec2::from(c[k].at));
                    assert!((p[1] - p[0]).perp_dot(p[2] - p[0]) >= -0.5, "a cover that looks down");
                }
            }
        }
    }
}

#[test]
fn woods_stand_dry_and_follow_the_cover() {
    let middle = DVec3::new(0.1, -0.5, 0.8).normalize();
    let land = Ground(Frame::new(middle, RADIUS));
    let count = |p: DVec2| {
        let tile = tile_at(land.0.dir(p), LEVEL);
        let frame = Frame::of_tile(tile, RADIUS);
        let s = scene(tile, RADIUS, Detail::Near, &land, &[]);
        assert!(s.pieces.iter().all(|p| !land.water(frame.dir(DVec2::new(p.at[0] as f64, p.at[1] as f64) * 0.9999999))));
        s.pieces.len()
    };
    let (wood, open) = (count(DVec2::new(-3000.0, 4000.0)), count(DVec2::new(-3000.0, -4000.0)));
    assert!(wood > 12_000 && open < 2500, "{wood} trees in the wood, {open} in the open");
}

#[test]
fn villages_follow_the_people_and_stand_dry() {
    let land = Ground(Frame::new(DVec3::new(0.3, 0.6, -0.5).normalize(), RADIUS));
    let all = |rural: f64| -> Vec<Site> {
        (0..36)
            .map(|k| tile_at(land.0.dir(DVec2::new((k % 6) as f64 * 2500.0 - 15_000.0, (k / 6) as f64 * 2500.0)), VILLAGE_LEVEL))
            .filter_map(|t| village(t, RADIUS, 4, Style::Gabled, &|_| rural, &land, &|_| false))
            .collect()
    };
    let (none, few, many) = (all(0.0).len(), all(10.0), all(60.0));
    assert!(none == 0 && few.len() > 3 && many.len() > few.len() + 5, "{none}, {}, {}", few.len(), many.len());
    for v in &many {
        assert!(!land.water(v.middle) && (60..=450).contains(&v.people) && !v.roads.is_empty(), "{v:?}");
    }
    let town = Town::new(&many[0], &land);
    assert!(town.reach_m < 1100.0, "{}", town.reach_m);
}

/// Ground that nobody would build on: an islet, a steep mountain, only water.
struct Odd(Frame, u8);

impl Land for Odd {
    fn height_m(&self, d: DVec3) -> f64 {
        let p = self.0.at(d);
        if self.1 == 1 { 2500.0 - 0.8 * p.length() } else { (60.0 - p.length()).max(0.0) * 0.1 }
    }
    fn water(&self, d: DVec3) -> bool {
        self.1 == 2 || self.1 == 0 && self.0.at(d).length() > 60.0
    }
    fn woods(&self, _: DVec3) -> f32 {
        0.5
    }
    fn climate(&self, _: DVec3) -> Climate {
        Climate::Bare
    }
}

#[test]
fn towns_in_impossible_places_do_no_harm() {
    let middle = DVec3::new(0.0, 0.0, 1.0);
    for kind in 0..3 {
        let land = Odd(Frame::new(middle, RADIUS), kind);
        for people in [0, 50, 20_000] {
            let site = Site { middle, radius_m: RADIUS, seed: 1, people, style: Style::Gabled, roads: if people == 50 { vec![] } else { vec![0.0, 3.0] }, walls: true, capital: true, share: 0.8 };
            let town = Town::new(&site, &land);
            assert!(town.stands.iter().all(|s| s.at.is_finite() && s.turn.is_finite() && s.size.iter().all(|v| v.is_finite())));
        }
    }
}

#[test]
fn the_greatest_city_keeps_to_the_limits() {
    let middle = DVec3::new(-0.4, 0.5, 0.3).normalize();
    let land = Ground(Frame::new(middle, RADIUS));
    let site = Site { middle, radius_m: RADIUS, seed: 3, people: 900_000, style: Style::Gabled, roads: vec![0.3, 2.0, 4.4], walls: true, capital: true, share: 0.8 };
    let town = Town::new(&site, &land);
    for (detail, most) in [(Detail::Near, MOST_NEAR), (Detail::Far, MOST_FAR)] {
        let mut largest = 0;
        for tile in town.tiles(LEVEL) {
            let mut part = rg_scenery::Scene::default();
            town.add_to(tile, detail, &mut part);
            largest = largest.max(part.pieces.len());
        }
        println!("{detail:?}: {largest} pieces on the fullest tile, {} m across", town.size_m * 2.0);
        assert!(largest <= most, "{largest}");
    }
}

#[test]
fn ships_lie_in_the_water_and_apart() {
    // The port of 40,000.
    let (land, town) = towns().swap_remove(4);
    let count = |model: u32| town.stands.iter().filter(|s| s.model == model).count();
    assert!(count(kit::id::SAILING_SHIP) > 5 && count(kit::id::GREAT_SHIP) > 0 && count(kit::id::CRANE) > 0);
    // Hulls and piers as boxes: half their length and width, and how far the middle is before the origin.
    let boxes: Vec<_> = town
        .stands
        .iter()
        .filter_map(|s| {
            let (half, ahead) = match s.model {
                kit::id::FISHING_BOAT => (DVec2::new(3.7, 1.2), 0.2),
                kit::id::SAILING_SHIP => (DVec2::new(11.0, 2.8), 0.5),
                kit::id::GREAT_SHIP => (DVec2::new(17.0, 4.4), 0.2),
                kit::id::SEA_WALL => (DVec2::new(0.5 * s.size[0] as f64, 3.5), 0.0),
                _ => return None,
            };
            let x = DVec2::new(s.turn.cos(), s.turn.sin());
            Some((s.model, s.at + x * ahead, x, half))
        })
        .collect();
    let inside = |p: DVec2, b: &(u32, DVec2, DVec2, DVec2)| (p - b.1).dot(b.2).abs() < b.3.x && (p - b.1).dot(b.2.perp()).abs() < b.3.y;
    for (k, b) in boxes.iter().enumerate().filter(|(_, b)| b.0 != kit::id::SEA_WALL) {
        for (x, y) in (-4..=4).flat_map(|x| [(x, -1.0), (x, 0.0), (x, 1.0)]) {
            let p = b.1 + b.2 * b.3.x * x as f64 / 4.0 + b.2.perp() * b.3.y * y;
            assert!(land.water(town.frame.dir(p)), "a ship on land");
            assert!(boxes.iter().enumerate().all(|(i, o)| i == k || !inside(p, o)), "two ships in one place");
        }
    }
}
