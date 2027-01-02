//! Draws the models, and invented places made of them, into PNGs, without a GPU:
//! `cargo run --release -p rg-scenery --example tabletop -- <folder> [kit|ships|town|close|far|village|desert|city|woods]`
#![allow(clippy::disallowed_methods)] // Pictures to look at; nothing here has to be the same everywhere.

mod draw;

use draw::{add_scenes, draw, stand, tinted, Tri};
use glam::{DVec2, DVec3, Vec3};
use rg_scenery::land::soft;
use rg_scenery::town::{self, tile_at, VILLAGE_LEVEL};
use rg_scenery::{kit, Climate, Detail, Frame, Land, Piece, Site, Style, Town};

/// Flat ground in squares of 20 m (the renderer drops triangles that reach behind the camera).
fn flat(tris: &mut Vec<Tri>, middle: Vec3, half: i32, color: Vec3) {
    for k in 0..4 * half * half {
        let p = |x: i32, y: i32| middle + Vec3::new((k % (2 * half) - half + x) as f32 * 20.0, (k / (2 * half) - half + y) as f32 * 20.0, 0.0);
        for at in [[p(0, 0), p(1, 0), p(1, 1)], [p(0, 0), p(1, 1), p(0, 1)]] {
            tris.push(Tri { at, normal: Vec3::Z, color, alpha: 1.0, lift: 0.0 });
        }
    }
}

fn sheet(folder: &str) {
    let models = kit::models();
    let mut tris = Vec::new();
    let (mut x, mut y, mut row) = (0.0f32, 0.0f32, 0.0f32);
    for (k, (m, half)) in models.iter().zip(kit::footprints()).enumerate() {
        let stretch = if ["Wall", "Fence", "Hedge", "Sea wall"].contains(&m.name) { 8.0 } else { 1.0 };
        let wide = half.x * stretch * 2.0 + 5.0;
        if x + wide > 190.0 {
            (x, y, row) = (0.0, y - row - 5.0, 0.0);
        }
        row = row.max(half.y * 2.0 + 5.0);
        let tint = if (kit::id::FIR..=kit::id::REEDS).contains(&(k as u32)) || k as u32 >= kit::id::FAR_TREES { [96, 128, 60, 0] } else { [176, 90, 58, 0] };
        stand(&mut tris, m, &Piece { at: [x + wide * 0.5 - 92.0, y - half.y], ground_m: 0.0, turn: 0.35, size: [stretch, 1.0, 1.0], model: k as u32, tint });
        println!("{k:2} {:16} {:3} triangles, {:.1} × {:.1} m", m.name, m.indices.len() / 3, half.x * 2.0, half.y * 2.0);
        x += wide;
    }
    let middle = Vec3::new(0.0, 0.5 * y - 8.0, 0.0);
    flat(&mut tris, middle, 8, Vec3::new(0.34, 0.42, 0.22));
    draw(&tris, 1700, 1000, middle, 400.0, 42.0, 0.0).save(&format!("{folder}/kit.png"));
}

/// Only the harbor's models, large, on water; each color of sail once.
fn ships(folder: &str) {
    let models = kit::models();
    let (mut tris, mut x) = (Vec::new(), -62.0f32);
    for (k, tint) in (kit::id::FISHING_BOAT..=kit::id::CRANE).zip([[196, 90, 50, 0], [52, 128, 118, 0], [190, 60, 52, 0], [88, 120, 124, 0], [0; 4], [176, 90, 58, 0]]) {
        let m = &models[k as usize];
        let wide = [9.0, 30.0, 46.0, 17.0, 14.0, 12.0][(k - kit::id::FISHING_BOAT) as usize];
        let (long, turn) = if m.name == "Sea wall" { (12.0, 0.4) } else { (1.0, if m.name == "Crane" { 0.9 } else { 0.35 }) };
        stand(&mut tris, m, &Piece { at: [x + wide * 0.5, 0.0], ground_m: 0.0, turn, size: [long, 1.0, 1.0], model: k, tint });
        println!("{}: {} triangles", m.name, m.indices.len() / 3);
        x += wide;
    }
    flat(&mut tris, Vec3::ZERO, 8, Vec3::new(0.09, 0.23, 0.32));
    draw(&tris, 1700, 800, Vec3::new(0.0, 0.0, 8.0), 190.0, 16.0, 0.0).save(&format!("{folder}/ships.png"));
}

const RADIUS: f64 = 6.371e6;

/// Invented ground around a place: hills, a river from the north, a coast in the south-east.
struct Ground {
    frame: Frame,
    climate: Climate,
    hills: f64,
    river: bool,
    coast: bool,
    woods: f64,
}

impl Ground {
    /// Metres to the water's edge, below 0 in the water.
    fn dry(&self, p: DVec2) -> f64 {
        let bend = |y: f64| 130.0 + 110.0 * (y / 420.0).sin() + 50.0 * (y / 170.0).sin();
        let river = if self.river { (p.x + bend(p.y)).abs() - 21.0 } else { f64::MAX };
        let coast = if self.coast { 560.0 - (p.x * 0.55 - p.y * 0.84) + 90.0 * soft(p, 500.0, 3) + 25.0 * soft(p, 130.0, 4) } else { f64::MAX };
        river.min(coast)
    }
}

impl Land for Ground {
    fn height_m(&self, d: DVec3) -> f64 {
        let p = self.frame.at(d);
        let dry = self.dry(p).min(900.0);
        let hill = 1.0 + soft(p, 900.0, 1) + 0.35 * soft(p, 330.0, 2);
        if dry < 0.0 { 0.0 } else { 0.6 + 2.0 * (dry / 12.0).min(1.0) + self.hills * hill.max(0.0) * (dry / 500.0).min(1.0) }
    }
    fn water(&self, d: DVec3) -> bool {
        self.dry(self.frame.at(d)) < 0.0
    }
    fn woods(&self, d: DVec3) -> f32 {
        (self.woods + 0.5 * soft(self.frame.at(d), 1100.0, 8)).clamp(0.0, 1.0) as f32
    }
    fn climate(&self, _: DVec3) -> Climate {
        self.climate
    }
}

/// The ground and the scenes of all tiles around, in the metres of the land's own frame.
fn world(land: &Ground, towns: &[&Town], detail: Detail, reach: f64) -> Vec<Tri> {
    let mut tris = Vec::new();
    let (grass, sand) = match land.climate {
        Climate::Desert => ([206, 184, 140], [214, 196, 154]),
        Climate::Savanna => ([184, 172, 108], [212, 196, 150]),
        Climate::DrySummer => ([166, 164, 102], [216, 200, 156]),
        _ => ([134, 156, 88], [206, 194, 152]),
    };
    // Cells of 14 m, much finer ones along the shore.
    const STEP: f64 = 14.0;
    let mut cell = |low: DVec2, step: f64| {
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(a, b)| {
            let q = low + DVec2::new(a, b) * step;
            (q, land.dry(q))
        });
        // Cut along the shore into what is dry and what is wet.
        for sign in [1.0, -1.0] {
            let mut part = Vec::with_capacity(6);
            for k in 0..4 {
                let ((p, a), (q, b)) = (corners[k], corners[(k + 1) % 4]);
                if a * sign >= 0.0 {
                    part.push(p);
                }
                if (a < 0.0) != (b < 0.0) {
                    part.push(p.lerp(q, a / (a - b)));
                }
            }
            if part.len() < 3 {
                continue;
            }
            let q = low + 0.5 * step;
            let dry = land.dry(q);
            let c = if sign < 0.0 { [78, 124, 146] } else if dry < 14.0 { sand } else { grass };
            let shade = if sign < 0.0 { 1.0 + (-dry / 900.0).clamp(0.0, 0.4) as f32 * -0.6 } else { 1.0 + 0.07 * soft(q, 90.0, 6) as f32 };
            let color = tinted([c[0], c[1], c[2], 0], [0; 4]) * shade;
            let p: Vec<Vec3> = part.iter().map(|q| q.extend(land.height_m(land.frame.dir(*q))).as_vec3()).collect();
            for k in 2..p.len() {
                let at = [p[0], p[k - 1], p[k]];
                let normal = (at[1] - at[0]).cross(at[2] - at[0]).normalize_or(Vec3::Z);
                tris.push(Tri { at, normal, color, alpha: 1.0, lift: 0.0 });
            }
        }
    };
    let n = (reach / STEP) as i32;
    for (x, y) in (-n..n).flat_map(|y| (-n..n).map(move |x| (x, y))) {
        let low = DVec2::new(x as f64, y as f64) * STEP;
        let dry = land.dry(low + 0.5 * STEP);
        let parts = if dry > -1.5 * STEP && dry < 14.0 + 1.5 * STEP { 8 } else { 1 };
        let step = STEP / parts as f64;
        for (a, b) in (0..parts).flat_map(|b| (0..parts).map(move |a| (a, b))) {
            cell(low + DVec2::new(a as f64, b as f64) * step, step);
        }
    }
    add_scenes(&mut tris, land.frame, detail, land, towns, reach);
    tris
}

fn main() {
    let mut args = std::env::args().skip(1);
    let folder = args.next().expect("a folder for the pictures");
    let what = args.next().unwrap_or("all".into());
    if ["all", "kit"].contains(&what.as_str()) {
        sheet(&folder);
    }
    if ["all", "ships"].contains(&what.as_str()) {
        ships(&folder);
    }
    let at = |x: f32, y: f32| Vec3::new(x, y, 12.0);
    let middle = DVec3::new(0.62, 0.21, 0.71).normalize();
    let frame = Frame::new(middle, RADIUS);
    let land = Ground { frame, climate: Climate::Mild, hills: 34.0, river: true, coast: true, woods: 0.45 };
    let site = Site { middle, radius_m: RADIUS, seed: 7, people: 9000, style: Style::Gabled, roads: vec![0.5, 1.7, 3.6, 4.9, 5.7], walls: true, capital: true, share: 0.8 };
    let picture = |name: &str, land: &Ground, site: &Site, detail: Detail, reach: f64, view: (Vec3, f32, f32, f32)| {
        if what != "all" && what != name {
            return;
        }
        let start = std::time::Instant::now();
        let town = (site.people > 0).then(|| Town::new(site, land));
        let time = start.elapsed();
        let towns: Vec<&Town> = town.iter().collect();
        let tris = world(land, &towns, detail, reach);
        if let Some(t) = &town {
            let houses = t.stands.iter().filter(|s| s.near && s.model <= kit::id::LONGHOUSE).count();
            println!("{name}: {} people, {houses} houses, {} things, {} on the ground, {time:?}", site.people, t.stands.len(), t.lies.len());
        }
        if name.contains("harbor") {
            let count = |m: u32| town.iter().flat_map(|t| &t.stands).filter(|s| s.model == m).count();
            println!("{} piers, {} cranes, {} lighthouses, {} pieces of sea wall; ships, small to large: {} {} {}", count(kit::id::PIER), count(kit::id::CRANE), count(kit::id::LIGHTHOUSE), count(kit::id::SEA_WALL), count(kit::id::FISHING_BOAT), count(kit::id::SAILING_SHIP), count(kit::id::GREAT_SHIP));
        }
        // Some look at the castle, a pier or a mill, wherever the town put it.
        let keep = town.iter().flat_map(|t| t.stands.iter().map(move |s| (t, s))).find(|(_, s)| s.model == kit::id::KEEP && ["castle", "keep"].contains(&name) || s.model == kit::id::PIER && name.contains("harbor") || s.model == kit::id::WATERMILL && name == "mill");
        let middle = keep.map_or(view.0, |(t, k)| land.frame.at(t.frame.dir(k.at)).extend(k.ground).as_vec3());
        draw(&tris, 1600, 1000, middle, view.1, view.2, view.3).save(&format!("{folder}/{name}.png"));
    };
    picture("town", &land, &site, Detail::Near, 1900.0, (at(0.0, 0.0), 2300.0, 48.0, -20.0));
    picture("close", &land, &site, Detail::Near, 1300.0, (at(60.0, -130.0), 800.0, 32.0, -35.0));
    picture("far", &land, &site, Detail::Far, 1900.0, (at(0.0, 0.0), 2300.0, 48.0, -20.0));
    picture("keep", &land, &site, Detail::Near, 1100.0, (at(430.0, 230.0), 420.0, 27.0, 25.0));
    let village = Site { people: 380, walls: false, capital: false, seed: 3, roads: vec![1.1, 4.0], ..site.clone() };
    let inland = Ground { frame, climate: Climate::Cold, coast: false, woods: 0.6, hills: 50.0, ..land };
    picture("village", &inland, &village, Detail::Near, 1000.0, (at(0.0, 0.0), 850.0, 38.0, 20.0));
    let desert = Ground { frame, climate: Climate::Desert, coast: false, woods: 0.05, hills: 20.0, ..land };
    let oasis = Site { people: 4000, style: Style::Flat, seed: 11, capital: false, roads: vec![0.9, 2.9, 4.6], ..site.clone() };
    picture("desert", &desert, &oasis, Detail::Near, 1300.0, (at(0.0, 0.0), 1250.0, 42.0, 15.0));
    let south = Ground { frame, climate: Climate::DrySummer, woods: 0.25, hills: 45.0, ..land };
    let port = Site { people: 30_000, style: Style::Hipped, seed: 5, ..site.clone() };
    picture("city", &south, &port, Detail::Near, 2600.0, (at(0.0, 60.0), 3300.0, 50.0, -30.0));
    let great = Site { people: 400_000, seed: 21, ..port.clone() };
    picture("capital", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great.clone() }, Detail::Near, 3200.0, (at(0.0, 0.0), 4300.0, 48.0, -25.0));
    picture("capital-far", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great.clone() }, Detail::Far, 3200.0, (at(0.0, 0.0), 4300.0, 48.0, -25.0));
    picture("capital-harbor", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great.clone() }, Detail::Near, 3200.0, (at(0.0, 0.0), 800.0, 26.0, 20.0));
    picture("capital-harbor-far", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great.clone() }, Detail::Near, 3200.0, (at(0.0, 0.0), 1900.0, 32.0, 35.0));
    picture("castle", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great.clone() }, Detail::Near, 1700.0, (at(0.0, 0.0), 420.0, 24.0, -25.0));
    picture("capital-near", &Ground { frame, climate: Climate::Mild, ..south }, &Site { style: Style::Gabled, ..great }, Detail::Near, 1700.0, (at(0.0, 0.0), 1500.0, 38.0, -25.0));
    let savanna = Ground { climate: Climate::Savanna, ..desert };
    let jungle = Ground { frame, climate: Climate::Hot, woods: 0.45, ..south };
    let trees = Site { people: 60_000, style: Style::TreeCity, seed: 5, capital: true, ..port.clone() };
    picture("trees", &jungle, &trees, Detail::Near, 2600.0, (at(0.0, 60.0), 1500.0, 26.0, -30.0));
    for (name, style) in [("modern", Style::Modern), ("future", Style::Future)] {
        let city = Site { people: 90_000, style, seed: 9, share: 0.5, ..port.clone() };
        picture(name, &jungle, &city, Detail::Near, 2600.0, (at(0.0, 60.0), 1900.0, 24.0, -30.0));
        picture(&format!("{name}-harbor"), &jungle, &city, Detail::Near, 2000.0, (at(450.0, -820.0), 620.0, 22.0, 30.0));
        picture(&format!("{name}-near"), &jungle, &city, Detail::Near, 1400.0, (at(0.0, 60.0), 700.0, 20.0, 40.0));
    }
    picture("trees-half", &jungle, &Site { share: 0.35, ..trees.clone() }, Detail::Near, 2600.0, (at(0.0, 60.0), 1500.0, 26.0, -30.0));
    picture("trees-none", &jungle, &Site { share: 0.0, ..trees.clone() }, Detail::Near, 2600.0, (at(0.0, 60.0), 1500.0, 26.0, -30.0));
    picture("trees-near", &jungle, &trees, Detail::Near, 1700.0, (at(0.0, 0.0), 420.0, 18.0, 20.0));
    picture("huts", &savanna, &Site { people: 900, style: Style::Huts, seed: 2, walls: false, ..oasis.clone() }, Detail::Near, 900.0, (at(0.0, 0.0), 480.0, 32.0, 15.0));
    picture("north", &inland, &Site { people: 1500, style: Style::Longhouses, seed: 2, walls: false, ..oasis.clone() }, Detail::Near, 900.0, (at(0.0, 0.0), 560.0, 32.0, 15.0));
    picture("desert-near", &desert, &Site { capital: true, ..oasis.clone() }, Detail::Near, 900.0, (at(0.0, 0.0), 520.0, 30.0, 15.0));
    picture("harbor", &south, &port, Detail::Near, 1700.0, (at(0.0, 0.0), 420.0, 24.0, 20.0));
    picture("town-harbor", &land, &Site { middle: frame.dir(DVec2::new(250.0, -260.0)), ..site.clone() }, Detail::Near, 1700.0, (at(0.0, 0.0), 620.0, 24.0, 20.0));
    let fishers = Site { middle: frame.dir(DVec2::new(330.0, -360.0)), people: 800, walls: false, capital: false, seed: 4, ..site.clone() };
    picture("village-harbor", &land, &fishers, Detail::Near, 1700.0, (at(0.0, 0.0), 480.0, 24.0, 20.0));
    picture("mill", &south, &port, Detail::Near, 1700.0, (at(0.0, 0.0), 200.0, 28.0, -40.0));
    let nobody = Site { people: 0, ..site.clone() };
    let oaks = Ground { frame, climate: Climate::Mild, woods: 0.5, ..inland };
    picture("woods", &oaks, &nobody, Detail::Near, 1000.0, (at(0.0, 0.0), 800.0, 35.0, 20.0));
    picture("woods-far", &oaks, &nobody, Detail::Far, 3000.0, (at(0.0, 0.0), 4000.0, 48.0, 20.0));
    if ["all", "country"].contains(&what.as_str()) {
        let land = Ground { woods: 0.35, ..oaks };
        let (k, side) = (2, 2400.0);
        let mut squares: Vec<_> = (-k..=k).flat_map(|y| (-k..=k).map(move |x| DVec2::new(x as f64, y as f64) * side * 0.9)).map(|p| tile_at(frame.dir(p), VILLAGE_LEVEL)).collect();
        squares.sort();
        squares.dedup();
        let start = std::time::Instant::now();
        let sites: Vec<Site> = squares.iter().filter_map(|t| town::village(*t, RADIUS, 9, Style::Gabled, &|_| 45.0, &land, &|_| false)).collect();
        println!("{} squares, {} villages: {:?}", squares.len(), sites.len(), start.elapsed());
        let towns: Vec<Town> = sites.iter().map(|s| Town::new(s, &land)).collect();
        println!("laid out: {:?}", start.elapsed());
        let tris = world(&land, &towns.iter().collect::<Vec<_>>(), Detail::Near, 3600.0);
        draw(&tris, 1600, 1000, at(0.0, 0.0), 4600.0, 38.0, 15.0).save(&format!("{folder}/country.png"));
    }
}
