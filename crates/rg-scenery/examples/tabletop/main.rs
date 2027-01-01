//! Draws the models, and invented places made of them, into PNGs, without a GPU:
//! `cargo run --release -p rg-scenery --example tabletop -- <folder> [kit|town|close|far|village|desert|city|woods]`
#![allow(clippy::disallowed_methods)] // Pictures to look at; nothing here has to be the same everywhere.

mod draw;

use draw::{draw, tinted, Tri};
use glam::{DVec2, DVec3, Mat4, Vec3};
use rg_scenery::land::soft;
use rg_scenery::town::tile_at;
use rg_scenery::{kit, scene, Climate, Detail, Frame, Land, Model, Piece, Site, Style, Town, LEVEL};

fn stand(tris: &mut Vec<Tri>, model: &Model, p: &Piece) {
    let turn = Mat4::from_rotation_z(p.turn);
    let size = Vec3::from(p.size);
    for t in model.indices.chunks(3) {
        let c = [0, 1, 2].map(|k| model.corners[t[k] as usize]);
        let at = c.map(|c| turn.transform_point3(Vec3::from(c.at) * size) + Vec3::new(p.at[0], p.at[1], p.ground_m));
        let normal = turn.transform_vector3(Vec3::from(c[0].normal) / size).normalize();
        tris.push(Tri { at, normal, color: tinted(c[0].color, p.tint), alpha: 1.0, lift: 0.0 });
    }
}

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
        let stretch = if ["Wall", "Fence", "Hedge"].contains(&m.name) { 8.0 } else { 1.0 };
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
    let step = 14.0;
    let n = (reach / step) as i32;
    for (x, y) in (-n..n).flat_map(|y| (-n..n).map(move |x| (x, y))) {
        let p = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, b)| {
            let q = DVec2::new((x + a) as f64, (y + b) as f64) * step;
            q.extend(land.height_m(land.frame.dir(q))).as_vec3()
        });
        let q = DVec2::new(x as f64 + 0.5, y as f64 + 0.5) * step;
        let dry = land.dry(q);
        let c = if dry < 0.0 { [78, 124, 146] } else if dry < 14.0 { sand } else { grass };
        let shade = if dry < 0.0 { 1.0 + (-dry / 900.0).min(0.4) as f32 * -0.6 } else { 1.0 + 0.07 * soft(q, 90.0, 6) as f32 };
        let color = tinted([c[0], c[1], c[2], 0], [0; 4]) * shade;
        for at in [[p[0], p[1], p[2]], [p[0], p[2], p[3]]] {
            let normal = (at[1] - at[0]).cross(at[2] - at[0]).normalize();
            tris.push(Tri { at, normal, color, alpha: 1.0, lift: 0.0 });
        }
    }
    let models = kit::models();
    let k = (reach / 500.0).ceil() as i32;
    let mut tiles: Vec<_> = (-k..=k).flat_map(|y| (-k..=k).map(move |x| DVec2::new(x as f64, y as f64) * 500.0)).map(|p| tile_at(land.frame.dir(p), LEVEL)).collect();
    tiles.sort();
    tiles.dedup();
    let mut covers = Vec::new();
    for tile in tiles {
        let scene = scene(tile, RADIUS, detail, land, towns);
        let from = Frame::of_tile(tile, RADIUS);
        let turn = from.east.dot(land.frame.north).atan2(from.east.dot(land.frame.east)) as f32;
        let here = |at: [f32; 2]| land.frame.at(from.dir(DVec2::new(at[0] as f64, at[1] as f64))).as_vec2();
        println!("{tile:?}: {} pieces, {} triangles, {} of covers", scene.pieces.len(), scene.pieces.iter().map(|p| models[p.model as usize].indices.len() / 3).sum::<usize>(), scene.covers.len() / 3);
        for p in &scene.pieces {
            let at = here(p.at);
            if at.abs().max_element() < reach as f32 {
                stand(&mut tris, &models[p.model as usize], &Piece { at: at.to_array(), turn: p.turn + turn, ..*p });
            }
        }
        for c in scene.covers.chunks(3) {
            let at = [0, 1, 2].map(|k| here(c[k].at).extend(c[k].ground_m + 0.05));
            if at[0].truncate().abs().max_element() < reach as f32 {
                let normal = (at[1] - at[0]).cross(at[2] - at[0]).normalize();
                let alpha = c.iter().map(|c| c.color[3] as f32).sum::<f32>() / 765.0;
                covers.push(Tri { at, normal, color: tinted([c[0].color[0], c[0].color[1], c[0].color[2], 0], [0; 4]), alpha, lift: 1.0 + c[0].above_m * 20.0 });
            }
        }
    }
    covers.sort_by(|a, b| a.lift.total_cmp(&b.lift));
    // The ground first, then what lies on it, then what stands.
    let ground = (8 * n * n) as usize;
    let stands = tris.split_off(ground);
    tris.extend(covers);
    tris.extend(stands);
    tris
}

fn main() {
    let mut args = std::env::args().skip(1);
    let folder = args.next().expect("a folder for the pictures");
    let what = args.next().unwrap_or("all".into());
    if ["all", "kit"].contains(&what.as_str()) {
        sheet(&folder);
    }
    let at = |x: f32, y: f32| Vec3::new(x, y, 12.0);
    let middle = DVec3::new(0.62, 0.21, 0.71).normalize();
    let frame = Frame::new(middle, RADIUS);
    let land = Ground { frame, climate: Climate::Mild, hills: 34.0, river: true, coast: true, woods: 0.45 };
    let site = Site { middle, radius_m: RADIUS, seed: 7, people: 9000, style: Style::Gabled, roads: vec![0.5, 1.7, 3.6, 4.9, 5.7], walls: true, capital: true };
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
        draw(&tris, 1600, 1000, view.0, view.1, view.2, view.3).save(&format!("{folder}/{name}.png"));
    };
    picture("town", &land, &site, Detail::Near, 1900.0, (at(0.0, 0.0), 2300.0, 48.0, -20.0));
    picture("close", &land, &site, Detail::Near, 1300.0, (at(60.0, -130.0), 800.0, 32.0, -35.0));
    picture("far", &land, &site, Detail::Far, 1900.0, (at(0.0, 0.0), 2300.0, 48.0, -20.0));
    let village = Site { people: 380, walls: false, capital: false, seed: 3, roads: vec![1.1, 4.0], ..site.clone() };
    let inland = Ground { frame, climate: Climate::Cold, coast: false, woods: 0.6, hills: 50.0, ..land };
    picture("village", &inland, &village, Detail::Near, 1000.0, (at(0.0, 0.0), 850.0, 38.0, 20.0));
    let desert = Ground { frame, climate: Climate::Desert, coast: false, woods: 0.05, hills: 20.0, ..land };
    let oasis = Site { people: 4000, style: Style::Flat, seed: 11, capital: false, roads: vec![0.9, 2.9, 4.6], ..site.clone() };
    picture("desert", &desert, &oasis, Detail::Near, 1300.0, (at(0.0, 0.0), 1250.0, 42.0, 15.0));
    let south = Ground { frame, climate: Climate::DrySummer, woods: 0.25, hills: 45.0, ..land };
    let port = Site { people: 30_000, style: Style::Hipped, seed: 5, ..site.clone() };
    picture("city", &south, &port, Detail::Near, 2600.0, (at(0.0, 60.0), 3300.0, 50.0, -30.0));
    let nobody = Site { people: 0, ..site.clone() };
    let oaks = Ground { frame, climate: Climate::Mild, woods: 0.5, ..inland };
    picture("woods", &oaks, &nobody, Detail::Near, 1000.0, (at(0.0, 0.0), 800.0, 35.0, 20.0));
    picture("woods-far", &oaks, &nobody, Detail::Far, 3000.0, (at(0.0, 0.0), 4000.0, 48.0, 20.0));
}
