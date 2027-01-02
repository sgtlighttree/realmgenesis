//! The scenery around a place of a saved world: counts, times and a picture, without a GPU.
//! `cargo run --release -p rg-pipeline --example scenery -- <world file> <folder> [lat,lon | town's rank | coldest] [tiles to each side] [camera distance, m] [tilt] [as if so much snow lay there, 0 to 1]`
#![allow(clippy::disallowed_methods)] // Pictures to look at; nothing here has to be the same everywhere.

#[path = "../../rg-scenery/examples/tabletop/draw.rs"]
#[allow(dead_code)]
mod draw;

use draw::{Tri, draw, tinted};
use glam::{DVec2, Mat4, Vec3};
use rg_geo::TileId;
use rg_pipeline::scenery::{Climate, Scenery, tile_at};
use rg_scenery::{Detail, Frame, Model, Piece, kit};
use std::time::Instant;

/// The color of a face with the piece's tint and its snow.
fn snowed(c: [u8; 4], p: &Piece, up: f32) -> [u8; 4] {
    let mixed = [0, 1, 2].map(|k| ((c[k] as u32 * (255 - c[3] as u32) + p.tint[k] as u32 * c[3] as u32) / 255) as u8);
    let [r, g, b] = p.with_snow(mixed, up);
    [r, g, b, 0]
}

fn stand(tris: &mut Vec<Tri>, model: &Model, p: &Piece, place: &dyn Fn([f32; 2], f32) -> Vec3) {
    let (turn, size, foot) = (Mat4::from_rotation_z(p.turn), Vec3::from(p.size), place(p.at, p.ground_m));
    for t in model.indices.chunks(3) {
        let c = [0, 1, 2].map(|k| model.corners[t[k] as usize]);
        let normal = turn.transform_vector3(Vec3::from(c[0].normal) / size).normalize();
        tris.push(Tri { at: c.map(|c| foot + turn.transform_point3(Vec3::from(c.at) * size)), normal, color: tinted(snowed(c[0].color, p, (Vec3::from(c[0].normal) / size).normalize().z), [0; 4]), alpha: 1.0, lift: 0.0 });
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let number = |k: usize| args.get(k).map(|a| a.parse::<f64>().expect("a number"));
    let file = std::fs::File::open(&args[0]).expect("the world file opens");
    let w = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(std::io::BufReader::new(file)).expect("a world file")).expect("a world");
    let radius_m = w.params.tectonics.radius_m;
    let sampler = rg_pipeline::close_up::display_sampler(&w);
    let t = Instant::now();
    let s = Scenery::new(&w);
    let ms = |t: Instant| t.elapsed().as_secs_f64() * 1000.0;
    println!("index: {:.0} ms, {:?} points of roads and rivers, {} close-ups", ms(t), s.points(), w.close_ups.len());
    let towns = &w.alive.as_ref().expect("people").society.settlements;
    let snow = |d: glam::DVec3| Climate::at(&w, d, sampler.macro_height(d).max(0.0) as f32, 0.0).snow;
    let place = match args.get(2).and_then(|a| a.split_once(',')) {
        Some((lat, lon)) => rg_pipeline::layers::dir(lat.parse::<f64>().expect("a latitude").to_radians(), lon.parse::<f64>().expect("a longitude").to_radians()),
        None if args.get(2).is_some_and(|a| a == "coldest") => towns.iter().map(|t| t.dir).max_by(|a, b| snow(*a).total_cmp(&snow(*b))).expect("a town"),
        None => towns[number(2).unwrap_or(1.0) as usize - 1].dir,
    };
    let around = number(3).unwrap_or(1.0) as i32;
    let index = (0..towns.len()).max_by(|&a, &b| towns[a].dir.dot(place).total_cmp(&towns[b].dir.dot(place))).expect("a town");
    let t = Instant::now();
    let b = s.town(&w, &sampler, index);
    let (lat, lon) = (b.site.middle.z.asin().to_degrees(), b.site.middle.y.atan2(b.site.middle.x).to_degrees());
    println!("nearest town, {:.1} ms: {} people at {lat:.2} {lon:.2}, {:?}, {} roads, walls {}, seat {}: {:.0} m to its rim, {} things, snow {:.2}", ms(t), b.site.people, b.site.style, b.site.roads.len(), b.site.walls, b.seat, b.town.size_m, b.town.stands.len(), snow(place));
    let models = kit::models();
    let middle = Frame::new(place, radius_m);
    let at0 = sampler.macro_height(place).max(0.0) as f32;
    // Like a viewer that sees the globe from close by: every tile on the one plane in the middle.
    let mut tiles: Vec<TileId> = Vec::new();
    let wide = TileId::cell_size_m(rg_scenery::LEVEL, radius_m) * 256.0;
    for y in -2 * around..=2 * around {
        for x in -2 * around..=2 * around {
            let id = tile_at(middle.dir(DVec2::new(x as f64, y as f64) * wide * 0.5));
            if !tiles.contains(&id) {
                tiles.push(id);
            }
        }
    }
    let (mut tris, mut covers) = (Vec::new(), Vec::new());
    for &tile in &tiles {
        for detail in [Detail::Far, Detail::Near] {
            let t = Instant::now();
            let mut scene = s.scene(&w, &sampler, tile, detail);
            let took = ms(t);
            if let Some(share) = number(6) {
                scene.pieces.iter_mut().for_each(|p| p.tint[3] = (255.0 * (1.0 - share)) as u8);
                for c in &mut scene.covers {
                    let [r, g, b, a] = c.color;
                    let [r, g, b] = rg_scenery::snowed([r, g, b], share as f32 * if c.above_m > 0.13 { 0.5 } else { 1.0 });
                    c.color = [r, g, b, a];
                }
            }
            let sum: usize = scene.pieces.iter().map(|p| models[p.model as usize].indices.len() / 3).sum();
            println!("{tile:?} {detail:?}: {took:5.1} ms, {} pieces, {sum} triangles, {} of covers, towns {:?}", scene.pieces.len(), scene.covers.len() / 3, s.towns_on(tile));
            if detail == Detail::Far {
                continue;
            }
            let own = Frame::of_tile(tile, radius_m);
            let on = |p: [f32; 2], h: f32| middle.at(own.dir(DVec2::new(p[0] as f64, p[1] as f64))).as_vec2().extend(h - at0);
            scene.pieces.iter().for_each(|p| stand(&mut tris, &models[p.model as usize], p, &on));
            for c in scene.covers.as_chunks::<3>().0 {
                covers.push(Tri { at: c.map(|c| on(c.at, c.ground_m + c.above_m)), normal: Vec3::Z, color: tinted([c[0].color[0], c[0].color[1], c[0].color[2], 0], [0; 4]), alpha: c[0].color[3] as f32 / 255.0, lift: 1.0 + c[0].above_m * 20.0 });
            }
            let land = s.land(&w, &sampler, tile);
            const N: usize = 96;
            let spot = |x: usize, y: usize| (x as f64 / N as f64, y as f64 / N as f64);
            for k in 0..N * N {
                let (x, y) = (k % N, k / N);
                let mid = ((x as f64 + 0.5) / N as f64, (y as f64 + 0.5) / N as f64);
                let at = own.at(land.dir(mid.0, mid.1));
                let wet = land.is_all_water() || land.is_wet(mid) || land.to_river(at) < 0.0;
                let color = if wet {
                    Vec3::new(0.10, 0.22, 0.32)
                } else {
                    let c = land.climate(mid);
                    let green = Vec3::new(0.27, 0.36, 0.13).lerp(Vec3::new(0.56, 0.45, 0.27), c.desert.max(0.6 * c.savanna));
                    let bare = if land.farms(mid) < c.farmed { green.lerp(Vec3::new(0.56, 0.50, 0.22), 0.5) } else { green };
                    bare.lerp(Vec3::new(0.82, 0.85, 0.90), number(6).map_or(c.snow, |s| s as f32))
                };
                let p = |(u, v): (f64, f64)| middle.at(land.dir(u, v)).as_vec2().extend(if land.is_all_water() { -at0 } else { land.ground((u, v)) - at0 });
                let (a, b, c, d) = (p(spot(x, y)), p(spot(x + 1, y)), p(spot(x + 1, y + 1)), p(spot(x, y + 1)));
                let normal = (b - a).cross(d - a).normalize();
                tris.extend([Tri { at: [a, b, c], normal, color, alpha: 1.0, lift: 0.0 }, Tri { at: [a, c, d], normal, color, alpha: 1.0, lift: 0.0 }]);
            }
        }
    }
    // On the ground, the upper ones later.
    covers.sort_by(|a, b| a.lift.total_cmp(&b.lift));
    tris.extend(covers);
    let (far, tilt) = (number(4).unwrap_or(2500.0) as f32, number(5).unwrap_or(40.0) as f32);
    let path = format!("{}/scenery-{}.png", args[1], index + 1);
    draw(&tris, 1600, 1000, Vec3::ZERO, far, tilt, 0.0).save(&path);
}
