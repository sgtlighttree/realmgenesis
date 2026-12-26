//! Put a map of a real place on a planet and write what the generator made of it, to compare
//! with the real thing.
//!
//! `cargo run -p rg-pipeline --release --example import_window -- <map.png> <res> <seed> <out>`
//!
//! The map is a flat latitude/longitude picture (sea black, land from grey 0.1 up to white at
//! `MAX_M`, default 3000 m) placed by `PLACE=<lat>,<lon>,<km per pixel>` of its centre.
//! - `COAST=1`: use only its coastline, so ranges, rivers and lakes are the generator's own.
//! - `FREEDOM=<0..1>`: with heights, how far erosion may reshape them (0 = exact).
//! - `LAKES=1`: with heights, flat areas ringed by higher ground are lakes.
//! - `RIVERS=1`: with heights, rivers follow the map's own valleys.
//! - `ACTIVE=<lat>,<lon>,<lat>,<lon>[;...]`: brush strokes that mark coasts as active.
//! - `ALONE=1`: no other continents.
//!
//! Writes `<out>.f32` (heights, m) and `<out>-lakes.f32` (lake depth, m) at the map's own pixels,
//! and `<out>-rivers.txt` with one river reach per line: from lat lon, to lat lon, km² upstream
//! (weighted by rain).
use rg_geo::DetMath;
use glam::DVec3;
use rg_pipeline::{import, mask};
use rg_tectonics::util::par_map;
use std::fmt::Write;
use std::sync::Arc;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let env = |k: &str| std::env::var(k).ok();
    let numbers = |v: &str| -> Vec<f64> { v.split(',').map(|x| x.parse().unwrap()).collect() };
    let (png, out) = (std::fs::read(&a[0]).unwrap(), &a[3]);
    let (w, h) = import::png_size(&png).unwrap();
    let place = numbers(&env("PLACE").expect("PLACE=<lat>,<lon>,<km per pixel>"));

    let mut p = rg_pipeline::WorldParams::default();
    (p.tectonics.res, p.tectonics.seed) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let heights = mask::Elevation {
        max_m: env("MAX_M").map_or(3000.0, |v| v.parse().unwrap()),
        flat_lakes: env("LAKES").is_some(),
        own_rivers: env("RIVERS").is_some(),
        freedom: env("FREEDOM").map_or(0.0, |v| v.parse().unwrap()),
        ..Default::default()
    };
    let patch = mask::Placement::Patch { center_deg: [place[0], place[1]], km_per_px: place[2], rotation_deg: 0.0, projection: mask::Projection::Equirect };
    let adjust = mask::MaskAdjust { threshold: 0.1, invert: false };
    let layer = import::layer_from_bytes(png, "png", patch, Default::default(), adjust, env("COAST").is_none().then_some(heights), None).unwrap();
    let c = &mut p.tectonics.conditioning;
    c.strict = true;
    c.outside_procedural = env("ALONE").is_none();
    c.masks = vec![Arc::new(layer)];
    for line in env("ACTIVE").iter().flat_map(|v| v.split(';')) {
        let path = numbers(line).chunks(2).map(|v| mask::dir_of(v[0], v[1])).collect();
        c.strokes.push(mask::Stroke::new(path, 150.0, mask::StrokeOp::Active));
    }

    p.erosion.river_min_area_km2 = 0.0; // every reach, so basins can be measured

    let radius_m = p.tectonics.radius_m;
    let world = rg_pipeline::generate(&p);
    let hydrology = world.hydrology.as_ref().unwrap();
    let ground = rg_pipeline::terrain_sampler(&world);
    let step = (place[2] * 1000.0 / radius_m).to_degrees();
    let dir = |i: usize| -> DVec3 {
        let (x, y) = ((i as u32 % w) as f64 + 0.5 - w as f64 / 2.0, (i as u32 / w) as f64 + 0.5 - h as f64 / 2.0);
        mask::dir_of(place[0] - y * step, place[1] + x * step)
    };
    let n = (w * h) as usize;
    let write = |name: String, v: Vec<f32>| std::fs::write(name, v.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    write(format!("{out}.f32"), par_map(n, |i| ground.macro_height(dir(i)) as f32));
    write(format!("{out}-lakes.f32"), par_map(n, |i| hydrology.lake_depth_m.sample(dir(i))));

    let lat_lon = |d: DVec3| (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
    let mut rivers = String::new();
    for r in &hydrology.rivers {
        let ((la, lo), (lb, mb)) = (lat_lon(r.from), lat_lon(r.to));
        if (la - place[0]).abs() < h as f64 * step / 2.0 && (lo - place[1]).abs() < w as f64 * step / 2.0 {
            writeln!(rivers, "{la:.4} {lo:.4} {lb:.4} {mb:.4} {:.0}", r.area_km2).unwrap();
        }
    }
    std::fs::write(format!("{out}-rivers.txt"), rivers).unwrap();
}
