//! Score generated land against Earth, as the app makes it.
//!
//! `cargo run -p rg-pipeline --release --example score_land -- <res> <seed,seed,...> [out_dir]`
//!
//! Scores are taken at Normal's cell size whatever `res` is. With `out_dir`, each world's heights
//! are written as `<seed>-<res>.f32`, a 3600 x 1800 latitude/longitude grid of f32 from the north
//! pole down (the layout of the Earth grid). `EARTH=<that grid>` scores Earth first. `STEADY=1`
//! uses the steady solver; `K=`, `PLAIN=`, `BACK=` override `AgeParams`.
#[path = "common/land_scores.rs"]
mod land_scores;
use rg_geo::DetMath;
use glam::DVec3;
use land_scores::{audit_scores, earth_cells, high_plateaus, read_earth, relief, Surface};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

fn row(name: &str, g: &Grid, s: &Surface, lakes: f64, closed: f64, note: &str) -> [f64; 11] {
    let land: Vec<usize> = (0..g.n).filter(|&i| s.h[i] > 0.0 && !s.skip[i]).collect();
    let total: f64 = land.iter().map(|&i| g.weight[i] as f64).sum();
    let mut by = land.clone();
    by.sort_by(|&a, &b| s.h[a].total_cmp(&s.h[b]));
    let mut below = 0.0;
    let median = by.iter().find(|&&i| { below += g.weight[i] as f64; below >= 0.5 * total }).map_or(0.0, |&i| s.h[i]);
    let mean = land.iter().map(|&i| s.h[i] * g.weight[i] as f64).sum::<f64>() / total;
    let share = |f: &dyn Fn(usize) -> bool| 100.0 * land.iter().filter(|&&i| f(i)).map(|&i| g.weight[i] as f64).sum::<f64>() / total;
    let rel = relief(g, &s.h);
    let (plains, plateau, _, _) = audit_scores(g, s);
    let v = [mean, median, share(&|i| s.h[i] > 1000.0), share(&|i| s.h[i] > 2000.0), share(&|i| s.h[i] > 4000.0), plains, share(&|i| rel[i] < 25.0), plateau, high_plateaus(g, s), lakes, closed];
    let max = by.last().map_or(0.0, |&i| s.h[i]);
    print_row(name, &v, &format!("{max:5.0}  {note}"));
    v
}

fn print_row(name: &str, v: &[f64; 11], note: &str) {
    println!("{name:<8} {:5.0} {:5.0}   {:4.1} {:4.1} {:4.1}   {:4.1} {:4.1}   {:4.1} {:4.1}   {:4.1} {:4.1}   {note}", v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10]);
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let env = |k: &str| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok());
    let res: u32 = a[0].parse().unwrap();
    let g = Grid::new(320);
    println!("          mean   mid    >1    >2   >4km  plains <25m  broad high-pl  lakes closed    max");
    if let Ok(path) = std::env::var("EARTH") {
        row("Earth", &g, &earth_cells(&g, &read_earth(&path), true), 2.5, 20.0, "(lakes, closed: literature)");
    }
    let mut all: Vec<[f64; 11]> = Vec::new();
    for seed in a[1].split(',') {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.seed = seed.parse().unwrap();
        p.tectonics.res = res;
        if env("STEADY").is_some() {
            p.erosion.land = rg_erosion::LandModel::Steady;
        }
        p.tectonics.conditioning.strict |= env("STRICT").is_some();
        // IMPORT=<png>,<lat>,<lon>,<km per pixel>,<max m>: a flat lat/lon heightmap on the planet
        // (sea black, land from grey 0.1 up).
        if let Ok(v) = std::env::var("IMPORT") {
            use rg_pipeline::{import, mask};
            let v: Vec<&str> = v.split(',').collect();
            let num = |i: usize| v[i].parse::<f64>().unwrap();
            let place = mask::Placement::Patch { center_deg: [num(1), num(2)], km_per_px: num(3), rotation_deg: 0.0, projection: mask::Projection::Equirect };
            let e = mask::Elevation { max_m: num(4) as f32, freedom: env("FREEDOM").unwrap_or(0.0) as f32, ..Default::default() };
            let m = import::layer_from_bytes(std::fs::read(v[0]).unwrap(), "png", place, Default::default(), mask::MaskAdjust { threshold: 0.1, invert: false }, Some(e), None).unwrap();
            p.tectonics.conditioning.strict = true;
            p.tectonics.conditioning.masks = vec![std::sync::Arc::new(m)];
        }
        let ages = &mut p.erosion.ages;
        (ages.quiet_myr, ages.belt_width, ages.plateaus) = (env("AGE").unwrap_or(0.0), env("WIDTH").unwrap_or(1.0), env("PLATEAUS").unwrap_or(1.0));
        (ages.k, ages.plain_slope, ages.background_mm_yr) = (env("K").unwrap_or(ages.k), env("PLAIN").unwrap_or(ages.plain_slope), env("BACK").unwrap_or(ages.background_mm_yr));
        ages.craton_k = env("CRATON").unwrap_or(ages.craton_k);
        let w = rg_pipeline::generate(&p);
        let s = rg_pipeline::terrain_sampler(&w);
        // Averages over each cell, as for Earth: single points of a finer preset show relief that
        // the averages don't have, so plateaus and plains came out too rare.
        let map: Vec<f32> = par_map(1800 * 3600, |p| {
            let (lat, lon) = ((90.0 - ((p / 3600) as f64 + 0.5) * 0.1).to_radians(), (((p % 3600) as f64 + 0.5) * 0.1 - 180.0).to_radians());
            s.macro_height(DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det())) as f32
        });
        let h = earth_cells(&g, &map, true).h;
        let hy = w.hydrology.as_ref().unwrap();
        let time = format!("{:.1} s of erosion, {} river reaches", w.timings.erosion_ms / 1000.0, hy.rivers.len());
        all.push(row(seed, &g, &Surface { h, skip: vec![false; g.n] }, hy.stats.lake_fraction * 100.0, hy.stats.endorheic_fraction * 100.0, &time));
        if let Some(dir) = a.get(2) {
            let bytes: Vec<u8> = map.iter().flat_map(|h| h.to_le_bytes()).collect();
            std::fs::write(format!("{dir}/{seed}-{res}.f32"), bytes).unwrap();
        }
    }
    print_row("average", &std::array::from_fn(|c| all.iter().map(|v| v[c]).sum::<f64>() / all.len() as f64), "");
}
