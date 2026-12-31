//! Bake a window of a world at 150-300 m (R4; `docs/design/regional-bakes.md`).
//!
//! `cargo run -p rg-pipeline --release --example regional_bake -- <seed> <lat> <lon> <size_km> <n> <out_prefix>`
//!
//! Writes, all `n × n` with north up (gnomonic projection about the centre):
//! - `<out>.png`: hillshade with rivers and lakes, light from the north-west;
//! - `<out>_first.png`: the rough version that comes first;
//! - `<out>_planet.png`: the same window from the committed planet, for comparison;
//! - `<out>_height.png`: 16-bit grey heights; metres = offset + step · value (see the JSON);
//! - `<out>.json`: place, scale and statistics.
//!
//! Options (environment): `RG_RES` and the other world overrides (`common/mod.rs`; 896 = Ultra),
//! `RG_WORLD=<file.rgworld>` bakes a saved world instead of a seed, `RG_RIVERS=0`
//! hides rivers, `RG_FABRIC=0` gives even rock without layers and faults, `RG_ICE=0` leaves out the glaciers, `RG_CACHE=<dir>` keeps the generated world and its history between runs
//! (delete it after changing the generator).
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use common::env;
use rg_erosion::refine_aged::AgedLand;
use rg_geo::CubeField;
use rg_pipeline::regional::{crust_history, erosion_params, ice_line, planet_input, CrustHistory};
use rg_pipeline::World;
use rg_regional::{bake_with_first, Bake, BakeParams, Planet, Window};
use rg_world::{Chunk, WorldFile};
use std::path::{Path, PathBuf};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let number = |k: usize| a.get(k).and_then(|v| v.parse::<f64>().ok());
    let (Some(seed), Some(lat), Some(lon), Some(size_km), Some(n), Some(out)) = (number(0), number(1), number(2), number(3), number(4), a.get(5)) else {
        eprintln!("usage: regional_bake <seed> <lat> <lon> <size_km> <n> <out_prefix>");
        std::process::exit(2);
    };
    let (world, history) = load(seed as u64);
    let hydrology = world.hydrology.as_ref().expect("a world with rivers");
    let erosion = erosion_params(&world.params);
    let t0 = Instant::now();
    let ice = ice_line(&world).filter(|_| env::<u8>("RG_ICE").is_none_or(|v| v != 0));
    let planet = Planet::new(planet_input(&world, hydrology, &history, ice.as_ref(), &erosion));
    let window = Window::new(lat, lon, size_km * 1000.0, n as usize, world.params.tectonics.radius_m);
    eprintln!("planet prepared in {:.1} s", t0.elapsed().as_secs_f64());
    let t1 = Instant::now();
    let mut p = BakeParams::default();
    if let Some(f) = env("RG_FABRIC") {
        p.fabric = f;
    }
    let first = |b: Bake| {
        eprintln!("a rough version after {:.1} s", t1.elapsed().as_secs_f64());
        write_shade(&format!("{out}_first.png"), &b, &b.height_m, true);
    };
    let b = bake_with_first(&planet, &window, &p, &|_, _| true, Some(&first)).expect("never stopped");
    let seconds = t1.elapsed().as_secs_f64();

    let n = window.n;
    let flat: Vec<f32> = (0..n * n).map(|i| planet.surface.macro_height(window.dir((i % n) as f64, (i / n) as f64)) as f32).collect();
    let s = stats(&b, &flat);
    let lakes = b.lake_level_m.iter().zip(&b.height_m).filter(|(l, h)| **l > **h).map(|(l, h)| l - h);
    eprintln!("{} lake samples, deepest {:.0} m; {} of fjord", lakes.clone().count(), lakes.fold(0.0, f32::max), b.fjord.iter().filter(|f| **f).count());
    eprintln!("baked in {seconds:.1} s, corrected {:.0} m\n{s:#}", b.corrected_m);
    let rivers = env::<u8>("RG_RIVERS").is_none_or(|v| v != 0);
    write_shade(&format!("{out}.png"), &b, &b.height_m, rivers);
    write_shade(&format!("{out}_planet.png"), &b, &flat, false);

    // Fixed offset and step from the raster's own range, so nothing is cut off.
    let (low, high) = b.height_m.iter().fold((f32::MAX, f32::MIN), |(l, h), &v| (l.min(v), h.max(v)));
    let step = ((high - low) / 65535.0).max(1.0e-3);
    let grey: Vec<u8> = b.height_m.iter().flat_map(|&v| (((v - low) / step).round() as u16).to_be_bytes()).collect();
    write_png(&format!("{out}_height.png"), n, png::ColorType::Grayscale, png::BitDepth::Sixteen, &grey);
    let sidecar = serde_json::json!({
        "projection": "gnomonic, north up, first sample = north-west corner",
        "lat": lat, "lon": lon, "size_km": size_km, "n": n, "cell_m": window.cell_m(), "radius_m": window.radius_m,
        "seed": world.params.tectonics.seed, "edge_band_km": b.band_m / 1000.0,
        "height": { "offset_m": low, "step_m": step, "sea_level_m": 0.0 },
        "bake_seconds": seconds, "stats": s,
    });
    std::fs::write(format!("{out}.json"), serde_json::to_string_pretty(&sidecar).unwrap()).unwrap();
}

/// The world and its history: from `RG_WORLD`, or generated (and kept in `RG_CACHE`).
fn load(seed: u64) -> (World, CrustHistory) {
    let read = |path: &Path| std::fs::read(path).ok().and_then(|b| WorldFile::read_from(&b[..]).ok());
    let world_at = std::env::var("RG_WORLD").ok().map(PathBuf::from);
    let kept = std::env::var("RG_CACHE").ok().map(|d| PathBuf::from(d).join(format!("s{seed}-r{}", env::<u32>("RG_RES").unwrap_or(0))));
    let from = world_at.clone().or(kept.as_ref().map(|k| k.with_extension("world")));
    let world = from.and_then(|p| read(&p)).map(|f| rg_pipeline::file::from_file(&f).expect("a world file"));
    if world.is_none() && world_at.is_some() {
        panic!("RG_WORLD can't be read");
    }
    let world = world.unwrap_or_else(|| {
        let w = common::world(seed);
        if let Some(k) = &kept {
            let mut buf = Vec::new();
            rg_pipeline::file::to_file(&w).write_to(&mut buf).unwrap();
            std::fs::create_dir_all(k.parent().unwrap()).unwrap();
            std::fs::write(k.with_extension("world"), buf).unwrap();
        }
        w
    });
    let kept = kept.filter(|_| world_at.is_none()).map(|k| k.with_extension("history"));
    if let Some(h) = kept.as_ref().and_then(|p| read(p)) {
        return (world, history_from(&h));
    }
    let t = Instant::now();
    let h = crust_history(&world, &|_| true).expect("only land with ages can be baked");
    eprintln!("history made again in {:.1} s", t.elapsed().as_secs_f64());
    if let Some(path) = kept {
        let mut buf = Vec::new();
        history_file(&h).write_to(&mut buf).unwrap();
        std::fs::write(path, buf).unwrap();
    }
    (world, h)
}

/// The history as a file, only for this example's cache.
fn history_file(h: &CrustHistory) -> WorldFile {
    let a = &h.aged;
    let bits = |v: &[bool]| v.iter().map(|&b| b as u8).collect::<Vec<u8>>();
    WorldFile {
        header: serde_json::json!({ "res": a.res, "runoff_res": h.runoff.res, "edges_yr": a.edges_yr }),
        chunks: vec![
            Chunk::u8s("ocean", &bits(&a.ocean)),
            Chunk::u8s("closed", &bits(&a.closed)),
            Chunk::f32s("height_m", &a.height_m),
            Chunk::f32s("uplift", &a.uplift),
            Chunk::f32s("softness", &a.softness),
            Chunk::f32s("start_m", &a.start_m),
            Chunk::f32s("late_yr", &a.late_yr),
            Chunk::f32s("ice_speed", &a.ice_speed),
            Chunk::f32s("grain", &a.grain.concat()),
            Chunk::f32s("inland_sea_m", &a.inland_sea_m),
            Chunk::f32s("bare_m", &a.bare_m),
            Chunk::f32s("runoff", &h.runoff.data),
        ],
    }
}

fn history_from(f: &WorldFile) -> CrustHistory {
    let floats = |name: &str| f.chunk(name).and_then(Chunk::as_f32s).expect("a history file");
    let bits = |name: &str| f.chunk(name).expect("a history file").bytes.iter().map(|&b| b != 0).collect();
    CrustHistory {
        aged: AgedLand {
            res: f.header["res"].as_u64().unwrap() as u32,
            ocean: bits("ocean"),
            closed: bits("closed"),
            height_m: floats("height_m"),
            edges_yr: f.header["edges_yr"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect(),
            uplift: floats("uplift"),
            softness: floats("softness"),
            start_m: floats("start_m"),
            late_yr: floats("late_yr"),
            ice_speed: floats("ice_speed"),
            grain: floats("grain").chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect(),
            inland_sea_m: floats("inland_sea_m"),
            bare_m: floats("bare_m"),
            rivers: Vec::new(),
            lakes: Vec::new(),
        },
        runoff: CubeField { res: f.header["runoff_res"].as_u64().unwrap() as u32, data: floats("runoff") },
    }
}

fn stats(b: &Bake, planet: &[f32]) -> serde_json::Value {
    let (n, cell) = (b.window.n, b.window.cell_m());
    let land: Vec<usize> = (0..n * n).filter(|&i| planet[i] > 0.0).collect();
    let mean = |f: &dyn Fn(usize) -> f64| land.iter().map(|&i| f(i)).sum::<f64>() / land.len().max(1) as f64;
    let mut slopes: Vec<f64> = land.iter().filter(|&&i| b.from_band(i)).map(|&i| slope(&b.height_m, n, i, cell).atan_det().to_degrees()).collect();
    slopes.sort_by(f64::total_cmp);
    let share = |q: f64| slopes.get(((slopes.len() as f64 - 1.0) * q).max(0.0) as usize).copied().unwrap_or(0.0);
    // Highest minus lowest ground within 10 km squares: the usual measure of local relief.
    let block = ((10_000.0 / cell).round() as usize).max(2);
    let mut relief = Vec::new();
    for y in (0..n - block).step_by(block) {
        for x in (0..n - block).step_by(block) {
            let cells = || (0..block * block).map(|k| (y + k / block) * n + x + k % block);
            if cells().all(|i| planet[i] > 0.0 && b.from_band(i)) {
                let (low, high) = cells().fold((f32::MAX, f32::MIN), |(l, h), i| (l.min(b.height_m[i]), h.max(b.height_m[i])));
                relief.push((high - low) as f64);
            }
        }
    }
    relief.sort_by(f64::total_cmp);
    // Rivers bound to the grid run dead straight: the share of river cells with twelve equal
    // steps ahead of them.
    let next = |i: usize| b.receiver[i] as usize;
    let (mut straight, mut all) = (0usize, 0usize);
    for &i in land.iter().filter(|&&i| b.drainage_km2[i] > 20.0) {
        let step = next(i) as i64 - i as i64;
        let mut at = i;
        let run = (0..12).take_while(|_| { let to = next(at); let same = to != at && to as i64 - at as i64 == step; at = to; same }).count();
        all += 1;
        straight += (run == 12) as usize;
    }
    // Hack's law: river length grows as area^0.55-0.6 on Earth. Longest way down to each cell,
    // for basins of 10-1000 km² that lie wholly inside the window.
    let mut donors = vec![0u32; n * n];
    (0..n * n).filter(|&i| next(i) != i).for_each(|i| donors[next(i)] += 1);
    let mut whole = vec![true; n * n];
    b.crossings.iter().filter(|c| c.to.is_none()).for_each(|c| whole[c.at] = false);
    let mut ready: Vec<usize> = (0..n * n).filter(|&i| donors[i] == 0).collect();
    let mut length = vec![0.0f64; n * n];
    let mut points: Vec<(f64, f64)> = Vec::new();
    while let Some(i) = ready.pop() {
        let r = next(i);
        if (10.0..1000.0).contains(&b.drainage_km2[i]) && whole[i] && planet[i] > 0.0 {
            points.push(((b.drainage_km2[i] as f64).ln_det(), length[i].max(cell).ln_det()));
        }
        if r != i {
            let step = if r.abs_diff(i) == 1 || r.abs_diff(i) == n { cell } else { cell * std::f64::consts::SQRT_2 };
            length[r] = length[r].max(length[i] + step);
            whole[r] &= whole[i];
            donors[r] -= 1;
            if donors[r] == 0 {
                ready.push(r);
            }
        }
    }
    let m = points.len().max(1) as f64;
    let (ax, ay) = points.iter().fold((0.0, 0.0), |s, p| (s.0 + p.0 / m, s.1 + p.1 / m));
    let (xx, xy) = points.iter().fold((0.0, 0.0), |s, p| (s.0 + (p.0 - ax).powi_det(2), s.1 + (p.0 - ax) * (p.1 - ay)));

    serde_json::json!({
        "land_share": land.len() as f64 / (n * n) as f64,
        "mean_m": mean(&|i| b.height_m[i] as f64), "planet_mean_m": mean(&|i| planet[i] as f64),
        "max_m": b.height_m.iter().fold(f32::MIN, |a, &v| a.max(v)),
        "slope_deg": { "p50": share(0.5), "p90": share(0.9), "p99": share(0.99), "max": share(1.0) },
        "relief_10km_m": { "p50": relief.get(relief.len() / 2), "p90": relief.get(relief.len() * 9 / 10) },
        "hack_exponent": xy / xx,
        "straight_river_share": straight as f64 / all.max(1) as f64,
        "corrected_rms_m": b.corrected_m,
    })
}

/// Rise per metre at node `i`, one-sided on the edge.
fn slope(h: &[f32], n: usize, i: usize, cell: f64) -> f64 {
    let (x, y) = gradient(h, n, i, cell);
    x.hypot_det(y)
}

fn gradient(h: &[f32], n: usize, i: usize, cell: f64) -> (f64, f64) {
    let (x, y) = (i % n, i / n);
    let at = |x: usize, y: usize| h[y * n + x].max(0.0) as f64;
    let (l, r, t, b) = (x.saturating_sub(1), (x + 1).min(n - 1), y.saturating_sub(1), (y + 1).min(n - 1));
    ((at(r, y) - at(l, y)) / ((r - l) as f64 * cell), (at(x, b) - at(x, t)) / ((b - t) as f64 * cell))
}

/// Hillshade (sun 45° high in the north-west, heights as they are), tinted by height.
fn write_shade(path: &str, b: &Bake, h: &[f32], rivers: bool) {
    let (n, cell) = (b.window.n, b.window.cell_m());
    let mut rgb = Vec::with_capacity(3 * n * n);
    for i in 0..n * n {
        let (gx, gy) = gradient(h, n, i, cell);
        // Gentle land gets some exaggeration, or plains would be blank.
        let ex = 2.0;
        let (nx, ny) = (-gx * ex, -gy * ex);
        let light = (nx * -0.5 + ny * -0.5 + std::f64::consts::FRAC_1_SQRT_2) / (1.0 + nx * nx + ny * ny).sqrt();
        let light = 0.25 + 0.95 * light.max(0.0);
        let tint = |stops: &[(f32, [f64; 3])]| {
            let k = stops.iter().rposition(|s| h[i] >= s.0).unwrap_or(0).min(stops.len() - 2);
            let t = ((h[i] - stops[k].0) / (stops[k + 1].0 - stops[k].0)).clamp(0.0, 1.0) as f64;
            std::array::from_fn::<f64, 3, _>(|c| stops[k].1[c] + (stops[k + 1].1[c] - stops[k].1[c]) * t)
        };
        let mut c = tint(&[(0.0, [150.0, 168.0, 128.0]), (400.0, [186.0, 188.0, 146.0]), (1500.0, [198.0, 180.0, 150.0]), (3000.0, [190.0, 176.0, 166.0]), (5000.0, [240.0, 240.0, 242.0])]).map(|v| v * light);
        let river = b.drainage_km2[i];
        if b.lake_level_m[i].is_finite() {
            c = [80.0, 120.0, 165.0];
        } else if h[i] <= 0.0 {
            c = [98.0, 130.0, 160.0];
        } else if rivers && river > 100.0 {
            let strong = ((river as f64 / 100.0).log10_det() / 3.0).clamp(0.25, 1.0);
            c = std::array::from_fn(|k| c[k] + ([50.0, 95.0, 150.0][k] - c[k]) * strong);
        }
        rgb.extend(c.map(|v| v.round().clamp(0.0, 255.0) as u8));
    }
    write_png(path, n, png::ColorType::Rgb, png::BitDepth::Eight, &rgb);
}

fn write_png(path: &str, n: usize, color: png::ColorType, depth: png::BitDepth, data: &[u8]) {
    let mut e = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(path).expect("create the PNG")), n as u32, n as u32);
    e.set_color(color);
    e.set_depth(depth);
    e.write_header().unwrap().write_image_data(data).unwrap();
}
