//! The bare sea floor (before erosion, which leaves it alone) as a shaded map, and where its
//! trenches are:
//! `cargo run -p rg-tectonics --release --example probe_seafloor -- <seed> <out.png> [res]`
//!
//! Earth, for comparison: about 55,000 km of trenches, mostly along coasts and island arcs;
//! 0.9% of the sea floor lies at 6-7 km and 0.13% deeper (Costello et al. 2010).
//! `MARK=1` tints the trench lines: coast red, open ocean under a continental plate yellow,
//! ocean under ocean magenta.
use rg_geo::DetMath;
use glam::DVec3;
use rg_tectonics::grid::Grid;
use rg_tectonics::plates::Kind;
use rg_tectonics::TectonicsParams;
use std::f64::consts::PI;

/// A trench this near continental crust belongs to that coast.
const COASTAL_M: f64 = 250_000.0;

fn colour(h: f64) -> [f64; 3] {
    const STOPS: [(f64, [f64; 3]); 10] = [
        (-9000.0, [8., 20., 52.]), (-5000.0, [18., 46., 96.]), (-3000.0, [30., 74., 132.]), (-1000.0, [52., 112., 170.]),
        (-150.0, [96., 158., 204.]), (-1.0, [150., 196., 226.]), (0.0, [92., 140., 84.]), (800.0, [200., 196., 128.]),
        (2800.0, [150., 108., 80.]), (5500.0, [245., 245., 250.]),
    ];
    let k = STOPS.iter().position(|s| h < s.0).unwrap_or(STOPS.len() - 1).max(1);
    let (a, b) = (STOPS[k - 1], STOPS[k]);
    let t = ((h - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
    std::array::from_fn(|c| a.1[c] + (b.1[c] - a.1[c]) * t)
}

fn main() {
    let arg = |i: usize| std::env::args().nth(i);
    let seed: u64 = arg(1).and_then(|s| s.parse().ok()).unwrap_or(1);
    let res: u32 = arg(3).and_then(|s| s.parse().ok()).unwrap_or(320);
    let p = TectonicsParams { seed, res, ..Default::default() };
    let t = std::time::Instant::now();
    let (snap, pm, _) = rg_tectonics::generate_with_model(&p);
    let ms = t.elapsed().as_millis();
    let g = Grid::new(res);
    let h: Vec<f64> = (0..g.n).map(|a| snap.height_m.data[g.node_sample[a] as usize] as f64).collect();
    let cont: Vec<u32> = (0..g.n as u32).filter(|&a| snap.crust.data[g.node_sample[a as usize] as usize] == 1).collect();
    let to_cont = g.nearest_source(&cont, PI as f32);

    // Trench lines: each border has a node on both sides, so half the nodes count.
    let cell_km = g.spacing_rad() * p.radius_m / 1000.0;
    let mut group = vec![0u8; g.n];
    let mut km = [0.0f64; 3];
    let mut plates = [0usize; 5];
    for b in &pm.bnodes {
        plates[b.kind as usize] += 1;
        if b.kind != Kind::Subduction {
            continue;
        }
        let k = if (to_cont.dist_rad[b.node as usize] as f64) * p.radius_m < COASTAL_M { 0 } else if b.over_cont { 1 } else { 2 };
        group[b.node as usize] = k as u8 + 1;
        km[k] += 0.5 * cell_km;
    }
    let sea: f64 = (0..g.n).filter(|&a| h[a] <= 0.0).map(|a| g.weight[a] as f64).sum();
    let below = |m: f64| 100.0 * (0..g.n).filter(|&a| h[a] < -m).map(|a| g.weight[a] as f64).sum::<f64>() / sea;
    println!(
        "seed {seed} res {res}: trenches {:.0} km along coasts, {:.0} km open ocean under a continental plate, {:.0} km ocean under ocean; floor below 6 km {:.2}% (Earth 1.0), below 7 km {:.2}% (Earth 0.13); {} plates; {ms} ms",
        km[0], km[1], km[2], below(6000.0), below(7000.0), pm.plates.len()
    );

    let (ridge, faults) = pm.ridges.lengths_km(p.radius_m);
    println!("ridges: {ridge:.0} km spreading, {faults:.0} km of transform faults, {:.2} per km (Earth 62,000, 44,000, 0.71; Bird 2003)", faults / ridge);
    // `DUMP=<stem>`: heights as 3600x1800 f32 (for scoring against Earth) and the ridge nodes
    // (lon, lat, full spreading rate in mm/yr).
    if let Ok(stem) = std::env::var("DUMP") {
        let mut raw = Vec::with_capacity(3600 * 1800 * 4);
        for y in 0..1800 {
            for x in 0..3600 {
                let (lon, lat) = ((x as f64 + 0.5) / 1800.0 * PI - PI, PI / 2.0 - (y as f64 + 0.5) / 1800.0 * PI);
                let d = DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
                raw.extend(snap.height_m.sample(d).to_le_bytes());
            }
        }
        std::fs::write(format!("{stem}.f32"), raw).unwrap();
        let mut txt = String::new();
        for b in pm.bnodes.iter().filter(|b| b.kind == Kind::Ridge) {
            let d = g.dir[b.node as usize];
            txt += &format!("{:.4} {:.4} {:.1}\n", d.y.atan2_det(d.x).to_degrees(), d.z.asin_det().to_degrees(), b.speed_mm_yr);
        }
        std::fs::write(format!("{stem}.ridge"), txt).unwrap();
    }
    let Some(path) = arg(2) else { return };
    let (w, hh) = (1800usize, 900usize);
    let dir = |x: f64, y: f64| {
        let (lon, lat) = ((x / w as f64 - 0.5) * 2.0 * PI, (0.5 - y / hh as f64) * PI);
        DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det())
    };
    let cell = 2.0 * PI * p.radius_m / w as f64;
    let mark = std::env::var_os("MARK").is_some();
    let mut img = Vec::with_capacity(w * hh * 3);
    for y in 0..hh {
        let across = cell * (PI * ((y as f64 + 0.5) / hh as f64 - 0.5)).cos_det().max(0.2);
        for x in 0..w {
            let at = |dx: f64, dy: f64| snap.height_m.sample(dir((x as f64 + 0.5 + dx).rem_euclid(w as f64), (y as f64 + 0.5 + dy).clamp(0.5, hh as f64 - 0.5))) as f64;
            let (gx, gy) = ((at(1.0, 0.0) - at(-1.0, 0.0)) / (2.0 * across), (at(0.0, 1.0) - at(0.0, -1.0)) / (2.0 * cell));
            let n = DVec3::new(-gx * 25.0, gy * 25.0, 1.0).normalize();
            let light = (0.35 + 0.9 * n.dot(DVec3::new(-0.5, 0.5, 0.7).normalize()).max(0.0)).min(1.4);
            let mut c = colour(at(0.0, 0.0)).map(|v| v * light);
            if mark {
                match group[g.nearest_node(dir(x as f64 + 0.5, y as f64 + 0.5))] {
                    1 => c = [230., 60., 50.],
                    2 => c = [250., 220., 40.],
                    3 => c = [240., 60., 230.],
                    _ => {}
                }
            }
            img.extend(c.map(|v| v.clamp(0.0, 255.0) as u8));
        }
    }
    let mut e = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(&path).unwrap()), w as u32, hh as u32);
    e.set_color(png::ColorType::Rgb);
    e.set_depth(png::BitDepth::Eight);
    e.write_header().unwrap().write_image_data(&img).unwrap();
}
