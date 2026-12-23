//! **Prototype** (`docs/design/proto-ages.md`): today's land against land with ages
//! (`rg_erosion::transient`), with numbers and pictures at identical scale, light and colours.
//!
//! `cargo run -p rg-pipeline --release --example proto_ages -- <seed> <out_dir> <K,K,...> [rebound,...]`
//!
//! Three lands are compared: **today** (30 Myr of erosion), **short** (the same generator with
//! 1 Myr, the cheap fix from the foundations audit) and **ages**.
//!
//! Env: `PNG=1` writes pictures for every setting, in that order; `OLD_M`, `BACKGROUND` (mm/yr),
//! `ROUNDS`, `FLEX_KM`, `LIMIT_M` (0 = no spreading), `CRATON_K`, `FLAT=1` (flat collision blocks), `MIN_RUNOFF` (driest relative runoff),
//!  `BEDS=1` (river beds, not cell means) override `AgeParams`; `EARTH=<earth.f32>` (see `probe_ablation.rs`)
//! also scores and draws Earth. Generated worlds are cached in `<out_dir>/<Myr>myr-<seed>.rgw`.
#[path = "common/land_scores.rs"]
mod land_scores;
use glam::DVec3;
use land_scores::{high_plateaus, audit_scores, earth_cells, read_earth, relief, Surface};
use rg_erosion::transient::{history, solve_history, AgeParams, History, Provinces};
use rg_geo::CubeField;
use rg_pipeline::{World, WorldParams};
use rg_tectonics::grid::Grid;
use rg_terrain::TerrainSampler;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

fn env(k: &str) -> Option<f64> {
    std::env::var(k).ok().and_then(|v| v.parse().ok())
}

fn list(a: Option<&String>, default: f64) -> Vec<f64> {
    a.map_or(vec![default], |s| s.split(',').map(|v| v.parse().expect("number")).collect())
}

/// The existing generator, with `myr` of erosion (30 = as shipped).
fn existing(seed: u64, myr: f64, dir: &Path) -> World {
    let path = dir.join(format!("{myr}myr-{seed}.rgw"));
    if let Ok(bytes) = std::fs::read(&path) {
        return rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).unwrap()).unwrap();
    }
    let mut p = WorldParams::default();
    p.tectonics.seed = seed;
    p.erosion.land = rg_erosion::LandModel::Steady;
    p.erosion.duration_myr = myr;
    let w = rg_pipeline::generate(&p);
    println!("{myr} Myr world: tectonics {:.0} ms, erosion with its climate pass {:.0} ms", w.timings.tectonics_ms, w.timings.erosion_ms);
    let mut buf = Vec::new();
    rg_pipeline::file::to_file(&w).write_to(&mut buf).unwrap();
    std::fs::write(&path, buf).unwrap();
    w
}

/// The kinds of land that get their own numbers.
struct Classes {
    names: [&'static str; 4],
    of: Vec<Option<usize>>,
}

fn classes(g: &Grid, land: &[bool], cont: &[bool], pv: &Provinces) -> Classes {
    let of = (0..g.n)
        .map(|a| {
            if !land[a] || !cont[a] {
                None
            } else if pv.young_m[a] > 1500.0 {
                Some(0)
            } else if pv.old[a] > 0.5 && pv.young_m[a].abs() < 200.0 {
                Some(1)
            } else if pv.table[a] > 0.7 && pv.old[a] < 0.05 && pv.young_m[a].abs() < 200.0 {
                Some(2)
            } else if pv.table[a] < 0.05 && pv.old[a] < 0.05 && pv.young_m[a].abs() < 100.0 {
                Some(3)
            } else {
                None
            }
        })
        .collect();
    Classes { names: ["young", "old", "table", "quiet"], of }
}

/// Area-weighted correlation over the nodes that pass `keep`.
fn correlation(g: &Grid, x: &[f64], y: &[f64], keep: impl Fn(usize) -> bool) -> f64 {
    let (mut w, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for i in (0..g.n).filter(|&i| keep(i)) {
        let a = g.weight[i] as f64;
        w += a;
        (sx, sy, sxx, syy, sxy) = (sx + a * x[i], sy + a * y[i], sxx + a * x[i] * x[i], syy + a * y[i] * y[i], sxy + a * x[i] * y[i]);
    }
    (w * sxy - sx * sy) / ((w * sxx - sx * sx) * (w * syy - sy * sy)).sqrt()
}

struct Scene<'a> {
    g: &'a Grid,
    land: &'a [bool],
    coast_m: &'a [f64],
    tectonic: &'a [f64],
    cl: &'a Classes,
}

impl Scene<'_> {
    fn header() {
        println!("{:<26} mean median  >1km  >2km  >4km    max | mean height / relief across 150 km, m: young, old, table, quiet | plains% plateau% high% parallel veins | r(tectonic) r(coast, quiet)", "");
    }
    fn row(&self, name: &str, h: &[f64]) {
        let g = self.g;
        let mut v: Vec<(f64, f64)> = (0..g.n).filter(|&i| self.land[i]).map(|i| (h[i], g.weight[i] as f64)).collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total: f64 = v.iter().map(|x| x.1).sum();
        let mean = v.iter().map(|x| x.0 * x.1).sum::<f64>() / total;
        let mut acc = 0.0;
        let median = v.iter().find(|x| { acc += x.1; acc >= 0.5 * total }).unwrap().0;
        let above = |t: f64| 100.0 * v.iter().filter(|x| x.0 > t).map(|x| x.1).sum::<f64>() / total;
        let relief = relief(g, h);
        let surface = Surface { h: h.to_vec(), skip: vec![false; g.n] };
        let (plains, plateau, parallel, veins) = audit_scores(g, &surface);
        let high = high_plateaus(g, &surface);
        let by: Vec<String> = (0..4)
            .map(|c| {
                let (mut w, mut sh, mut sr) = (0.0, 0.0, 0.0);
                for i in (0..g.n).filter(|&i| self.cl.of[i] == Some(c)) {
                    let a = g.weight[i] as f64;
                    (w, sh, sr) = (w + a, sh + a * h[i], sr + a * relief[i]);
                }
                format!("{:5.0}/{:<5.0}", sh / w, sr / w)
            })
            .collect();
        println!(
            "{name:<26} {mean:4.0} {median:5.0} {:5.1} {:5.1} {:5.1} {:6.0} | {} | {plains:4.1} {plateau:4.1} {high:4.1} {parallel:.2} {veins:.3} | {:.2} {:.2}",
            above(1000.0), above(2000.0), above(4000.0), v.last().unwrap().0, by.join(" "),
            correlation(g, h, self.tectonic, |i| self.land[i]),
            correlation(g, h, self.coast_m, |i| self.cl.of[i] == Some(3)),
        );
    }
}

/// The colours of the app's elevation layer (`rg_pipeline::palette::elevation`, private there).
fn colour(h: f64) -> [f64; 3] {
    const STOPS: [(f64, [f64; 3]); 13] = [
        (-9000.0, [8., 20., 52.]), (-5000.0, [18., 46., 96.]), (-3000.0, [30., 74., 132.]), (-1000.0, [52., 112., 170.]),
        (-150.0, [96., 158., 204.]), (-1.0, [150., 196., 226.]), (0.0, [92., 140., 84.]), (300.0, [138., 170., 100.]),
        (800.0, [200., 196., 128.]), (1600.0, [190., 150., 98.]), (2800.0, [150., 108., 80.]), (4200.0, [170., 160., 156.]),
        (5500.0, [245., 245., 250.]),
    ];
    let k = STOPS.iter().position(|s| h < s.0).unwrap_or(STOPS.len() - 1).max(1);
    let (a, b) = (STOPS[k - 1], STOPS[k]);
    let t = ((h - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
    std::array::from_fn(|c| a.1[c] + (b.1[c] - a.1[c]) * t)
}

/// One shaded panel. `dir(x, y)` gives the direction of a pixel; light comes from the top
/// left, 45° up, and heights are exaggerated `exag` times.
fn panel(s: &TerrainSampler, w: usize, h: usize, px_m: impl Fn(usize) -> (f64, f64), exag: f64, dir: impl Fn(f64, f64) -> DVec3) -> Vec<[u8; 3]> {
    let z: Vec<f64> = (0..w * h).map(|k| s.macro_height(dir((k % w) as f64 + 0.5, (k / w) as f64 + 0.5))).collect();
    let light = DVec3::new(-0.5, 0.5, std::f64::consts::FRAC_1_SQRT_2);
    (0..w * h)
        .map(|k| {
            let (x, y) = (k % w, k / w);
            let at = |x: usize, y: usize| if z[k] > 0.0 { z[y * w + x].max(0.0) } else { z[y * w + x] };
            let (x0, x1, y0, y1) = (x.saturating_sub(1), (x + 1).min(w - 1), y.saturating_sub(1), (y + 1).min(h - 1));
            let (dx, dy) = px_m(y);
            let gx = (at(x1, y) - at(x0, y)) / ((x1 - x0) as f64 * dx);
            let gy = (at(x, y0) - at(x, y1)) / ((y1 - y0) as f64 * dy);
            let ex = if z[k] > 0.0 { exag } else { exag * 0.15 };
            let shade = DVec3::new(-gx * ex, -gy * ex, 1.0).normalize().dot(light).max(0.0) / light.z;
            let c = colour(z[k]);
            std::array::from_fn(|i| (c[i] * (0.25 + 0.75 * shade.min(1.35))).clamp(0.0, 255.0) as u8)
        })
        .collect()
}

/// Panels next to each other (`beside`) or on top of each other, with a white gap.
fn save(path: &Path, w: usize, h: usize, panels: &[Vec<[u8; 3]>], beside: bool) {
    const GAP: usize = 8;
    let n = panels.len();
    let (tw, th) = if beside { (n * w + (n - 1) * GAP, h) } else { (w, n * h + (n - 1) * GAP) };
    let mut out = vec![255u8; tw * th * 3];
    for (p, img) in panels.iter().enumerate() {
        let (ox, oy) = if beside { (p * (w + GAP), 0) } else { (0, p * (h + GAP)) };
        for (k, c) in img.iter().enumerate() {
            let at = ((oy + k / w) * tw + ox + k % w) * 3;
            out[at..at + 3].copy_from_slice(c);
        }
    }
    let mut enc = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(path).unwrap()), tw as u32, th as u32);
    enc.set_color(png::ColorType::Rgb);
    enc.set_compression(png::Compression::High);
    enc.write_header().unwrap().write_image_data(&out).unwrap();
}

const CLOSE_PX: usize = 520;

/// A square 1800 km wide, north up, centred on `up`.
fn close_up(s: &TerrainSampler, up: DVec3) -> Vec<[u8; 3]> {
    let half = 900_000.0;
    let (east, north) = rg_terrain::gradient::east_north(up);
    let m = 2.0 * half / CLOSE_PX as f64;
    panel(s, CLOSE_PX, CLOSE_PX, |_| (m, m), 14.0, |x, y| {
        let (e, n) = ((x * m - half) / 6_371_000.0, (half - y * m) / 6_371_000.0);
        let ang = (e * e + n * n).sqrt();
        if ang < 1e-9 { up } else { up * ang.cos() + (east * e + north * n) / ang * ang.sin() }
    })
}

/// Earth at our cell size: the audit's scores, boxes on young and old belts, three close-ups.
fn earth(g: &Grid, path: &str, dir: &Path, sampler: &dyn Fn(&[f64]) -> TerrainSampler) {
    let e = earth_cells(g, &read_earth(path), true);
    let (plains, plateau, parallel, veins) = audit_scores(g, &e);
    println!("Earth: plains {plains:.1}% plateau {plateau:.1}% high {:.1}% parallel {parallel:.2} veins {veins:.3}", high_plateaus(g, &e));
    let rel = relief(g, &e.h);
    // Rough boxes (south, north, west, east) drawn by hand around well-known belts.
    let boxes = [
        ("young: Himalaya and Tibet", 27.0, 36.0, 78.0, 98.0),
        ("young: central Andes", -28.0, -10.0, -76.0, -64.0),
        ("young: Alps", 44.5, 47.5, 6.0, 14.0),
        ("old: Urals", 52.0, 66.0, 56.0, 61.0),
        ("old: Scandinavia", 60.0, 68.0, 6.0, 17.0),
        ("old: Appalachians", 35.0, 41.0, -84.0, -77.0),
        ("quiet: East European plain", 50.0, 60.0, 28.0, 50.0),
    ];
    for (name, s, n, w, e_) in boxes {
        let (mut a, mut h, mut r) = (0.0, 0.0, 0.0);
        for i in (0..g.n).filter(|&i| e.h[i] > 0.0) {
            let (lat, lon) = (g.dir[i].z.asin().to_degrees(), g.dir[i].y.atan2(g.dir[i].x).to_degrees());
            if lat > s && lat < n && lon > w && lon < e_ {
                let c = g.weight[i] as f64;
                (a, h, r) = (a + c, h + c * e.h[i], r + c * rel[i]);
            }
        }
        println!("    {name}: mean height {:.0} m, relief {:.0} m", h / a, r / a);
    }
    let s = sampler(&e.h);
    let at = |lat: f64, lon: f64| {
        let (la, lo) = (lat.to_radians(), lon.to_radians());
        DVec3::new(la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin())
    };
    let panels = [(-19.0, -66.0), (60.0, 59.0), (37.0, -110.0)].map(|(la, lo)| close_up(&s, at(la, lo)));
    save(&dir.join("earth-closeups.png"), CLOSE_PX, CLOSE_PX, &panels, true);
}

/// The place with the most of one kind of land within 400 km (and least active belt, unless
/// that is what we look for).
fn best_spot(g: &Grid, cl: &Classes, kind: usize, extra: impl Fn(usize) -> f64) -> usize {
    let near = (400.0f64 / 6371.0).cos();
    let members: Vec<(DVec3, f64)> = (0..g.n)
        .filter_map(|a| match cl.of[a] {
            Some(c) if c == kind => Some((g.dir[a], extra(a))),
            Some(0) => Some((g.dir[a], -1.0)),
            _ => None,
        })
        .collect();
    let score = |c: usize| members.iter().filter(|m| m.0.dot(g.dir[c]) > near).map(|m| m.1).sum::<f64>();
    (0..g.n).step_by(37).filter(|&a| cl.of[a] == Some(kind)).map(|a| (a, score(a))).max_by(|x, y| x.1.total_cmp(&y.1)).map_or(0, |x| x.0)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let seed: u64 = a[0].parse().unwrap();
    let dir = Path::new(&a[1]);
    let (ks, rebounds) = (list(a.get(2), AgeParams::default().k), list(a.get(3), AgeParams::default().rebound));
    let w = existing(seed, 30.0, dir);
    let brief = existing(seed, 1.0, dir);
    let radius = w.params.tectonics.radius_m;
    let (snap, pm, _) = rg_tectonics::generate_with_model(&w.params.tectonics);
    let g = Grid::new(w.params.tectonics.res);
    let at_nodes = |f: &CubeField<f32>| (0..g.n).map(|i| f.data[g.node_sample[i] as usize] as f64).collect::<Vec<f64>>();
    let (tectonic, now) = (at_nodes(&snap.height_m), at_nodes(&w.tectonics.height_m));
    let land: Vec<bool> = tectonic.iter().map(|&h| h > 0.0).collect();
    let ocean: Vec<bool> = land.iter().map(|l| !l).collect();
    let cont: Vec<bool> = (0..g.n).map(|i| snap.crust.data[g.node_sample[i] as usize] == 1).collect();
    let coast: Vec<u32> = (0..g.n as u32).filter(|&i| ocean[i as usize] && g.neighbors(i as usize).iter().any(|&j| land[j as usize])).collect();
    let coast_m: Vec<f64> = g.nearest_source(&coast, std::f32::consts::PI).dist_rad.iter().map(|&d| d as f64 * radius).collect();
    // Runoff from today's finished climate, relative to the land mean, clamped as in the solver.
    // RAISED=1: the climate of the raised land before erosion, as the pipeline's first climate
    // pass has it. Its high ground makes its own rain shadow.
    let wb = if env("RAISED").is_some() {
        let mut raised = existing(seed, 30.0, dir);
        raised.tectonics.height_m = snap.height_m.clone();
        let planet = raised.params.planet;
        rg_pipeline::rerun_climate(&mut raised, &planet);
        rg_pipeline::water_balance(&planet, &raised.climate, &raised.tectonics.height_m)
    } else {
        rg_pipeline::water_balance(&w.params.planet, &w.climate, &w.tectonics.height_m)
    };
    let runoff: Vec<f64> = g.dir.iter().map(|&d| (wb.runoff_mm.sample(d) as f64 / wb.mean_land_runoff_mm.max(1.0)).clamp(env("MIN_RUNOFF").unwrap_or(0.02), 6.0)).collect();
    // Stand-in for the rain shadow a high plateau makes for itself (the climate here is that of
    // today's land, which has none): SHADOW=x caps the runoff inside high ground at x.
    let runoff: Vec<f64> = match env("SHADOW") {
        None => runoff,
        Some(x) => {
            let high: Vec<bool> = tectonic.iter().map(|&h| h > 2000.0).collect();
            (0..g.n).map(|i| if high[i] && g.neighbors(i).iter().all(|&j| high[j as usize]) { runoff[i].min(x) } else { runoff[i] }).collect()
        }
    };
    let net_evap: Vec<f64> = g.dir.iter().map(|&d| (wb.pet_mm.sample(d) - wb.precip_mm.sample(d)) as f64 / wb.mean_land_runoff_mm.max(1.0)).collect();
    let ep = rg_erosion::ErosionParams { seed, ..Default::default() };
    println!("seed {seed}, sea level offset {:.0} m", snap.sea_level_offset_m);

    let base = AgeParams {
        old_belt_m: env("OLD_M").unwrap_or(AgeParams::default().old_belt_m),
        background_mm_yr: env("BACKGROUND").unwrap_or(0.0),
        iterations: env("ROUNDS").map_or(AgeParams::default().iterations, |v| v as u32),
        flat_collisions: env("FLAT").is_some(),
        craton_k: env("CRATON_K").unwrap_or(AgeParams::default().craton_k),
        crust_limit_m: env("LIMIT_M").unwrap_or(AgeParams::default().crust_limit_m),
        cell_mean: env("BEDS").is_none(),
        table_m: env("TABLE_M").unwrap_or(AgeParams::default().table_m),
        table_oldest_myr: env("TABLE_AGE").unwrap_or(AgeParams::default().table_oldest_myr),
        closed_above_m: env("CLOSED").unwrap_or(AgeParams::default().closed_above_m),
        closed_lake_share: env("LAKE_SHARE").unwrap_or(AgeParams::default().closed_lake_share),
        closed_relief: env("KEEP_RELIEF").unwrap_or(AgeParams::default().closed_relief),
        closed_basins: env("KEEP_BASINS").unwrap_or(AgeParams::default().closed_basins),
        flexure_km: env("FLEX_KM").unwrap_or(AgeParams::default().flexure_km),
        ..Default::default()
    };
    let t0 = Instant::now();
    let (hist, pv) = history(&w.params.tectonics, &g, &snap, &pm, &ocean, &base);
    println!("history {:.1} s", t0.elapsed().as_secs_f64());
    let cl = classes(&g, &land, &cont, &pv);
    let count = |c| cl.of.iter().filter(|&&x| x == Some(c)).count();
    println!("nodes: {}", (0..4).map(|c| format!("{} {}", cl.names[c], count(c))).collect::<Vec<_>>().join(", "));
    let spots = [
        ("young", best_spot(&g, &cl, 0, |i| if pv.young_start[i] < 30.0 { 1.0 } else { 0.2 })),
        ("old", best_spot(&g, &cl, 1, |_| 1.0)),
        ("table", best_spot(&g, &cl, 2, |i| if pv.table_start[i] < 30.0 { 1.0 } else { 0.2 })),
    ];
    for (name, s) in spots {
        let d = g.dir[s];
        println!(
            "{name}: lat {:.1} lon {:.1}, young {:.0} m since {:.0} Myr, old {:.2} ended {:.0} Myr, table {:.2} since {:.0} Myr",
            d.z.asin().to_degrees(), d.y.atan2(d.x).to_degrees(), pv.young_m[s], pv.young_start[s], pv.old[s], pv.old_end[s], pv.table[s], pv.table_start[s]
        );
    }
    let dry = |c: usize, t: f64| 100.0 * (0..g.n).filter(|&i| cl.of[i] == Some(c) && runoff[i] <= t).count() as f64 / count(c).max(1) as f64;
    println!("share of nodes with runoff under 2% / 10% of the land mean: {}", (0..4).map(|c| format!("{} {:.0}/{:.0}%", cl.names[c], dry(c, 0.02), dry(c, 0.1))).collect::<Vec<_>>().join(", "));
    let sc = Scene { g: &g, land: &land, coast_m: &coast_m, tectonic: &tectonic, cl: &cl };
    Scene::header();
    sc.row("tectonic start (today)", &tectonic);
    sc.row("today (30 Myr)", &now);
    let short = at_nodes(&brief.tectonics.height_m);
    sc.row("short (1 Myr)", &short);
    let sampler = |h: &[f64]| {
        let mut f = CubeField::<f32>::new(g.res);
        for (s, &node) in f.data.iter_mut().zip(&g.sample_node) {
            *s = h[node as usize] as f32;
        }
        TerrainSampler::new(Arc::new(f), radius)
    };
    let (left, middle) = (sampler(&now), sampler(&short));
    if let Ok(path) = std::env::var("EARTH") {
        earth(&g, &path, dir, &sampler);
    }
    if env("GATE").is_some() {
        // Migration step 1: today's own uplift as one constant epoch, today's K, none of the
        // new physics. Rivers and heights should then come out like today's.
        let u: Vec<f32> = at_nodes(w.hydrology.as_ref().unwrap().uplift_mm_yr.as_ref().unwrap()).iter().map(|u| (u * 1e-3) as f32).collect();
        let constant = History { edges_yr: vec![0.0, 30.0e6], uplift: vec![u], start_m: tectonic.iter().map(|h| h.max(0.0)).collect(), softness: vec![1.0; g.n] };
        let p = AgeParams { k: ep.k, rebound: 0.0, crust_limit_m: 0.0, cell_mean: false, ..base.clone() };
        let r = solve_history(&g, radius, &tectonic, &ocean, &constant, Some(&runoff), Some(&net_evap), &ep, &p, &|_, _| true).unwrap();
        let mean = |h: &[f64]| (0..g.n).filter(|&i| land[i]).map(|i| h[i] * g.weight[i] as f64).sum::<f64>();
        let f = mean(&now) / mean(&r.height_m);
        let h: Vec<f64> = (0..g.n).map(|i| if land[i] { r.height_m[i] * f } else { now[i] }).collect();
        sc.row("gate: today's uplift", &h);
        println!("    scaled x{f:.2} to today's mean; r with today {:.2}", correlation(&g, &h, &now, |i| land[i]));
    }
    for &rebound in &rebounds {
        for &k in &ks {
            let p = AgeParams { k, rebound, ..base.clone() };
            let t = Instant::now();
            let r = solve_history(&g, radius, &tectonic, &ocean, &hist, Some(&runoff), Some(&net_evap), &ep, &p, &|_, _| true).unwrap();
            let secs = t.elapsed().as_secs_f64();
            let h: Vec<f64> = (0..g.n).map(|i| if land[i] { r.height_m[i] } else { now[i] }).collect();
            sc.row(&format!("ages K {k:.1e} rebound {rebound:.2}"), &h);
            let mut tau: Vec<f64> = (0..g.n).filter(|&i| land[i]).map(|i| r.response_myr[i]).collect();
            tau.sort_by(f64::total_cmp);
            let plain = 100.0 * (0..g.n).filter(|&i| r.plain[i]).count() as f64 / tau.len() as f64;
            let ch = |i: usize| r.change_m.get(i).copied().unwrap_or(f64::NAN);
            println!("    {secs:.1} s; response time p50 {:.0} p95 {:.0} Myr; held plains {plain:.1}%; change per round 5/10/last: {:.0}/{:.0}/{:.0} m", tau[tau.len() / 2], tau[tau.len() * 95 / 100], ch(4), ch(9), ch(r.change_m.len() - 1));
            let inland: Vec<usize> = (0..g.n).filter(|&i| r.closed[i]).collect();
            println!("    closed provinces: {:.1}% of land, mean height {:.0} m", 100.0 * inland.len() as f64 / tau.len() as f64, inland.iter().map(|&i| h[i]).sum::<f64>() / inland.len().max(1) as f64);
            // The step at a closed province's edge, and the relief inside it (highest minus lowest
            // of a cell and its neighbours' neighbours, ~150 km). Tibet: 500-1500 m inside.
            let rim: Vec<f64> = inland.iter().flat_map(|&i| g.neighbors(i).iter().filter(|&&j| !r.closed[j as usize]).map(|&j| h[i] - h[j as usize]).collect::<Vec<_>>()).collect();
            let deep: Vec<f64> = inland
                .iter()
                .filter_map(|&i| {
                    let near: Vec<usize> = g.neighbors(i).iter().flat_map(|&j| g.neighbors(j as usize)).map(|&j| j as usize).collect();
                    let (lo, hi) = near.iter().fold((f64::MAX, f64::MIN), |(lo, hi), &j| (lo.min(h[j]), hi.max(h[j])));
                    near.iter().all(|&j| r.closed[j]).then_some(hi - lo)
                })
                .collect();
            let mid = |v: &[f64]| {
                let mut v = v.to_vec();
                v.sort_by(f64::total_cmp);
                (v.get(v.len() / 2).copied().unwrap_or(0.0), v.get(v.len() * 9 / 10).copied().unwrap_or(0.0))
            };
            println!("    step down at their edge, median/p90: {:.0?} m; relief inside: {:.0?} m", mid(&rim), mid(&deep));
            if let Some(&c) = inland.iter().max_by(|&&a, &&b| h[a].total_cmp(&h[b])).filter(|_| env("PROFILE").is_some()) {
                // North-south and east-west lines through the highest closed cell, 30 km steps.
                let (d, east) = (g.dir[c], DVec3::Z.cross(g.dir[c]).normalize());
                for t in [east, d.cross(east)] {
                    let line: Vec<String> = (-20..=20).map(|k| { let i = g.nearest_node((d + t * (k as f64 * 30_000.0 / radius)).normalize()); format!("{:.0}{}", h[i], if r.closed[i] { "*" } else { "" }) }).collect();
                    println!("    {}", line.join(" "));
                    let line: Vec<String> = (-20..=20).map(|k| { let i = g.nearest_node((d + t * (k as f64 * 30_000.0 / radius)).normalize()); format!("{:.0}/{:.2}", pv.young_m[i], runoff[i]) }).collect();
                    println!("      uplift/runoff {}", line.join(" "));
                }
            }
            if env("PNG").is_none() {
                continue;
            }
            let right = sampler(&h);
            let tag = format!("s{seed}-k{k:.1e}-r{:.0}", rebound * 100.0);
            // Whole globe, plate carrée: today, short, ages from the top.
            let (gw, gh) = (1200usize, 600usize);
            let cell = std::f64::consts::TAU * radius / gw as f64;
            let globe = |s: &TerrainSampler| {
                panel(s, gw, gh, |y| (cell * (std::f64::consts::PI * ((y as f64 + 0.5) / gh as f64 - 0.5)).cos().max(0.2), cell), 25.0, |x, y| {
                    let (lon, lat) = ((x / gw as f64 - 0.5) * std::f64::consts::TAU, (0.5 - y / gh as f64) * std::f64::consts::PI);
                    DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
                })
            };
            save(&dir.join(format!("{tag}-globe.png")), gw, gh, &[globe(&left), globe(&middle), globe(&right)], false);
            for (name, s) in spots {
                let panels = [&left, &middle, &right].map(|t| close_up(t, g.dir[s]));
                save(&dir.join(format!("{tag}-{name}.png")), CLOSE_PX, CLOSE_PX, &panels, true);
            }
        }
    }
}
