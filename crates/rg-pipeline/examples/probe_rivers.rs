//! Numbers on the drawn river network (s08b: "too wide, too many" on imported maps):
//! `cargo run -p rg-pipeline --release --example probe_rivers -- <seed>`
//! Same `RG_*` env overrides as the other probes (`RG_MASK…` for an import).
//!
//! Prints the density (segments and length per 10⁶ km² of land), the width the pre-s08b
//! drawing gave them on the ground, how much of the length runs on flat ground (a drop under
//! 1 m per segment: filled depressions and drawn plains) or beside the coast, and how many
//! rivers are short stubs.
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use glam::DVec3;
use std::collections::HashMap;

fn key(d: DVec3) -> (i64, i64, i64) {
    ((d.x * 1e6).round() as i64, (d.y * 1e6).round() as i64, (d.z * 1e6).round() as i64)
}

fn main() {
    let seed: u64 = std::env::args().nth(1).and_then(|a| a.parse().ok()).unwrap_or(1);
    let w = common::world(seed);
    let r_km = w.params.tectonics.radius_m / 1000.0;
    let hm = &w.tectonics.height_m;
    let hy = w.hydrology.as_ref().expect("erosion on");
    let land_frac = hm.data.iter().filter(|&&h| h > 0.0).count() as f64 / hm.data.len() as f64;
    let land_mkm2 = land_frac * 4.0 * std::f64::consts::PI * r_km * r_km / 1.0e6;
    let cell_km = hy.drainage_km2.spacing_rad() * r_km;
    let rivers = &hy.rivers;
    let len_km = |s: &rg_erosion::RiverSegment| s.from.angle_between(s.to) * r_km;
    let total: f64 = rivers.iter().map(len_km).sum();

    // Width on the ground as rivers were drawn before s08b (px of a 2048-wide world image);
    // since then the renderer draws them about 1.2 px wide on screen at any zoom.
    let km_per_px = 2.0 * std::f64::consts::PI * r_km / 2048.0;
    let width_km = |a: f32| ((a as f64 / 2.0e4).sqrt() * 0.45).clamp(0.5, 2.6) * km_per_px;
    let mut widths: Vec<f64> = rivers.iter().map(|s| width_km(s.area_km2)).collect();
    widths.sort_by(f64::total_cmp);
    let pct = |v: &[f64], p: f64| if v.is_empty() { 0.0 } else { v[((v.len() - 1) as f64 * p) as usize] };

    // Flat: the routed surface drops under 1 m along the segment. Coast: sea within 1.5 cells
    // of the segment's upstream end (but not its own mouth).
    let (mut flat, mut coastal) = (0.0, 0.0);
    for s in rivers {
        let l = len_km(s);
        if hm.sample_drained(s.from) - hm.sample_drained(s.to) < 1.0 {
            flat += l;
        }
        let mouth = hm.sample(s.to) <= 0.0;
        let east = DVec3::Z.cross(s.from).normalize_or_zero();
        let north = s.from.cross(east);
        let ring = (0..8).any(|k| {
            let a = k as f64 * std::f64::consts::FRAC_PI_4;
            let d = (s.from + (east * a.cos_det() + north * a.sin_det()) * (1.5 * cell_km / r_km)).normalize();
            hm.sample(d) <= 0.0
        });
        if ring && !mouth {
            coastal += l;
        }
    }

    // Rivers as chains: a source is a segment nothing flows into. Its course is the run of
    // segments down to the sea or to a bigger river (the first node where another segment
    // with a larger area upstream joins is not tracked here: the course is to the mouth).
    let by_from: HashMap<_, usize> = rivers.iter().enumerate().map(|(i, s)| (key(s.from), i)).collect();
    let mut inflow = vec![0u32; rivers.len()];
    for s in rivers {
        if let Some(&j) = by_from.get(&key(s.to)) {
            inflow[j] += 1;
        }
    }
    let sources: Vec<usize> = (0..rivers.len()).filter(|&i| inflow[i] == 0).collect();
    // Tributary length: from a source down to the first confluence (a node with 2+ inflows).
    let mut trib: Vec<f64> = sources
        .iter()
        .map(|&i| {
            let (mut k, mut n) = (i, 1.0);
            while let Some(&j) = by_from.get(&key(rivers[k].to)) {
                if inflow[j] > 1 {
                    break;
                }
                k = j;
                n += 1.0;
            }
            n
        })
        .collect();
    trib.sort_by(f64::total_cmp);
    let stubs = trib.iter().filter(|&&n| n <= 2.0).count();

    // s09: where rivers end, how long they run, and how much land is lake.
    let lake = &hy.lake_depth_m;
    let lake_frac = lake.iter_samples().filter(|&(k, _, _, _, d)| lake.data[k] > 2.0 && hm.sample(d) > 0.0).count() as f64 / lake.data.len() as f64;
    let (mut end_sea, mut end_lake, mut end_dry) = (0, 0, 0);
    let mut len_in_lake = 0.0;
    for s in rivers {
        if lake.sample(s.from) > 2.0 {
            len_in_lake += len_km(s);
        }
        if !by_from.contains_key(&key(s.to)) {
            if hm.sample(s.to) <= 0.0 {
                end_sea += 1;
            } else if lake.sample(s.to) > 2.0 || lake.sample(s.from) > 2.0 {
                end_lake += 1;
            } else {
                end_dry += 1;
            }
        }
    }
    // Course length from each source to where its water leaves the drawn network.
    let mut courses: Vec<f64> = sources
        .iter()
        .map(|&i| {
            let (mut k, mut l) = (i, len_km(&rivers[i]));
            while let Some(&j) = by_from.get(&key(rivers[k].to)) {
                k = j;
                l += len_km(&rivers[k]);
            }
            l
        })
        .collect();
    courses.sort_by(f64::total_cmp);
    println!("lakes: {:.2}% of the globe's nodes are lake on land ({:.1}% of land); river length under lakes {:.0}%", lake_frac * 100.0, lake_frac / land_frac.max(1e-9) * 100.0, 100.0 * len_in_lake / total.max(1.0));
    println!("river ends: sea {end_sea}, lake {end_lake}, on dry land {end_dry}");
    // s10: does the water run downhill on the *stored* surface (heights + lake depth)?
    let surface = |d: glam::DVec3| (hm.sample(d) + hy.lake_depth_m.sample(d)) as f64;
    let mut rises: Vec<f64> = rivers.iter().filter(|s| hm.sample(s.to) > 0.0).map(|s| surface(s.to) - surface(s.from)).collect();
    rises.sort_by(f64::total_cmp);
    let over = |m: f64| rises.iter().filter(|&&r| r > m).count();
    println!("uphill steps on the stored surface: {} over 1 m, {} over 40 m, {} over 100 m of {}; worst {:.0} m", over(1.0), over(40.0), over(100.0), rises.len(), rises.last().copied().unwrap_or(0.0));
    // s10: a lake can't stand above the lowest way out of its hollow (fixed 2026-12-23;
    // before that `lakes::compute` lost outlets when it merged basins).
    {
        let grid = rg_tectonics::grid::Grid::new(hm.res);
        let at = |i: usize| grid.node_sample[i] as usize;
        let mut filled: Vec<f64> = (0..grid.n).map(|i| hm.data[at(i)] as f64).collect();
        let ocean: Vec<bool> = filled.iter().map(|&h| h <= 0.0).collect();
        rg_erosion::priority_flood_fill(&grid, &mut filled, &ocean);
        let over: Vec<f64> = (0..grid.n)
            .filter(|&i| hy.lake_depth_m.data[at(i)] > 0.0)
            .map(|i| (hm.data[at(i)] + hy.lake_depth_m.data[at(i)]) as f64 - filled[i])
            .collect();
        let high = over.iter().filter(|&&o| o > 1.0).count();
        println!("lake nodes above their spill point: {high} of {} (worst {:.0} m)", over.len(), over.iter().copied().fold(0.0, f64::max));
    }
    // s10: the shape of the courses. Straight = part of a run of 8+ steps in one lattice
    // direction; zigzag = a turn of 85° or more from one step to the next.
    let dir_of = |s: &rg_erosion::RiverSegment| (s.to - s.from).normalize();
    let same = |i: usize, j: usize| dir_of(&rivers[i]).dot(dir_of(&rivers[j])) > 0.9995;
    let (mut straight, mut longest, mut turns, mut zigzag) = (0usize, 0usize, 0usize, 0usize);
    let mut fed_straight = vec![false; rivers.len()];
    let next: Vec<Option<usize>> = rivers.iter().map(|s| by_from.get(&key(s.to)).copied()).collect();
    for (i, n) in next.iter().enumerate() {
        if let Some(j) = *n {
            turns += 1;
            fed_straight[j] |= same(i, j);
            zigzag += (dir_of(&rivers[i]).dot(dir_of(&rivers[j])) < 85f64.to_radians().cos_det()) as usize;
        }
    }
    let mut in_run = vec![false; rivers.len()];
    for i in (0..rivers.len()).filter(|&i| !fed_straight[i]) {
        let mut run = vec![i];
        while let Some(j) = next[run[run.len() - 1]].filter(|&j| same(run[run.len() - 1], j)) {
            run.push(j);
        }
        longest = longest.max(run.len());
        if run.len() >= 8 {
            run.iter().for_each(|&k| in_run[k] = true);
        }
    }
    straight += in_run.iter().filter(|&&b| b).count();
    println!("shape: {:.1}% of steps in straight runs of 8+, longest run {longest}; {:.1}% of turns are zigzags (85°+)", 100.0 * straight as f64 / rivers.len().max(1) as f64, 100.0 * zigzag as f64 / turns.max(1) as f64);
    println!("source-to-end course km: median {:.0}, p90 {:.0}, max {:.0}; courses ≥ 1000 km: {}", pct(&courses, 0.5), pct(&courses, 0.9), pct(&courses, 1.0), courses.iter().filter(|&&l| l >= 1000.0).count());
    println!("seed {seed}: land {:.1}% = {land_mkm2:.1} Mkm², cell {cell_km:.1} km, threshold {:.0} km²", land_frac * 100.0, w.params.erosion.river_min_area_km2);
    println!("segments {} ({:.0} per Mkm² land), length {total:.0} km ({:.0} km per Mkm² land)", rivers.len(), rivers.len() as f64 / land_mkm2, total / land_mkm2);
    println!("pre-s08b drawn width on the ground: min {:.1} km, median {:.1} km, p90 {:.1} km, max {:.1} km", pct(&widths, 0.0), pct(&widths, 0.5), pct(&widths, 0.9), pct(&widths, 1.0));
    println!("length on flat ground (< 1 m drop per segment): {:.0}%", 100.0 * flat / total.max(1.0));
    println!("length beside the coast (sea within 1.5 cells, not the mouth): {:.0}%", 100.0 * coastal / total.max(1.0));
    println!("rivers (sources) {}, of which stubs (≤ 2 segments to a confluence) {} = {:.0}%; median course {:.0} segments", sources.len(), stubs, 100.0 * stubs as f64 / sources.len().max(1) as f64, pct(&trib, 0.5));
}
