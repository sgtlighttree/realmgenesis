//! Three measures from the foundations audit, **copied** from `probe_ablation.rs` (its functions
//! are private to that example) so `proto_ages` scores land exactly as the audit did: plateau
//! share, parallel ranges ("fabric") and veins, plus Earth averaged onto our nodes.
#![allow(dead_code)]
use rg_geo::DetMath;
use glam::DVec3;
use rg_geo::CubeField;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

const EW: usize = 3600;
const EH: usize = 1800;

pub struct Surface {
    pub h: Vec<f64>,
    /// Nodes to leave out of the scores (Earth's ice sheets).
    pub skip: Vec<bool>,
}

/// Highest minus lowest land in the 5×5 window (about 150 km across).
pub fn relief(grid: &Grid, h: &[f64]) -> Vec<f64> {
    par_map(grid.n, |i| {
        if h[i] <= 0.0 {
            return 0.0;
        }
        let (mut lo, mut hi) = (h[i], h[i]);
        for &j in grid.neighbors(i) {
            for &k in grid.neighbors(j as usize) {
                let v = h[k as usize];
                if v > 0.0 {
                    (lo, hi) = (lo.min(v), hi.max(v));
                }
            }
        }
        hi - lo
    })
}

/// (plains %, plateaus %, parallel ranges, veins)
pub fn audit_scores(grid: &Grid, s: &Surface) -> (f64, f64, f64, f64) {
    let h = &s.h;
    let land: Vec<usize> = (0..grid.n).filter(|&i| h[i] > 0.0 && !s.skip[i]).collect();
    let wsum: f64 = land.iter().map(|&i| grid.weight[i] as f64).sum();
    let share = |f: &dyn Fn(usize) -> bool| 100.0 * land.iter().filter(|&&i| f(i)).map(|&i| grid.weight[i] as f64).sum::<f64>() / wsum;
    let relief = relief(grid, h);
    let v: Vec<f64> = par_map(grid.n, |i| {
        let nb = grid.neighbors(i);
        if nb.iter().any(|&j| h[j as usize] <= 0.0) {
            return f64::NAN; // the coast itself would count as a step
        }
        (h[i] - nb.iter().map(|&j| h[j as usize]).sum::<f64>() / nb.len() as f64).abs() / relief[i].max(1.0)
    });
    let mut v: Vec<f64> = land.iter().map(|&i| v[i]).filter(|x| x.is_finite()).collect();
    v.sort_by(f64::total_cmp);
    (share(&|i| relief[i] < 100.0), share(&|i| h[i] > 1000.0 && relief[i] < 400.0), fabric(grid, h, &s.skip, &relief), v[v.len() / 2])
}

/// High plateaus, % of land: above 2000 m with under 800 m of relief. Earth: ~1.2%, mostly
/// Tibet (the audit's plateau score, above 1000 m and under 400 m, is mostly Africa).
pub fn high_plateaus(grid: &Grid, s: &Surface) -> f64 {
    let relief = relief(grid, &s.h);
    let (mut high, mut all) = (0.0, 0.0);
    for i in (0..grid.n).filter(|&i| s.h[i] > 0.0 && !s.skip[i]) {
        let w = grid.weight[i] as f64;
        all += w;
        high += if s.h[i] > 2000.0 && relief[i] < 800.0 { w } else { 0.0 };
    }
    100.0 * high / all
}

/// How parallel the relief is in rugged land: mean structure-tensor coherence within ~200 km
/// (0 = no preferred direction, 1 = one direction). Fold belts and long ranges score high.
fn fabric(grid: &Grid, h: &[f64], skip: &[bool], relief: &[f64]) -> f64 {
    let res = grid.res as i64;
    let probe = CubeField::<u8>::new(grid.res);
    let node = |f: rg_geo::CubeFace, i: i64, j: i64| grid.sample_node[probe.index(f, i as u32, j as u32)] as usize;
    let (mut sum, mut n) = (0.0, 0.0);
    for a in (0..grid.n).step_by(7).filter(|&a| relief[a] > 800.0 && !skip[a]) {
        let (f, i, j) = grid.node_face_ij(a);
        let (i, j) = (i as i64, j as i64);
        if i < 5 || j < 5 || i > res - 5 || j > res - 5 {
            continue;
        }
        let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
        for dj in -3..=3i64 {
            for di in -3..=3i64 {
                let g = |x: i64, y: i64| h[node(f, i + di + x, j + dj + y)].max(0.0);
                // Sobel gradient: smooths one-cell noise across the slope.
                let gx = g(1, 0) - g(-1, 0) + 0.5 * (g(1, 1) - g(-1, 1) + g(1, -1) - g(-1, -1));
                let gy = g(0, 1) - g(0, -1) + 0.5 * (g(1, 1) - g(1, -1) + g(-1, 1) - g(-1, -1));
                xx += gx * gx;
                yy += gy * gy;
                xy += gx * gy;
            }
        }
        if xx + yy > 0.0 {
            sum += ((xx - yy).powi_det(2) + 4.0 * xy * xy).sqrt() / (xx + yy);
            n += 1.0;
        }
    }
    sum / f64::max(n, 1.0)
}

pub fn read_earth(path: &str) -> Vec<f32> {
    let b = std::fs::read(path).expect("earth.f32");
    assert_eq!(b.len(), EW * EH * 4, "expected 3600 x 1800 f32");
    b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect()
}

/// Earth on our nodes: the mean of every 0.1° pixel nearest to each node, or one pixel.
pub fn earth_cells(grid: &Grid, e: &[f32], mean: bool) -> Surface {
    let (mut s, mut w) = (vec![0.0f64; grid.n], vec![0.0f64; grid.n]);
    if mean {
        for r in 0..EH {
            let lat = (90.0 - (r as f64 + 0.5) * 0.1).to_radians();
            for c in 0..EW {
                let lon = (-180.0 + (c as f64 + 0.5) * 0.1).to_radians();
                let i = grid.nearest_node(DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det()));
                s[i] += e[r * EW + c] as f64 * lat.cos_det();
                w[i] += lat.cos_det();
            }
        }
    }
    let ll = |i: usize| (grid.dir[i].z.asin_det().to_degrees(), grid.dir[i].y.atan2_det(grid.dir[i].x).to_degrees());
    let pixel = |i: usize| {
        let (lat, lon) = ll(i);
        let r = ((90.0 - lat) * 10.0).floor().clamp(0.0, EH as f64 - 1.0) as usize;
        let c = ((lon + 180.0) * 10.0).floor().rem_euclid(EW as f64) as usize;
        e[r * EW + c] as f64
    };
    let h = (0..grid.n).map(|i| if w[i] > 0.0 { s[i] / w[i] } else { pixel(i) }).collect();
    // Ice sheets: Antarctica, and Greenland as a rough outline that spares Iceland and Ellesmere.
    let skip = (0..grid.n)
        .map(|i| {
            let (la, lo) = ll(i);
            la < -60.0 || (la > 59.5 && lo > -57.0 && lo < -17.0 && !(la < 67.0 && lo > -26.0)) || (la > 75.0 && lo > -68.0 && lo < -11.0)
        })
        .collect();
    Surface { h, skip }
}
