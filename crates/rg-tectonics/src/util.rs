//! Small shared helpers: easing curves, noise wrappers and a bisection solver.

use crate::grid::Grid;
use rg_geo::{CubeFace, CubeField, DetMath};
use glam::DVec3;
use rg_noise::Fbm;

#[inline]
pub fn smoothstep(a: f64, b: f64, x: f64) -> f64 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// exp(-(x/w)^2): 1 at x = 0, ~0.37 at x = w. A smooth bell used for most profiles.
#[inline]
pub fn bell(x: f64, w: f64) -> f64 {
    let t = x / w;
    (-t * t).exp_det()
}

#[inline]
pub fn lerp(a: f64, b: f64, t: f64) -> f64 {
    a + (b - a) * t
}

/// Normalised fBm in about [-1, 1]. `freq` is in lattice cells per planet radius.
/// (`rg_noise` normalises by the amplitude sum, so the *effective* amplitude is much smaller
/// than the nominal one; callers scale by measured output.)
#[inline]
pub fn fbm(dir: DVec3, salt: u32, freq: f64, octaves: u32, gain: f64) -> f64 {
    Fbm { octaves, frequency: freq, lacunarity: 2.0, gain }.sample(dir, salt)
}

/// Ridged noise in [0, 1]: sharp crests where the underlying noise crosses zero.
#[inline]
pub fn ridged(dir: DVec3, salt: u32, freq: f64, octaves: u32, gain: f64) -> f64 {
    Fbm { octaves, frequency: freq, lacunarity: 2.0, gain }.ridged(dir, salt)
}

/// fBm mapped to roughly [0, 1] (clamped), handy as a multiplier.
#[inline]
pub fn fbm01(dir: DVec3, salt: u32, freq: f64, octaves: u32) -> f64 {
    (0.5 + 0.5 * 1.7 * fbm(dir, salt, freq, octaves, 0.5)).clamp(0.0, 1.0)
}

/// A smooth 3-vector displacement field (three independent noises).
pub fn warp3(dir: DVec3, salt: u32, freq: f64, octaves: u32) -> DVec3 {
    DVec3::new(
        fbm(dir, salt, freq, octaves, 0.5),
        fbm(dir + DVec3::new(31.7, -12.3, 7.1), salt.wrapping_add(101), freq, octaves, 0.5),
        fbm(dir + DVec3::new(-18.2, 22.9, 41.3), salt.wrapping_add(202), freq, octaves, 0.5),
    )
}

/// Find `t` such that the weighted share of `values > t` equals `target_above`, by bisection.
/// (Multiplicative steps oscillate on flat plateaus; bisection always converges. We return the
/// closest iterate.)
pub fn solve_threshold(values: &[f32], weights: &[f32], target_above: f64) -> f32 {
    let (mut lo, mut hi) = values
        .iter()
        .fold((f32::MAX, f32::MIN), |(l, h), &v| (l.min(v), h.max(v)));
    let mut best = (f64::MAX, lo);
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        let frac: f64 = values
            .iter()
            .zip(weights)
            .filter(|(v, _)| **v > mid)
            .map(|(_, w)| *w as f64)
            .sum();
        let err = (frac - target_above).abs();
        if err < best.0 {
            best = (err, mid);
        }
        if frac > target_above {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-4 {
            break;
        }
    }
    best.1
}

/// `(0..n).map(f).collect()`, spread over threads on native targets.
///
/// `f(i)` must depend only on `i` (and shared, read-only data). Then the result is exactly the
/// same Vec whatever the thread count, so generation stays deterministic. On wasm32 (no
/// threads in the web build) and for small `n` this is a plain sequential loop.
pub fn par_map<T, F>(n: usize, f: F) -> Vec<T>
where
    T: Send + Default + Clone,
    F: Fn(usize) -> T + Sync,
{
    // Work is handed out in small blocks (land and sea nodes cost different amounts, so a
    // fixed split per thread would leave some threads idle).
    let mut out = vec![T::default(); n];
    par_fill(&mut out, &f, 2048);
    out
}

/// [`par_map`] for a few items that each take long, such as whole lines.
pub fn par_map_heavy<T, F>(n: usize, f: F) -> Vec<T>
where
    T: Send + Default + Clone,
    F: Fn(usize) -> T + Sync,
{
    let mut out = vec![T::default(); n];
    par_fill(&mut out, &f, 1);
    out
}

#[cfg(target_arch = "wasm32")]
fn par_fill<T, F: Fn(usize) -> T>(out: &mut [T], f: &F, _block: usize) {
    for (i, o) in out.iter_mut().enumerate() {
        *o = f(i);
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn par_fill<T: Send, F: Fn(usize) -> T + Sync>(out: &mut [T], f: &F, block: usize) {
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(16);
    if threads == 1 || out.len() < 4 * block {
        for (i, o) in out.iter_mut().enumerate() {
            *o = f(i);
        }
        return;
    }
    let blocks = std::sync::Mutex::new(out.chunks_mut(block).enumerate());
    let priority = rg_geo::Priority::here();
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                priority.take_on();
                loop {
                    let next = blocks.lock().unwrap().next();
                    let Some((b, chunk)) = next else { break };
                    for (k, o) in chunk.iter_mut().enumerate() {
                        *o = f(b * block + k);
                    }
                }
            });
        }
    });
}

/// Run two independent jobs at the same time (native) or one after the other (wasm32).
/// The result is the same either way.
pub fn join<A, B>(fa: impl FnOnce() -> A + Send, fb: impl FnOnce() -> B + Send) -> (A, B)
where
    A: Send,
    B: Send,
{
    #[cfg(target_arch = "wasm32")]
    {
        (fa(), fb())
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let priority = rg_geo::Priority::here();
        std::thread::scope(|s| {
            let hb = s.spawn(move || {
                priority.take_on();
                fb()
            });
            let a = fa();
            (a, hb.join().expect("worker thread panicked"))
        })
    }
}

/// Gaussian-ish blur of a per-node field over `sigma_m` on the sphere (`sigma_m` ≤ 0 returns
/// it unchanged). Done on a coarse grid whose cells are σ/2 wide, so the cost and the result
/// don't depend on the world's resolution: average the field into the coarse cells (a box
/// filter), run 6 neighbour-averaging passes (≈ 1.5·(σ/cell)² for a 3×3 kernel), then read it
/// back bilinearly. The coarse grid can't be finer than the world's, so on worlds coarser
/// than ~σ/2 per cell (res < ~100 at σ = 200 km) the blur comes out wider than σ (s03
/// review: ~310 km at res 64).
pub fn smooth_on_sphere(grid: &Grid, values: &[f64], sigma_m: f64, radius_m: f64) -> Vec<f64> {
    if sigma_m <= 0.0 {
        return values.to_vec();
    }
    let field = smooth_field(grid, |i| values[i], sigma_m, radius_m);
    (0..grid.n).map(|i| field.sample(grid.dir[i]) as f64).collect()
}

/// [`smooth_on_sphere`], but only its coarse grid.
pub fn smooth_field(grid: &Grid, values: impl Fn(usize) -> f64, sigma_m: f64, radius_m: f64) -> CubeField<f32> {
    let cell_m = sigma_m * 0.5;
    let res = ((std::f64::consts::FRAC_PI_2 * radius_m / cell_m).round() as u32).clamp(4, grid.res.max(4));
    let coarse = Grid::new(res);
    let probe = CubeField::<u8>::new(res);
    let coarse_node = |d: DVec3| -> usize {
        let (face, u, v) = CubeFace::from_dir(d);
        let r = res as f64;
        let i = ((u + 1.0) * 0.5 * r).round().clamp(0.0, r) as u32;
        let j = ((v + 1.0) * 0.5 * r).round().clamp(0.0, r) as u32;
        coarse.sample_node[probe.index(face, i, j)] as usize
    };
    // 1. Area-weighted average into the coarse cells.
    let (mut sum, mut wsum) = (vec![0.0f64; coarse.n], vec![0.0f64; coarse.n]);
    for (i, (dir, &w)) in grid.dir.iter().zip(&grid.weight).enumerate() {
        let c = coarse_node(*dir);
        sum[c] += values(i) * w as f64;
        wsum[c] += w as f64;
    }
    let mut v: Vec<f64> = (0..coarse.n).map(|c| if wsum[c] > 0.0 { sum[c] / wsum[c] } else { 1.0 }).collect();
    // 2. Neighbour averaging.
    for _ in 0..6 {
        v = (0..coarse.n)
            .map(|a| {
                let nb = coarse.neighbors(a);
                (v[a] + nb.iter().map(|&b| v[b as usize]).sum::<f64>()) / (1 + nb.len()) as f64
            })
            .collect();
    }
    // 3. Back to samples of a field.
    let mut field = CubeField::<f32>::new(res);
    for (k, s) in field.data.iter_mut().enumerate() {
        *s = v[coarse.sample_node[k] as usize] as f32;
    }
    field
}
