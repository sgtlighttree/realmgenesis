//! Finer heights in a window of the planet (a close-up, `docs/design/close-ups.md`), as the
//! terrain sampler shows them.

use glam::DVec3;
use rg_geo::{DetMath, Window};

/// The heights of one window, and coarser copies of them. A tile far away takes a copy whose
/// samples lie about as wide apart as its own vertices, or it would shimmer.
pub struct Patch {
    pub window: Window,
    /// Level 0: the heights as given (sea floors below 0). Each next one is the mean of 2 × 2
    /// samples of the one before, the sea counting as 0 m.
    levels: Vec<Vec<f32>>,
}

/// Coarser copies stop at this many samples a side.
const LEAST: usize = 16;

impl Patch {
    /// `heights`: what stands there, row by row from the north-west corner.
    pub fn new(window: Window, heights: Vec<f32>) -> Self {
        assert_eq!(heights.len(), window.n * window.n);
        let mut levels = vec![heights];
        let mut n = window.n;
        while n.is_multiple_of(2) && n / 2 >= LEAST {
            let fine = &levels[levels.len() - 1];
            let half = n / 2;
            let mean = |k: usize| {
                let (x, y) = (2 * (k % half), 2 * (k / half));
                [(0, 0), (1, 0), (0, 1), (1, 1)].iter().map(|(a, b)| fine[(y + b) * n + x + a].max(0.0)).sum::<f32>() / 4.0
            };
            levels.push((0..half * half).map(mean).collect());
            n = half;
        }
        Self { window, levels }
    }

    /// Height at a direction for samples about `cell_m` apart; None outside. `planet`: the planet's
    /// own height there. The window's edge has it already; the coarser copies are led towards it, so
    /// that they too meet the land around them.
    pub fn height(&self, dir: DVec3, cell_m: f64, planet: impl Fn() -> f64) -> Option<f64> {
        let (x, y) = self.window.place(dir).filter(|&at| self.window.contains(at))?;
        let level = ((cell_m / self.window.cell_m()).log2_det().round().max(0.0) as usize).min(self.levels.len() - 1);
        let scale = 1.0 / (1u32 << level) as f64;
        let n = self.window.n >> level;
        // Sample 0 of a coarser copy lies in the middle of the samples it is made of.
        let at = |v: f64| ((v + 0.5) * scale - 0.5).clamp(0.0, (n - 1) as f64);
        let (u, v) = (at(x), at(y));
        let (i, j) = ((u as usize).min(n - 2), (v as usize).min(n - 2));
        let (fx, fy) = (u - i as f64, v - j as f64);
        let h = |i: usize, j: usize| self.levels[level][j * n + i] as f64;
        let own = (h(i, j) * (1.0 - fx) + h(i + 1, j) * fx) * (1.0 - fy) + (h(i, j + 1) * (1.0 - fx) + h(i + 1, j + 1) * fx) * fy;
        if level == 0 {
            return Some(own);
        }
        let last = (self.window.n - 1) as f64;
        let from_edge = x.min(y).min(last - x).min(last - y) * scale / 2.0;
        if from_edge >= 1.0 {
            return Some(own);
        }
        let t = from_edge * from_edge * (3.0 - 2.0 * from_edge);
        Some(own * t + planet() * (1.0 - t))
    }
}

/// Whether anything within `reach_m` of a direction lies in a window.
pub fn is_near(window: &Window, dir: DVec3, reach_m: f64) -> bool {
    // The projection stretches distances away from its centre, never shrinks them; twice the reach is
    // plenty as far out as 45 degrees.
    window.distance_m(dir) <= 2.0 * reach_m
}
