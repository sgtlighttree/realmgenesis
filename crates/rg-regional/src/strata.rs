//! Flat-lying layers of hard and soft rock: canyon walls in steps, table mountains. Only where the
//! author wants them (`LandShape::steps`); the layers of [`crate::fabric`] stand on their edges.

use crate::evolve::coarser;
use crate::planet::roughness;
use crate::shape::LandShape;
use rg_geo::DetMath;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

#[derive(Clone)]
pub struct Strata {
    /// How hard the rock is every [`EVERY_M`] of height, from -1 (soft) to 1.
    hard: Vec<f32>,
    /// How far the layers are lifted at each cell, m: they bend a little.
    lifted_m: Vec<f64>,
    much: f64,
}

const EVERY_M: f64 = 5.0;
/// The lowest and highest place in the pile, m.
const FROM_M: f64 = -2_000.0;
const TO_M: f64 = 12_000.0;
/// From one kind to the next within so much height, m.
const EDGE_M: f64 = 12.0;
/// The layers bend by up to about this much, over so many metres.
const BENDS_M: f64 = 380.0;
const BEND_OVER_M: f64 = 90_000.0;
/// Natural log of how much slower water cuts the hardest layers, and how much faster the softest.
const CUT: f64 = 1.25;

impl Strata {
    /// None if there are none.
    pub fn new(grid: &Grid, radius_m: f64, shape: &LandShape, seed: u64) -> Option<Self> {
        if shape.steps <= 0 {
            return None;
        }
        // Layer upon layer, hard and soft in turn, each with its own thickness and hardness.
        let mut hard = Vec::new();
        let (mut top, mut k, mut before) = (FROM_M, 0u32, -1.0);
        while hard.len() < ((TO_M - FROM_M) / EVERY_M) as usize {
            let chance = |s: u32| 0.5 + 0.5 * rg_noise::gradient3(glam::DVec3::new(k as f64 * 7.31 + 0.5, s as f64 * 3.17 + 0.5, 0.5), salt(seed, 111)).clamp(-1.0, 1.0);
            let is_hard = k.is_multiple_of(2);
            let thick = if is_hard { 80.0 + 170.0 * chance(0) } else { 170.0 + 420.0 * chance(1) };
            let how = if is_hard { 0.55 + 0.45 * chance(2) } else { -0.4 - 0.6 * chance(3) };
            let from = top;
            top += thick;
            while FROM_M + hard.len() as f64 * EVERY_M < top {
                let z = FROM_M + hard.len() as f64 * EVERY_M;
                let into = ((z - from) / EDGE_M).min(1.0);
                hard.push((before + (how - before) * into) as f32);
            }
            before = how;
            k += 1;
        }
        let lifted_m = par_map(grid.n, |i| BENDS_M * roughness(grid.dir[i], radius_m, BEND_OVER_M, 8_000.0, salt(seed, 112)));
        Some(Self { hard, lifted_m, much: shape.steps as f64 / 100.0 })
    }

    /// The same for blocks of `b × b` of its `n × n` cells.
    pub fn coarser(&self, n: usize, b: usize) -> Self {
        Self { lifted_m: coarser(n, b, &self.lifted_m, false), ..self.clone() }
    }

    /// How much faster water cuts what lies open at cell `i`, and how much steeper it can stand.
    pub fn at(&self, i: usize, height_m: f64) -> (f64, f64) {
        let k = ((height_m - self.lifted_m[i] - FROM_M) / EVERY_M).max(0.0) as usize;
        let hard = self.much * self.hard[k.min(self.hard.len() - 1)] as f64;
        ((-CUT * hard).exp_det(), if hard > 0.0 { 1.0 + 0.5 * hard } else { 1.0 + 0.55 * hard })
    }
}
