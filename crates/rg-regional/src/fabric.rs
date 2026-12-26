//! What the ground is made of, finer than the planet knows it: hard and soft layers, faults, and
//! blocks that rise unevenly.
//!
//! The planet's rock and uplift are known every 31 km. With nothing finer a window was one even
//! block, and its rivers cut one pattern of ridges everywhere (`regional-bakes.md`, "Sameness").
//! Real ranges get their shape from this: ridges stand on hard layers, long valleys follow soft
//! ones and faults, and fronts of ranges are faults with one side rising.

use crate::planet::{roughness, Planet};
use glam::DVec3;
use rg_geo::DetMath;
use rg_noise::salt;
use rg_tectonics::util::smoothstep;

#[derive(Clone, Copy, Debug, Default)]
pub struct Fabric {
    /// Natural log of how much faster water cuts here: above 0 soft or broken rock, below 0 hard.
    pub soft: f64,
    /// Natural log of how much faster the ground rises here than the planet cell around it.
    pub lift: f64,
    /// Natural log of how much more land it takes to feed the smallest stream. Where it is much,
    /// slopes are long and ridges far apart; where it is little (clay, shale) every slope has gullies.
    pub head: f64,
}

/// Thickness of the layers across their strike, m, and how much each counts.
const LAYERS: [(f64, f64); 3] = [(17_000.0, 0.8), (6_500.0, 0.75), (2_600.0, 0.45)];
/// Layers and faults run on for about this much along the strike, m.
const ALONG_M: f64 = 110_000.0;

/// Hard and soft layers, -1 to 1. `place`: m across the strike.
fn layers(d: DVec3, radius: f64, place: f64, finest_m: f64, s: u32) -> f64 {
    let bent = place + 9_000.0 * roughness(d, radius, 60_000.0, 6_000.0, s);
    let (mut sum, mut all) = (0.0, 0.0);
    for (k, (thick, share)) in LAYERS.into_iter().enumerate().filter(|(_, l)| l.0 > 3.0 * finest_m) {
        let q = d * (radius / ALONG_M) + DVec3::splat(bent / thick / 3f64.sqrt());
        sum += share * 2.0 * rg_noise::gradient3(q, s.wrapping_add(10 + k as u32));
        all += share;
    }
    let v = sum / all.max(1e-9);
    // Borders between layers are sharp: more hard and soft than in between.
    1.3 * v / (v * v + 0.09).sqrt()
}

/// A net of faults: `(broken, side)`. `broken`: 1 on the fault, 0 beside it. `side`: how far the
/// ground was pushed up (1) or down (-1), less with the distance.
fn faults(d: DVec3, radius: f64, q: DVec3, apart_m: f64, s: u32) -> (f64, f64) {
    let v = rg_noise::gradient3(q, s) + 0.18 * rg_noise::gradient3(q * 3.7, s.wrapping_add(1));
    // The noise climbs from 0 to about 1 within half a wave.
    let away_m = v.abs() * apart_m * 0.6;
    // They end somewhere, and most are weak.
    let strong = smoothstep(-0.05, 0.4, rg_noise::gradient3(d * (radius / 95_000.0), s.wrapping_add(2)));
    let broken = (-(away_m / 900.0).powi_det(2)).exp_det();
    (strong * broken, strong * v.signum() * (-away_m / 9_000.0).exp_det())
}

impl Fabric {
    pub fn at(planet: &Planet, d: DVec3, finest_m: f64) -> Self {
        let r = planet.input.radius_m;
        let seed = planet.input.erosion.seed;
        let s = |k: u32| salt(seed, 83).wrapping_add(1000 * k);
        let g = planet.grain(d);
        let (young, old) = (smoothstep(0.05, 0.5, g[0]), smoothstep(0.1, 0.7, g[2]));
        let plain = 1.0 - young.max(old);
        // Outside the belts layers lie almost flat, in wide domes and basins: their edges are curves.
        let domes = 420_000.0 * roughness(d, r, 520_000.0, 120_000.0, s(1));
        let kinds = [(young, g[1]), (old, g[3]), (0.7 * plain, domes)];

        let mut out = Self::default();
        for (k, (share, place)) in kinds.into_iter().enumerate().filter(|(_, x)| x.0 > 0.0) {
            let k = k as u32;
            let long = d * (r / ALONG_M) + DVec3::splat((place + 14_000.0 * roughness(d, r, 90_000.0, 20_000.0, s(20 + k))) / 34_000.0 / 3f64.sqrt());
            let (broken, side) = faults(d, r, long, 34_000.0, s(10 + k));
            out.soft += share * (0.75 * layers(d, r, place, finest_m, s(2 + k)) + 1.5 * broken);
            out.lift += share * 0.7 * side;
        }
        // Faults across the rest, in any direction.
        let bent = d + DVec3::new(roughness(d, r, 50_000.0, 8_000.0, s(30)), roughness(d, r, 50_000.0, 8_000.0, s(31)), roughness(d, r, 50_000.0, 8_000.0, s(32))) * (7_000.0 / r);
        let (broken, side) = faults(d, r, bent * (r / 75_000.0), 75_000.0, s(40));
        out.soft += 1.3 * broken;
        out.lift += 0.35 * side;
        // Some country is one kind of rock throughout: there the pattern is the rivers' own.
        let varied = 0.25 + 0.75 * smoothstep(-0.35, 0.25, roughness(d, r, 170_000.0, 40_000.0, s(41)));
        out.soft *= varied;
        out.lift += 0.95 * roughness(d, r, 60_000.0, 15_000.0, s(42));
        out.head = 0.9 - 0.7 * out.soft + 1.1 * roughness(d, r, 45_000.0, 10_000.0, s(43));
        out
    }
}
