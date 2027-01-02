//! The one giant tree of a tree city.

use super::*;
use crate::kit::builder::{v, LIT};

/// The bark of the great tree at angle `a` and height `z`: wide at the foot, with ribs that wind up it.
fn trunk(a: f32, z: f32) -> Vec2 {
    let t = (z / 170.0).clamp(-0.1, 1.0);
    let foot = 46.0 * (-(z.max(0.0) as f64) / 24.0).exp_det() as f32;
    let wide = 37.0 + foot + 14.0 * t * t * t;
    let rib = |n: f32, wind: f32, turn: f32| (((a * n + z * wind + turn) as f64).sin_det()) as f32;
    let ribs = 1.0 + (0.07 + 0.11 * foot / 46.0) * rib(7.0, 0.022, 0.0) + 0.045 * rib(11.0, -0.03, 1.3);
    round(a) * wide * ribs + Vec2::new(9.0 * t, -6.0 * t)
}

/// A balcony that grows out of the trunk over the angles `a0..a1`, `wide` at its broadest, with a
/// gallery of lit arches behind it.
fn shelf(b: &mut Builder, (a0, a1): (f32, f32), z: f32, wide: f32, floors: u32) {
    const STEPS: u32 = 14;
    let at = |k: u32| {
        let t = k as f32 / STEPS as f32;
        let a = a0 + (a1 - a0) * t;
        let inner = trunk(a, z);
        // Round like a bracket fungus, a little longer on one side.
        let bulge = (t * (1.0 - t) * 4.0).sqrt() * (1.0 + 0.18 * (t - 0.5));
        (inner - round(a) * 4.0, inner + round(a) * (wide * bulge + 1.0))
    };
    let thick = 2.0 + 0.05 * wide;
    for k in 0..STEPS {
        let ((i0, o0), (i1, o1)) = (at(k), at(k + 1));
        b.face(&[i0.extend(z), o0.extend(z), o1.extend(z)], FLOOR);
        b.face(&[i0.extend(z), o1.extend(z), i1.extend(z)], FLOOR);
        b.face(&[o0.extend(z - thick), o1.extend(z - thick), o1.extend(z), o0.extend(z)], PALE);
        // Lamps under the rim, which shine down.
        let (p, q) = (o0.lerp(o1, 0.3), o0.lerp(o1, 0.7));
        b.face(&[(p * 1.002).extend(z - 0.8 * thick), (q * 1.002).extend(z - 0.8 * thick), (q * 1.002).extend(z - 0.45 * thick), (p * 1.002).extend(z - 0.45 * thick)], LIT);
        let deep = z - thick - 0.38 * wide;
        b.face(&[i0.extend(deep), i1.extend(deep), o1.extend(z - thick)], shade(BARK, 0.8));
        b.face(&[i0.extend(deep), o1.extend(z - thick), o0.extend(z - thick)], shade(BARK, 0.74));
    }
    for floor in 0..floors {
        let low = z + 1.0 + 7.0 * floor as f32;
        let n = ((a1 - a0) * 40.0 / 6.5) as u32;
        for k in 1..n {
            let a = a0 + (a1 - a0) * k as f32 / n as f32;
            let w = 0.055;
            let p = |a: f32, z: f32| (trunk(a, z) + round(a) * 0.9).extend(z);
            b.face(&[p(a - w, low), p(a + w, low), p(a + w, low + 3.6), p(a, low + 4.9), p(a - w, low + 3.6)], LIT);
        }
    }
    // Small trees and a pavilion or two.
    let (n, salt) = ((wide / 7.0) as u32, z as u32);
    for k in 0..n {
        let t = 0.2 + 0.6 * (k as f32 + chance(k, salt)) / n as f32;
        let (i, o) = at((t * STEPS as f32) as u32);
        let p = i.lerp(o, 0.5 + 0.35 * chance(k, salt + 1));
        if k % 4 == 2 {
            steep_roof(b, p.extend(z), 4.2, 9.5);
        } else {
            b.blob(p.extend(z + 3.2), v(4.0, 4.0, 3.4) * (0.7 + 0.5 * chance(k, salt + 2)), 5, false, if k % 5 == 4 { BLOOM } else { GARDEN });
        }
    }
}

fn steep_roof(b: &mut Builder, at: Vec3, half: f32, high: f32) {
    let h = v(half, half, 0.0);
    b.walls(at - h - v(0.0, 0.0, 0.5), at + h + v(0.0, 0.0, 3.0), PALE);
    b.hip_roof(at.truncate() - half, at.truncate() + half, at.z + 2.6, at.z + high, 1.2, DARK_ROOF);
}

/// Half a limb's way out its leaves begin.
fn crown(b: &mut Builder) {
    let mut leaf = 0u32;
    let mut leaves = |b: &mut Builder, at: Vec3, size: f32| {
        leaf += 1;
        let r = |salt| chance(leaf, salt);
        let c = if r(1) < 0.24 { GOLD } else { shade(TEAL, 0.85 + 0.4 * r(2)) };
        let half = v(size * (0.9 + 0.35 * r(3)), size * (0.9 + 0.35 * r(4)), size * (0.42 + 0.16 * r(5)));
        b.blob(at, half, 6, true, c);
    };
    const BOUGHS: u32 = 11;
    for k in 0..BOUGHS {
        let a = (k as f32 + 0.7 * chance(k, 20)) * TAU / BOUGHS as f32;
        let (out, up) = (118.0 + 62.0 * chance(k, 21), 46.0 + 74.0 * chance(k, 22));
        let low = 128.0 + 42.0 * chance(k, 23);
        let bend = 0.5 * (chance(k, 24) - 0.5);
        let point = |t: f32| {
            let a = a + bend * t * 2.0;
            (round(a) * (22.0 + out * t) + Vec2::new(8.0, -5.0)).extend(low + up * (1.7 * t - 0.7 * t * t))
        };
        let wide = |t: f32| 15.0 * (1.0 - t) + 2.6;
        let line: Vec<(Vec3, f32)> = (0..=6).map(|i| i as f32 / 6.0).map(|t| (point(t), wide(t))).collect();
        limb(b, &line, 6, shade(BARK, 0.96));
        leaves(b, point(1.0) + Vec3::Z * 6.0, 32.0);
        for i in 0..5u32 {
            let t = 0.36 + 0.13 * i as f32;
            let side = if i % 2 == 0 { 1.0 } else { -1.0 };
            let turn = a + side * (0.75 + 0.5 * chance(k * 8 + i, 25));
            let long = 34.0 + 34.0 * chance(k * 8 + i, 26);
            let from = point(t);
            let tip = from + (round(turn) * long).extend(16.0 + 30.0 * chance(k * 8 + i, 27));
            limb(b, &[(from, 0.55 * wide(t)), (from.lerp(tip, 0.55) + Vec3::Z * 5.0, 0.36 * wide(t)), (tip, 1.4)], 4, shade(BARK, 0.92));
            leaves(b, tip + Vec3::Z * 4.0, 23.0 + 9.0 * chance(k * 8 + i, 28));
            leaves(b, from.lerp(tip, 0.6) + Vec3::Z * 17.0, 17.0 + 8.0 * chance(k * 8 + i, 29));
        }
    }
    // The top, over the middle.
    for k in 0..26u32 {
        let r = 92.0 * ((k as f32 + 0.5) / 26.0).sqrt();
        let p = round(k as f32 * 2.39996) * r + Vec2::new(8.0, -5.0);
        leaves(b, p.extend(238.0 - 0.0042 * r * r + 16.0 * chance(k, 30)), 27.0 + 9.0 * chance(k, 31));
    }
}

pub fn great_tree(b: &mut Builder) {
    const SIDES: u32 = 30;
    let heights = [-22.0, 0.0, 9.0, 22.0, 42.0, 68.0, 96.0, 124.0, 150.0, 172.0];
    for (k, z) in heights.windows(2).enumerate() {
        for i in 0..SIDES {
            let (a, c) = (i as f32 * TAU / SIDES as f32, (i + 1) as f32 * TAU / SIDES as f32);
            let [p, q, r, s] = [(a, z[0]), (c, z[0]), (c, z[1]), (a, z[1])].map(|(a, z)| trunk(a, z).extend(z));
            let color = shade(BARK, 0.9 + 0.12 * chance(i * 16 + k as u32, 3));
            b.face(&[p, q, r], color);
            b.face(&[p, r, s], color);
        }
    }
    // Roots that run out between the houses.
    for k in 0..9u32 {
        let a = (k as f32 + 0.5 * chance(k, 5)) * TAU / 9.0;
        let long = 105.0 + 45.0 * chance(k, 6);
        let bend = 0.7 * (chance(k, 7) - 0.5);
        let line: Vec<(Vec3, f32)> = [(44.0, 21.0, 16.0), (72.0, 7.0, 12.5), (0.5 * (80.0 + long), -1.5, 7.5), (long, -7.0, 4.0)]
            .iter()
            .enumerate()
            .map(|(i, &(r, z, wide))| ((round(a + bend * i as f32 / 3.0) * r).extend(z), wide))
            .collect();
        limb(b, &line, 6, shade(BARK, 0.93));
    }
    for (from, far, z, wide, floors) in [
        (-2.5, 0.1, 27.0, 46.0, 2),
        (0.9, 3.1, 38.0, 36.0, 2),
        (-1.2, 1.3, 56.0, 40.0, 2),
        (2.0, 4.3, 68.0, 34.0, 1),
        (-2.7, -0.7, 84.0, 44.0, 2),
        (0.2, 2.5, 99.0, 32.0, 1),
        (-1.9, 0.6, 117.0, 30.0, 2),
        (2.3, 4.0, 128.0, 26.0, 1),
    ] {
        shelf(b, (from, far), z, wide, floors);
    }
    // The doors at its foot.
    for a in [-1.57f32, 0.4, 2.3] {
        let p = |a: f32, z: f32| (trunk(a, z) + round(a) * 1.4).extend(z);
        b.face(&[p(a - 0.09, 0.0), p(a + 0.09, 0.0), p(a + 0.09, 9.0), p(a, 13.0), p(a - 0.09, 9.0)], LIT);
    }
    crown(b);
}

