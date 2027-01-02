//! Trees, bushes and rocks. Alpha 200: mostly the piece's tint, so a wood isn't of one green.

use super::builder::{shade, v, Builder, Color};
use crate::Model;

const BARK: Color = [104, 80, 60, 0];
const LEAF: Color = [104, 136, 66, 170];
const DARK_LEAF: Color = [72, 106, 72, 170];
const DRY_LEAF: Color = [136, 142, 78, 170];

fn model(name: &'static str, make: impl FnOnce(&mut Builder)) -> Model {
    let mut b = Builder::new(name);
    make(&mut b);
    b.0
}

pub fn near() -> Vec<Model> {
    vec![
        model("Fir", |b| {
            b.stick(v(0.0, 0.0, -0.8), v(0.0, 0.0, 2.2), 0.35, 0.3, BARK);
            for (z, r, h, s) in [(1.5, 2.7, 4.8, 0.84), (4.2, 2.1, 4.2, 0.96), (6.8, 1.45, 4.2, 1.1)] {
                b.cone(v(0.0, 0.0, z), r, h, 6, shade(DARK_LEAF, s));
            }
        }),
        model("Pine", |b| {
            b.stick(v(0.0, 0.0, -0.8), v(0.3, 0.0, 8.5), 0.36, 0.2, [140, 92, 64, 0]);
            b.blob(v(0.5, 0.2, 8.6), v(2.9, 2.6, 1.5), 6, true, DARK_LEAF);
            b.cone(v(0.2, 0.0, 9.4), 1.7, 2.6, 5, shade(DARK_LEAF, 1.1));
        }),
        model("Round tree", |b| {
            b.stick(v(0.0, 0.0, -0.8), v(0.0, 0.0, 3.4), 0.42, 0.32, BARK);
            b.blob(v(0.0, 0.0, 5.3), v(3.3, 3.3, 3.1), 6, true, LEAF);
        }),
        model("Tall tree", |b| {
            b.stick(v(0.0, 0.0, -0.8), v(0.0, 0.0, 4.6), 0.45, 0.34, BARK);
            b.blob(v(0.0, 0.0, 6.6), v(3.0, 3.0, 3.4), 5, true, LEAF);
            b.blob(v(0.3, 0.3, 9.8), v(2.1, 2.1, 2.4), 5, false, shade(LEAF, 1.08));
        }),
        model("Palm", |b| {
            let top = v(0.9, 0.0, 7.6);
            b.stick(v(0.0, 0.0, -0.5), v(0.25, 0.0, 4.0), 0.3, 0.24, [150, 124, 92, 0]);
            b.stick(v(0.25, 0.0, 4.0), top, 0.24, 0.17, [150, 124, 92, 0]);
            for k in 0..7u32 {
                use rg_geo::DetMath;
                let (s, c) = (k as f64 / 7.0 * std::f64::consts::TAU).sin_cos_det();
                let (out, side) = (v(c as f32, s as f32, 0.0), v(-s as f32, c as f32, 0.0));
                let (bend, tip) = (top + out * 1.9 + v(0.0, 0.0, 0.55), top + out * 3.5 - v(0.0, 0.0, 1.1));
                let c = shade(LEAF, if k % 2 == 0 { 0.92 } else { 1.06 });
                // Each leaf is a little ridge: two faces falling to the sides.
                b.face(&[top, bend - side * 0.55 - v(0.0, 0.0, 0.35), bend], c);
                b.face(&[top, bend, bend + side * 0.55 - v(0.0, 0.0, 0.35)], shade(c, 0.9));
                b.face(&[bend - side * 0.55 - v(0.0, 0.0, 0.35), tip, bend], c);
                b.face(&[bend, tip, bend + side * 0.55 - v(0.0, 0.0, 0.35)], shade(c, 0.9));
            }
        }),
        model("Acacia", |b| {
            b.stick(v(0.0, 0.0, -0.6), v(0.3, 0.0, 2.6), 0.34, 0.26, BARK);
            b.stick(v(0.3, 0.0, 2.6), v(-1.6, 0.4, 5.0), 0.22, 0.14, BARK);
            b.stick(v(0.3, 0.0, 2.6), v(1.7, -0.4, 5.0), 0.22, 0.14, BARK);
            b.blob(v(0.0, 0.0, 5.2), v(4.2, 3.7, 0.95), 6, true, DRY_LEAF);
        }),
        model("Cypress", |b| {
            b.stick(v(0.0, 0.0, -0.8), v(0.0, 0.0, 1.4), 0.28, 0.26, BARK);
            b.drum(v(0.0, 0.0, 1.0), 0.55, 1.15, 2.2, 6, false, shade(DARK_LEAF, 0.85));
            b.cone(v(0.0, 0.0, 3.0), 1.2, 8.0, 6, DARK_LEAF);
        }),
        model("Dead tree", |b| {
            let c = [134, 120, 104, 0];
            b.stick(v(0.0, 0.0, -0.6), v(0.3, 0.1, 6.2), 0.36, 0.0, c);
            b.stick(v(0.1, 0.0, 2.4), v(2.0, 0.6, 4.9), 0.17, 0.0, c);
            b.stick(v(0.15, 0.0, 3.2), v(-1.6, 0.9, 5.4), 0.15, 0.0, c);
            b.stick(v(0.2, 0.0, 3.9), v(0.5, -1.5, 5.8), 0.12, 0.0, c);
        }),
        model("Bush", |b| b.blob(v(0.0, 0.0, 0.5), v(1.5, 1.4, 1.2), 6, false, LEAF)),
        model("Cactus", |b| {
            let c = [92, 124, 78, 90];
            b.drum(v(0.0, 0.0, -0.4), 0.36, 0.3, 4.2, 5, true, c);
            b.stick(v(0.0, 0.0, 1.6), v(1.1, 0.0, 1.9), 0.22, 0.22, c);
            b.stick(v(1.1, 0.0, 1.8), v(1.15, 0.0, 3.2), 0.24, 0.16, c);
            b.stick(v(0.0, 0.0, 2.1), v(-0.9, 0.1, 2.3), 0.2, 0.2, c);
            b.stick(v(-0.9, 0.1, 2.2), v(-0.95, 0.1, 3.3), 0.22, 0.15, c);
        }),
        model("Reeds", |b| {
            for k in 0..9 {
                let (x, y) = ((k % 3) as f32 * 0.8 - 0.8 + (k % 2) as f32 * 0.25, (k / 3) as f32 * 0.7 - 0.7);
                b.stick(v(x, y, -0.3), v(x * 1.35 + 0.15, y * 1.3, 1.9 + 0.35 * (k % 4) as f32), 0.13, 0.0, [156, 158, 88, 120]);
            }
        }),
        model("Rock", |b| {
            b.blob(v(0.0, 0.0, 0.45), v(1.7, 1.25, 1.1), 5, false, [142, 138, 130, 60]);
            b.blob(v(1.5, 0.8, 0.2), v(0.8, 0.7, 0.6), 5, false, [150, 146, 136, 60]);
        }),
    ]
}

/// Woods from far away: one clump covers about 60 m. A picture from 10 km up holds dozens of tiles
/// full of them, so a crown has only 4 or 5 faces.
pub fn far() -> Vec<Model> {
    // (east, north, size) on a loose spiral, so that clumps turned at random never line up.
    let spots: Vec<(f32, f32, f32)> = (0..14u32)
        .map(|k| {
            use rg_geo::DetMath;
            let (s, c) = (k as f64 * 2.39996 + 0.4).sin_cos_det();
            let r = 28.0 * ((k as f32 + 0.35) / 14.0).sqrt();
            (c as f32 * r, s as f32 * r, 1.0 + 0.2 * ((k * 7 % 5) as f32 - 2.0) / 2.0)
        })
        .collect();
    vec![
        model("Far trees", |b| {
            for (k, &(x, y, s)) in spots.iter().enumerate() {
                // Blunt: a skirt is left out, the ground or the next crown hides the gap.
                b.cone(v(x, y, 2.0), 8.6 * s, 8.5 * s, 5, shade(LEAF, 0.84 + 0.07 * (k % 4) as f32));
            }
        }),
        model("Far firs", |b| {
            for (k, &(x, y, s)) in spots.iter().enumerate() {
                b.cone(v(x, y, 0.0), 6.4 * s, 14.5 * s, 4, shade(DARK_LEAF, 0.84 + 0.07 * (k % 4) as f32));
            }
        }),
        model("Far dry trees", |b| {
            for &(x, y, s) in spots.iter().step_by(2) {
                b.cone(v(x, y, 2.5), 6.0 * s, 3.4 * s, 5, DRY_LEAF);
            }
        }),
    ]
}
