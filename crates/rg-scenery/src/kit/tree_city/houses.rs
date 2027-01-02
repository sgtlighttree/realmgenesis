//! The houses and towers of a tree city.

use super::*;
use crate::kit::builder::{v, LIT};

/// A round floor on a stem that opens like a flower, with lamps under its rim.
fn platform(b: &mut Builder, middle: Vec2, z: f32, stem: f32, wide: f32, sides: u32) {
    b.drum(middle.extend(z - 0.55 * wide), stem, 0.93 * wide, 0.5 * wide, sides, false, shade(WOOD, 0.92));
    b.drum(middle.extend(z - 0.05 * wide), 0.97 * wide, 0.97 * wide, 0.035 * wide, sides, false, LIT);
    b.drum(middle.extend(z - 0.02 * wide), wide, wide, 0.02 * wide + 0.5, sides, true, FLOOR);
}

pub fn near() -> Vec<Model> {
    vec![
        model("Home tree", |b| {
            limb(b, &[(v(0.0, 0.0, -2.0), 7.5), (v(0.0, 0.0, 9.0), 5.0), (v(1.0, 0.0, 30.0), 4.0)], 8, BARK);
            platform(b, Vec2::ZERO, 9.0, 5.0, 11.0, 12);
            for (x, y) in [(8.0, 0.0), (-6.0, 7.0), (-4.0, -8.0)] {
                b.blob(v(x, y, 34.0), v(11.0, 11.0, 7.0), 6, true, LEAF);
            }
        }),
        model("Tree tower", |b| {
            // The main stem leans a little; a smaller one leaves it halfway.
            limb(b, &[(v(0.0, 0.0, -2.0), 4.6), (v(0.4, 0.2, 7.0), 2.9), (v(0.2, 0.0, 22.0), 2.3), (v(0.0, 0.0, 33.0), 2.6)], 7, BARK);
            limb(b, &[(v(0.3, 0.0, 9.0), 1.5), (v(5.0, 2.0, 13.0), 1.2), (v(6.5, 2.6, 17.5), 1.2)], 4, BARK);
            platform(b, Vec2::new(6.5, 2.6), 21.0, 1.2, 6.5, 9);
            platform(b, Vec2::ZERO, 38.0, 2.6, 13.0, 12);
            // A round hall with a lit gallery on top, and a garden around it.
            b.drum(v(0.0, 0.0, 38.5), 4.4, 4.4, 1.0, 8, false, PALE);
            b.drum(v(0.0, 0.0, 39.5), 4.3, 4.3, 2.0, 8, false, LIT);
            b.cone(v(0.0, 0.0, 41.3), 6.0, 7.5, 8, DARK_ROOF);
            for (x, y, s) in [(8.0, 1.5, 1.0), (-3.0, 8.4, 1.15), (-7.8, -3.4, 1.0), (3.5, -8.2, 0.9)] {
                b.blob(v(x, y, 41.0), v(3.2, 3.2, 2.6) * s, 5, false, if x < -5.0 { TEAL } else { GARDEN });
            }
            b.blob(v(7.0, 3.5, 23.6), v(3.0, 3.0, 2.5), 5, false, GARDEN);
        }),
        model("Tree hall", |b| b.drum(v(0.0, 0.0, -1.5), 12.0, 11.0, 20.0, 9, true, PALE)),
        model("Rope bridge", |b| {
            // One metre long: it is stretched from rim to rim, and hangs through by one metre.
            let at = |k: i32| {
                let t = k as f32 / 3.0 - 1.0;
                (0.5 * t, t * t - 1.0)
            };
            for k in 0..6 {
                let ((x0, z0), (x1, z1)) = (at(k), at(k + 1));
                b.face(&[v(x0, -0.9, z0), v(x1, -0.9, z1), v(x1, 0.9, z1), v(x0, 0.9, z0)], WOOD);
                b.face(&[v(x0, 0.9, z0 - 0.1), v(x1, 0.9, z1 - 0.1), v(x1, -0.9, z1 - 0.1), v(x0, -0.9, z0 - 0.1)], shade(WOOD, 0.7));
                for (y, turn) in [(-0.9f32, 1.0f32), (0.9, -1.0)] {
                    let (p, q) = if turn > 0.0 { ((x0, z0), (x1, z1)) } else { ((x1, z1), (x0, z0)) };
                    b.face(&[v(p.0, y, p.1 + 1.0), v(q.0, y, q.1 + 1.0), v(q.0, y, q.1 + 1.15), v(p.0, y, p.1 + 1.15)], PALE);
                }
            }
        }),
    ]
}

const LEAF: Color = [84, 134, 84, 170];

/// They count as houses, so they stand among those (`kit::id`).
pub fn houses() -> Vec<Model> {
    vec![
        model("Steep house", |b| {
            b.walls(v(-3.8, -4.4, -1.5), v(3.8, 4.4, 3.2), PALE);
            b.walls(v(-4.0, -4.8, 3.2), v(4.0, 4.6, 6.0), WOOD);
            // A floor without a railing, to take off from.
            b.block(v(-4.4, -8.0, 2.9), v(4.4, -4.4, 3.3), FLOOR);
            b.face(&[v(-4.4, -4.4, 2.9), v(4.4, -4.4, 2.9), v(4.4, -8.0, 2.9), v(-4.4, -8.0, 2.9)], shade(WOOD, 0.7));
            // Gables to the street, and two of the roof's large panels stand open like shutters.
            b.gable_roof(Vec2::new(-4.0, -4.8), Vec2::new(4.0, 4.6), 5.6, 14.2, 0.35, false, WOOD, DARK_ROOF);
            for (side, y0, y1) in [(1.0f32, -4.6f32, -0.4f32), (-1.0, 0.2, 4.4)] {
                let (low, high) = (5.6, 11.2);
                let hinge = |z: f32| side * (4.0 * (14.2 - z) / 8.6 + 0.1);
                let (ys, ye) = if side > 0.0 { (y0, y1) } else { (y1, y0) };
                let open = |y: f32| v(side * 6.9, y, low + 1.6);
                let top = |y: f32| v(hinge(high), y, high);
                b.face(&[open(ys), open(ye), top(ye), top(ys)], shade(DARK_ROOF, 1.25));
                b.face(&[top(ys), top(ye), open(ye), open(ys)], shade(DARK_ROOF, 0.7));
                let wall = |y: f32, z: f32| v(hinge(z) + side * 0.25, y, z);
                b.face(&[wall(ys, low), wall(ye, low), wall(ye, high), wall(ys, high)], LIT);
            }
            b.patch(0, 4.4, 0.0, 0.0, Vec2::new(1.5, 2.3), LIT);
            b.patch(0, 4.8, 0.0, 3.3, Vec2::new(4.6, 2.3), LIT);
            b.patch(0, 4.8, 0.0, 7.2, Vec2::new(1.4, 2.4), LIT);
            b.patch(2, 4.6, 0.0, 3.8, Vec2::new(3.0, 1.5), LIT);
        }),
        model("Trunk house", |b| {
            b.drum(v(0.0, 0.0, -1.5), 5.6, 4.1, 4.5, 8, false, BARK);
            b.drum(v(0.0, 0.0, 3.0), 4.1, 3.5, 5.0, 8, false, shade(BARK, 1.05));
            b.drum(v(0.0, 0.0, 8.0), 3.5, 4.6, 3.4, 8, true, BARK);
            // A shelf over the door.
            platform(b, Vec2::new(0.0, -2.2), 4.4, 2.0, 4.6, 8);
            b.patch(0, 4.9, 0.0, 0.0, Vec2::new(1.5, 2.3), LIT);
            for (side, along) in [(0, -1.1), (0, 1.1), (1, 0.0), (2, 0.0), (3, 0.0)] {
                b.patch(side, 3.95, along, 5.2, Vec2::new(1.2, 1.9), LIT);
            }
            for (x, y, z, s, c) in [(0.4, 0.6, 14.0, 1.25, TEAL), (4.0, -2.2, 12.4, 0.85, shade(TEAL, 1.12)), (-3.9, 1.8, 12.6, 0.95, GARDEN), (1.0, 4.4, 12.0, 0.8, GOLD)] {
                b.blob(v(x, y, z), v(4.6, 4.6, 2.7) * s, 6, true, c);
            }
        }),
        model("Round house", |b| {
            b.drum(v(0.0, 0.0, -1.5), 4.0, 4.3, 7.0, 8, false, PALE);
            b.cone(v(0.0, 0.0, 5.4), 5.4, 4.5, 8, DARK_ROOF);
        }),
    ]
}
