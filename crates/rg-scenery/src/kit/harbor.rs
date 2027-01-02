//! Ships, and what a harbor needs besides piers. Ships lie along x, the bow at +x, and the water is at
//! z = 0. Sails and pennants take the piece's tint, hulls a little of it, so that no two look alike.

use super::builder::{shade, v, Builder, Color, LIT};
use crate::Model;
use glam::{Vec2, Vec3};

const OAK: Color = [124, 84, 54, 22];
const TAR: Color = [84, 62, 48, 22];
const CHESTNUT: Color = [112, 66, 44, 22];
const DECK: Color = [176, 142, 100, 0];
const SPAR: Color = [112, 80, 54, 0];
const SAIL: Color = [240, 230, 206, 214];
/// The pale stripes of a colored sail: hardly any tint.
const PALE: Color = [242, 234, 214, 40];
const PALE_STONE: Color = [222, 212, 190, 0];
const STONE: Color = [190, 180, 160, 0];

fn model(name: &'static str, make: impl FnOnce(&mut Builder)) -> Model {
    let mut b = Builder::new(name);
    make(&mut b);
    b.0
}

/// A flat face with both its sides: thin things like sails are seen from everywhere.
fn cloth(b: &mut Builder, points: &[Vec3], color: Color) {
    b.face(points, color);
    let back: Vec<Vec3> = points.iter().rev().copied().collect();
    b.face(&back, shade(color, 0.95));
}

/// One cut through a hull: how far along, half its width and its height at the rail.
type Rib = (f32, f32, f32);

/// A hull between its ribs, from the stern to the bow (the last rib has no width). Above the wood it has
/// a lighter plank along the rail if `plank` says how high that is.
fn hull(b: &mut Builder, ribs: &[Rib], keel: f32, plank: f32, wood: Color, rail: Color) {
    let last = ribs.len() - 1;
    // Three points on each rib: under water, at the lower edge of the plank, at the rail.
    let at = |k: usize, row: usize, side: f32| {
        let (x, wide, high) = ribs[k];
        match row {
            0 => v(x * 0.86, side * wide * 0.62, keel),
            1 => v(x * (1.0 - 0.1 * plank / high), side * wide * 0.97, high - plank),
            _ => v(x, side * wide, high),
        }
    };
    let mut skin = |low: usize, high: usize, color: Color| {
        for k in 0..last {
            for side in [-1.0, 1.0] {
                // On the left (+y) it is the mirror image, so the corners go the other way around.
                let (i, j) = if side < 0.0 { (k, k + 1) } else { (k + 1, k) };
                let quad = [at(i, low, side), at(j, low, side), at(j, high, side), at(i, high, side)];
                b.face(&[quad[0], quad[1], quad[2]], color);
                b.face(&[quad[0], quad[2], quad[3]], shade(color, 0.97));
            }
        }
        b.face(&[at(0, low, 1.0), at(0, low, -1.0), at(0, high, -1.0), at(0, high, 1.0)], shade(color, 0.9));
    };
    if plank > 0.0 {
        skin(0, 1, wood);
        skin(1, 2, rail);
    } else {
        skin(0, 2, wood);
    }
    for k in 0..last {
        let p = [at(k, 2, -1.0), at(k + 1, 2, -1.0), at(k + 1, 2, 1.0), at(k, 2, 1.0)].map(|q| q - Vec3::Z * 0.2);
        // At the bow both sides meet in one point.
        if k + 1 == last {
            b.face(&[p[0], p[1], p[3]], DECK);
        } else {
            b.face(&p, DECK);
        }
    }
}

/// A slanted (lateen) sail on its yard, blown a little to the left.
fn lateen(b: &mut Builder, low: Vec3, top: Vec3, clew: Vec3, yard: f32) {
    b.stick(low + (low - top) * 0.04, top + (top - low) * 0.04, yard, 0.0, SPAR);
    let belly = (low + top + clew) / 3.0 + Vec3::Y * 0.11 * top.distance(clew);
    for (k, (p, q)) in [(low, top), (top, clew), (clew, low)].into_iter().enumerate() {
        cloth(b, &[p, q, belly], shade(SAIL, 1.0 - 0.03 * k as f32));
    }
}

/// A square sail across the ship, bulging forward: three strips, the middle one pale.
fn square(b: &mut Builder, x: f32, low: f32, high: f32, wide: f32, yard: bool) {
    let belly = 0.16 * (high - low) + 0.5;
    let at = |k: usize, z: f32| {
        let side = [-1.0, -0.4, 0.4, 1.0][k];
        // Narrower at the top, and the foot of the sail hangs further out.
        let (narrow, out) = if z == high { (0.88, 0.25) } else { (1.0, 1.0) };
        v(x + if k == 1 || k == 2 { belly * out } else { 0.15 }, side * wide * narrow, z)
    };
    for k in 0..3 {
        cloth(b, &[at(k, low), at(k + 1, low), at(k + 1, high), at(k, high)], if k == 1 { PALE } else { SAIL });
    }
    if yard {
        b.stick(v(x, -wide, high + 0.1), v(x, wide, high + 0.1), 0.2, 0.2, SPAR);
    }
}

fn pennant(b: &mut Builder, mast: Vec3, long: f32) {
    cloth(b, &[mast - Vec3::Z * 0.28 * long, mast + v(-long, 0.3 * long, -0.25 * long), mast], [214, 120, 60, 214]);
}

/// In the order of `kit::id`, from the fishing boat on.
pub fn near() -> Vec<Model> {
    vec![
        model("Fishing boat", |b| {
            hull(b, &[(-3.7, 0.9, 1.0), (0.2, 1.35, 0.85), (4.2, 0.0, 1.5)], -0.5, 0.0, OAK, OAK);
            b.stick(v(0.5, 0.0, 0.5), v(0.5, 0.0, 6.6), 0.13, 0.0, SPAR);
            lateen(b, v(3.4, 0.15, 1.9), v(-1.7, 0.15, 8.2), v(-2.9, 0.3, 1.9), 0.1);
            // Nets and baskets.
            b.cone(v(-2.2, 0.0, 0.7), 0.7, 0.7, 4, [150, 156, 130, 90]);
        }),
        model("Sailing ship", |b| {
            let ribs = [(-11.0, 2.2, 3.6), (-5.0, 3.2, 2.5), (3.0, 3.1, 2.3), (8.5, 1.8, 2.9), (12.0, 0.0, 4.0)];
            hull(b, &ribs, -1.2, 0.7, CHESTNUT, [196, 150, 96, 60]);
            // The captain's cabin, its roof a deck.
            b.block(v(-10.3, -1.9, 2.5), v(-6.2, 1.9, 5.0), OAK);
            b.patch(3, 10.9, 0.0, 2.9, Vec2::new(2.6, 0.55), LIT);
            b.patch(1, -6.2, 0.9, 3.4, Vec2::new(0.9, 0.9), LIT);
            b.block(v(-1.6, -1.0, 2.0), v(0.4, 1.0, 2.8), [150, 116, 82, 0]);
            b.stick(v(10.6, 0.0, 3.3), v(16.0, 0.0, 5.6), 0.2, 0.0, SPAR);
            for (x, top) in [(3.6, 18.0), (-5.0, 14.5)] {
                b.stick(v(x, 0.0, 1.8), v(x, 0.0, top), 0.28, 0.1, SPAR);
                pennant(b, v(x, 0.0, top + 0.2), 3.0);
            }
            lateen(b, v(11.0, 0.35, 5.0), v(-1.0, 0.35, 20.0), v(-3.4, 0.9, 5.0), 0.2);
            lateen(b, v(0.6, 0.35, 6.6), v(-8.6, 0.35, 16.8), v(-11.6, 0.9, 7.0), 0.17);
        }),
        model("Great ship", |b| {
            let ribs = [(-18.0, 3.6, 7.2), (-9.5, 4.9, 5.0), (3.0, 5.0, 4.2), (12.0, 3.9, 5.0), (19.0, 0.0, 7.0)];
            hull(b, &ribs, -1.8, 1.1, TAR, [188, 138, 84, 70]);
            // The high stern in two steps, with lit cabins, and a lower one at the bow.
            b.block(v(-18.2, -3.5, 5.0), v(-8.5, 3.5, 8.6), CHESTNUT);
            b.block(v(-18.8, -3.1, 8.6), v(-13.6, 3.1, 11.2), OAK);
            b.patch(3, 18.8, 0.0, 9.2, Vec2::new(4.4, 1.0), LIT);
            b.patch(3, 18.2, 0.0, 6.2, Vec2::new(5.0, 1.1), LIT);
            for side in [0, 2] {
                b.patch(side, 3.5, -12.0, 6.4, Vec2::new(4.0, 0.9), LIT);
            }
            b.block(v(9.0, -2.9, 4.4), v(13.5, 2.9, 7.2), CHESTNUT);
            b.stick(v(16.5, 0.0, 6.2), v(25.0, 0.0, 10.5), 0.32, 0.0, SPAR);
            for (x, top) in [(11.0, 27.0), (0.0, 32.0), (-12.0, 25.0)] {
                b.stick(v(x, 0.0, 3.5), v(x, 0.0, top), 0.5, 0.0, SPAR);
                pennant(b, v(x, 0.0, top), 4.5);
            }
            square(b, 11.3, 9.0, 17.0, 6.2, true);
            square(b, 11.3, 18.0, 24.0, 4.6, false);
            square(b, 0.4, 7.5, 18.5, 7.6, true);
            square(b, 0.4, 19.5, 28.0, 5.6, false);
            lateen(b, v(-4.6, 0.5, 12.5), v(-16.0, 0.5, 25.0), v(-20.5, 1.4, 13.6), 0.24);
        }),
        model("Lighthouse", |b| {
            // Its foot is as high as a sea wall and reaches as deep.
            b.drum(v(0.0, 0.0, -8.0), 7.4, 6.0, 14.4, 8, true, STONE);
            b.drum(v(0.0, 0.0, 6.4), 3.7, 2.5, 13.8, 8, false, PALE_STONE);
            b.drum(v(0.0, 0.0, 20.2), 2.5, 3.7, 1.5, 8, true, STONE);
            b.drum(v(0.0, 0.0, 21.7), 2.0, 2.0, 3.1, 6, false, LIT);
            b.cone(v(0.0, 0.0, 24.7), 2.7, 3.6, 8, [92, 120, 122, 200]);
            b.patch(0, 3.5, 0.0, 6.4, Vec2::new(1.3, 2.2), [92, 64, 46, 0]);
            b.patch(0, 3.1, 0.0, 11.5, Vec2::new(0.8, 1.5), LIT);
            b.patch(2, 2.9, 0.0, 15.0, Vec2::new(0.8, 1.5), LIT);
        }),
        model("Sea wall", |b| {
            // One metre along x, to be stretched. The sea is to the south (-y), with a parapet against it.
            let side = [(-4.6, -8.0), (-3.6, 4.9), (-3.6, 6.6), (-2.7, 6.6), (-2.7, 5.2), (3.5, 5.2), (4.2, -8.0)];
            let colors = [STONE, PALE_STONE, PALE_STONE, PALE_STONE, [204, 194, 170, 0], STONE];
            for (k, color) in colors.into_iter().enumerate() {
                let ((y0, z0), (y1, z1)) = (side[k], side[k + 1]);
                b.face(&[v(-0.5, y0, z0), v(0.5, y0, z0), v(0.5, y1, z1), v(-0.5, y1, z1)], color);
            }
            // Its ends.
            for x in [0.5, -0.5] {
                let p = |k: usize| v(x, side[k].0, side[k].1);
                for (wall, top) in [([p(0), p(6), p(5), p(1)], 0), ([p(1), p(4), p(3), p(2)], 1)] {
                    let mut wall = wall;
                    if x < 0.0 {
                        wall.reverse();
                    }
                    b.face(&wall, [STONE, PALE_STONE][top]);
                }
            }
        }),
        model("Crane", |b| {
            // A hut on the quay with a tread wheel; its arm reaches over the water (-y).
            let (wood, dark) = ([150, 116, 82, 0], [112, 80, 54, 0]);
            b.walls(v(-1.9, -2.2, -1.5), v(1.9, 2.2, 5.4), wood);
            b.hip_roof(Vec2::new(-1.9, -2.2), Vec2::new(1.9, 2.2), 5.3, 8.2, 0.4, [168, 92, 62, 190]);
            b.patch(1, 1.9, 0.9, 0.0, Vec2::new(1.4, 2.3), [92, 64, 46, 0]);
            let tip = v(0.0, -9.0, 11.4);
            for x in [-1.1, 1.1] {
                b.stick(v(x, -1.0, 4.6), tip, 0.26, 0.0, dark);
            }
            b.stick(v(0.0, 2.6, 5.9), tip, 0.1, 0.0, dark);
            b.stick(v(0.0, -2.2, 1.6), v(0.0, -5.6, 8.0), 0.2, 0.0, dark);
            b.stick(v(0.0, -8.9, 3.2), v(0.0, -8.9, 11.3), 0.07, 0.0, [70, 60, 50, 0]);
            b.block(v(-0.8, -9.6, 2.0), v(0.8, -8.2, 3.3), [186, 150, 102, 0]);
            let wheel: Vec<Vec3> = [(1.5, 0.0), (0.75, 1.3), (-0.75, 1.3), (-1.5, 0.0), (-0.75, -1.3), (0.75, -1.3)].map(|(y, z)| v(-2.1, y, 2.6 + z)).to_vec();
            b.face(&wheel, dark);
        }),
    ]
}
