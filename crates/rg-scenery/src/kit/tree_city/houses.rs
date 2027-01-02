//! The houses and towers of a tree city. Who lives here has wings: balconies are for landing, and parts
//! of the steep roofs stand open. Rooms are swellings of living trunks, with large round windows.

use super::*;
use crate::kit::builder::{v, LIT};

const PLASTER: Color = [232, 218, 190, 0];
const STONE: Color = [212, 204, 186, 0];
const TIMBER: Color = [120, 92, 70, 0];
const TRUNK: Color = [158, 134, 108, 0];
const BEAM: Color = [134, 104, 76, 0];
const BRASS: Color = [196, 158, 96, 0];
const AWNING: Color = [196, 104, 76, 0];
/// The cap of a mushroom; like every roof it takes the tint of its house.
const CAP: Color = [140, 104, 76, 200];
/// Leaves take their green, teal or gold from the tint.
const LEAF: Color = [104, 140, 74, 170];

/// A ring of a round shape: how wide, how high up, around which middle and turned how far.
#[derive(Clone, Copy)]
struct Ring {
    r: f32,
    z: f32,
    middle: Vec2,
    turn: f32,
}

/// Rings right above each other: (how wide, how high up).
fn rings<const N: usize>(middle: Vec2, all: [(f32, f32); N]) -> [Ring; N] {
    all.map(|(r, z)| Ring { r, z, middle, turn: 0.0 })
}

/// Rings of a living trunk: (x, y, how wide, how high up, turned how far).
fn grown<const N: usize>(all: [(f32, f32, f32, f32, f32); N]) -> [Ring; N] {
    all.map(|(x, y, r, z, turn)| Ring { r, z, middle: Vec2::new(x, y), turn })
}

/// Corner `k` of a ring with `sides` corners; side 0, from corner 0 to 1, looks to the street.
fn corner(ring: Ring, sides: u32, k: u32) -> Vec3 {
    let a = ((k % sides) as f32 - 0.5) / sides as f32 - 0.25;
    (ring.middle + round(a * TAU + ring.turn) * ring.r).extend(ring.z)
}

/// A flat floor that fills a ring.
fn lid(b: &mut Builder, ring: Ring, sides: u32, color: Color) {
    let points: Vec<Vec3> = (0..sides).map(|k| corner(ring, sides, k)).collect();
    b.face(&points, color);
}

/// A round shape from ring to ring, upwards on its outside. A last ring of width 0 is a tip.
fn turned(b: &mut Builder, sides: u32, rings: &[Ring], color: Color) {
    for pair in rings.windows(2) {
        let (low, high) = (|k| corner(pair[0], sides, k), |k| corner(pair[1], sides, k));
        for k in 0..sides {
            if pair[1].r == 0.0 {
                b.face(&[low(k), low(k + 1), high(k)], color);
            } else if pair[0].turn == pair[1].turn {
                b.face(&[low(k), low(k + 1), high(k + 1), high(k)], color);
            } else {
                // Twisted: two faces that catch the light like bark.
                b.face(&[low(k), low(k + 1), high(k)], shade(color, 0.93));
                b.face(&[low(k + 1), high(k + 1), high(k)], color);
            }
        }
    }
}

/// A place on a wall: along the wall (to the right, seen from outside) and up it.
struct Spot {
    at: Vec3,
    along: Vec3,
    up: Vec3,
}

/// The middle of side `k` of a round wall between two rings, at height `z`.
fn spot(sides: u32, k: u32, low: Ring, high: Ring, z: f32) -> Spot {
    let at = |k, ring| corner(ring, sides, k);
    let (foot, top) = (at(k, low).midpoint(at(k + 1, low)), at(k, high).midpoint(at(k + 1, high)));
    let t = (z - low.z) / (high.z - low.z);
    Spot { at: foot.lerp(top, t), along: (at(k + 1, low) - at(k, low)).normalize(), up: (top - foot).normalize() }
}

/// A lit arch whose foot is at the spot.
fn arch(b: &mut Builder, s: &Spot, wide: f32, high: f32) {
    let (foot, side, up) = (s.at + s.along.cross(s.up) * 0.07, s.along * 0.5 * wide, s.up * high);
    b.face(&[foot - side, foot + side, foot + side + up * 0.68, foot + up, foot - side + up * 0.68], LIT);
}

/// A round or oval window around the spot, in a thick rim.
fn porthole(b: &mut Builder, s: &Spot, half: Vec2) {
    const SIDES: u32 = 8;
    let disc = |b: &mut Builder, size: f32, out: f32, color| {
        let points: Vec<Vec3> = (0..SIDES)
            .map(|k| {
                let p = round((k as f32 + 0.5) / SIDES as f32 * TAU) * half * size;
                s.at + s.along.cross(s.up) * out + s.along * p.x + s.up * p.y
            })
            .collect();
        b.face(&points, color);
    };
    disc(b, 1.22, 0.07, BRASS);
    disc(b, 1.0, 0.16, LIT);
}

/// A balcony like half a plate in front of a wall at `middle`, towards the angle `look`, on a bracket
/// that runs down to the wall.
fn balcony(b: &mut Builder, middle: Vec2, look: f32, half: Vec2, (z, drop): (f32, f32), steps: u32, rail: bool) {
    let (out, side) = (round(look), round(look).perp());
    let at = |k: u32, z: f32| {
        let p = round((k as f32 / steps as f32 - 0.5) * 0.5 * TAU);
        (middle + out * p.x * half.y + side * p.y * half.x).extend(z)
    };
    let floor: Vec<Vec3> = (0..=steps).map(|k| at(k, z)).collect();
    b.face(&floor, FLOOR);
    for k in 0..steps {
        b.face(&[at(k, z - 0.45), at(k + 1, z - 0.45), at(k + 1, z), at(k, z)], PALE);
        b.face(&[at(k + 1, z - 0.45), at(k, z - 0.45), middle.extend(z - drop)], shade(BEAM, if k % 2 == 0 { 0.9 } else { 0.78 }));
        if rail {
            b.face(&[at(k, z + 0.6), at(k + 1, z + 0.6), at(k + 1, z + 1.0), at(k, z + 1.0)], BEAM);
            b.face(&[at(k + 1, z + 0.6), at(k, z + 0.6), at(k, z + 1.0), at(k + 1, z + 1.0)], BEAM);
        }
    }
}

/// A round floor through a trunk, on a bracket all around.
fn walkway(b: &mut Builder, middle: Vec2, sides: u32, (r, z): (f32, f32), drop: f32, rail: bool) {
    let [low, high, rail0, rail1] = rings(middle, [(0.97 * r, z - 0.6), (r, z), (r, z + 0.65), (r, z + 1.1)]);
    lid(b, high, sides, FLOOR);
    turned(b, sides, &[low, high], PALE);
    for k in 0..sides {
        let color = shade(BEAM, if k % 2 == 0 { 0.9 } else { 0.75 });
        b.face(&[corner(low, sides, k + 1), corner(low, sides, k), middle.extend(z - drop)], color);
    }
    if rail {
        turned(b, sides, &[rail0, rail1], BEAM);
    }
}

/// A roof like the cap of a mushroom, `rim` wide, its foot at height `z`; the tip leans.
fn cap(b: &mut Builder, middle: Vec2, sides: u32, (rim, z): (f32, f32), high: f32, lean: Vec2) {
    let mut roof = rings(middle, [(rim, z), (0.74 * rim, z + 0.5 * high), (0.0, z + high)]);
    roof[1].middle += lean * 0.3;
    roof[2].middle += lean;
    turned(b, sides, &roof, CAP);
}

/// A lump of leaves with few faces: five corners around, three on top, one below.
fn clump(b: &mut Builder, at: Vec3, half: Vec3, turn: f32, color: Color) {
    let salt = (at.x * 10.0 + at.y * 77.0 + at.z * 5.0) as i32 as u32;
    let low = |k: u32| {
        let k = k % 5;
        at + (round(turn + k as f32 * TAU / 5.0) * (0.85 + 0.3 * chance(k, salt))).extend(0.5 * chance(k, salt + 1) - 0.4) * half
    };
    // The corners on top stand over the sides 0, 2 and 3.
    let top = |k: u32| {
        let k = k % 3;
        at + (round(turn + [0.1, 0.45, 0.78][k as usize] * TAU) * 0.55).extend(0.75 + 0.3 * chance(k, salt + 2)) * half
    };
    for k in 0..5 {
        b.face(&[low(k + 1), low(k), at - Vec3::Z * half.z * 0.8], shade(color, 0.7));
    }
    for (k, t) in [(0, 0), (1, 1), (2, 1), (3, 2), (4, 2)] {
        b.face(&[low(k), low(k + 1), top(t)], shade(color, 0.92));
    }
    for (k, t) in [(1, 0), (3, 1), (0, 2)] {
        b.face(&[low(k), top(t + 1), top(t)], color);
    }
    b.face(&[top(0), top(1), top(2)], shade(color, 1.12));
}

/// A root that leaves a trunk at corner `k` and runs into the ground at the distance `far`.
fn root(b: &mut Builder, low: Ring, high: Ring, sides: u32, k: u32, far: f32) {
    let (foot, top) = (corner(low, sides, k), corner(low, sides, k).lerp(corner(high, sides, k), 0.75));
    let tip = (foot.truncate().normalize() * far).extend(foot.z);
    let (left, right) = (foot.lerp(corner(low, sides, k + sides - 1), 0.4), foot.lerp(corner(low, sides, k + 1), 0.4));
    b.face(&[left, tip, top], shade(TRUNK, 0.95));
    b.face(&[tip, right, top], shade(TRUNK, 0.88));
}

/// A living tree that is a home: its trunk swells around the rooms, a walkway runs around it, and four
/// limbs carry an airy crown.
fn home_tree(b: &mut Builder) {
    const SIDES: u32 = 6;
    let foot = grown([(0.0, 0.0, 6.2, -1.5, 0.0), (0.0, 0.0, 5.2, 6.2, 0.0)]);
    turned(b, SIDES, &foot, TRUNK);
    for (k, far) in [(0, 8.1), (1, 7.9), (2, 8.2), (4, 8.1)] {
        root(b, foot[0], foot[1], SIDES, k, far);
    }
    walkway(b, Vec2::ZERO, 9, (11.0, 9.0), 5.0, true);
    // The lower room swells to the front, the upper one to the side.
    let trunk = grown([
        (0.1, 0.0, 4.9, 9.0, 0.0),
        (0.6, -1.0, 6.5, 11.7, 0.25),
        (0.6, -1.0, 6.3, 15.0, 0.25),
        (-0.2, 0.3, 4.4, 17.8, 0.5),
        (-1.7, 0.7, 5.3, 19.8, 0.75),
        (-1.6, 0.7, 5.1, 22.6, 0.75),
        (0.3, 0.3, 3.3, 25.4, 1.0),
    ]);
    turned(b, SIDES, &trunk, TRUNK);
    porthole(b, &spot(SIDES, 0, foot[0], foot[1], 2.7), Vec2::new(1.9, 2.2));
    porthole(b, &spot(SIDES, 0, trunk[1], trunk[2], 13.4), Vec2::new(2.5, 1.35));
    porthole(b, &spot(SIDES, 4, trunk[4], trunk[5], 21.2), Vec2::new(1.8, 1.15));
    for (k, room, z) in [(2, 1, 11.9), (4, 1, 11.9), (1, 4, 19.9)] {
        arch(b, &spot(SIDES, k, trunk[room], trunk[room + 1], z), 1.7, 2.7);
    }
    // A landing under the upper room's window.
    let look = 0.75 + (4.0 / 6.0 - 0.25) * TAU;
    balcony(b, trunk[4].middle + round(look) * 4.2, look, Vec2::new(3.0, 2.3), (19.7, 2.2), 3, false);
    for (a, far, high, size, bend) in [(-2.5f32, 10.5, 32.0, 1.0, 0.0), (-0.6, 11.5, 34.5, 1.1, -2.0), (1.0, 9.5, 31.5, 1.0, 0.0), (2.6, 10.5, 36.0, 1.1, 0.0)] {
        let (from, tip) = (v(0.3, 0.3, 23.5), (round(a) * far).extend(high));
        if bend == 0.0 {
            limb(b, &[(from, 2.3), (tip, 0.8)], 3, shade(TRUNK, 0.92));
        } else {
            limb(b, &[(from, 2.3), (from.lerp(tip, 0.5) + Vec3::Z * bend, 1.5), (tip, 0.8)], 3, shade(TRUNK, 0.92));
        }
        clump(b, tip, v(7.6, 7.6, 4.2) * size, a, LEAF);
    }
    clump(b, v(0.6, -0.6, 39.4), v(9.2, 8.6, 5.6), 0.4, shade(LEAF, 1.1));
}

fn tree_tower(b: &mut Builder) {
    // A room swells the stem halfway up, with a landing under it.
    let stem = grown([
        (0.0, 0.0, 4.6, -2.0, 0.0),
        (0.3, 0.0, 2.5, 7.0, 0.3),
        (0.0, 0.3, 2.2, 19.5, 0.6),
        (-0.3, -0.2, 3.9, 23.0, 0.8),
        (-0.3, -0.2, 3.8, 26.2, 0.8),
        (0.0, 0.0, 2.3, 29.5, TAU / 6.0),
    ]);
    turned(b, 6, &stem, TRUNK);
    porthole(b, &spot(6, 0, stem[3], stem[4], 24.7), Vec2::new(1.35, 1.1));
    walkway(b, Vec2::new(1.5, -0.8), 6, (6.2, 21.5), 3.5, false);
    // It divides, from six sides to twelve, and carries the floor.
    let [fork, under, rim] = rings(Vec2::ZERO, [(7.0, 35.0), (12.6, 37.0), (13.0, 38.0)]);
    for k in 0..6 {
        let (low, high) = (|k| corner(stem[5], 6, k), |k| corner(fork, 12, k));
        b.face(&[low(k), low(k + 1), high(2 * k + 3), high(2 * k + 2)], TRUNK);
        b.face(&[low(k), high(2 * k + 2), high(2 * k + 1)], shade(TRUNK, 0.84));
    }
    turned(b, 12, &[fork, under], shade(TRUNK, 0.9));
    // Every second side of the rim is a row of lamps.
    for k in 0..12 {
        let p = |ring, k| corner(ring, 12, k);
        b.face(&[p(under, k), p(under, k + 1), p(rim, k + 1), p(rim, k)], if k % 2 == 0 { PALE } else { LIT });
    }
    lid(b, rim, 12, FLOOR);
    // A round hall on top, and trees beside it.
    let hall = Vec2::new(2.2, -1.5);
    turned(b, 5, &rings(hall, [(4.4, 38.0), (4.4, 41.6)]), LIT);
    cap(b, hall, 5, (6.6, 41.2), 9.2, Vec2::new(0.5, 0.3));
    clump(b, v(-5.0, 4.0, 40.4), v(7.0, 6.2, 3.2), 0.4, [104, 140, 74, 0]);
}

/// Round halls of different heights, grown together around a hollow tree.
fn tree_hall(b: &mut Builder) {
    let trunk = grown([
        (0.0, 4.0, 6.6, -1.5, 0.0),
        (0.0, 4.0, 5.0, 11.0, 0.0),
        (0.2, 3.5, 6.6, 14.0, 0.2),
        (0.2, 3.5, 6.4, 17.5, 0.2),
        (0.0, 4.0, 3.6, 21.0, 0.5),
    ]);
    turned(b, 6, &trunk, TRUNK);
    arch(b, &spot(6, 0, trunk[0], trunk[1], 6.2), 2.6, 4.2);
    porthole(b, &spot(6, 0, trunk[2], trunk[3], 15.8), Vec2::new(2.5, 1.4));
    for (x, y, z, s) in [(1.0, 2.0, 27.0, 1.05), (-7.5, 6.0, 23.5, 0.85), (8.0, 6.5, 25.0, 0.85)] {
        limb(b, &[(v(0.0, 4.0, 19.5), 2.2), (v(x, y, z), 0.9)], 3, shade(TRUNK, 0.92));
        clump(b, v(x, y, z), v(8.4, 7.2, 4.0) * s, x, LEAF);
    }
    // The front hall carries the balcony that all share.
    for (x, y, r, h, roof) in [(-9.0, 0.5, 5.0, 10.0, 6.5), (9.4, 1.0, 4.5, 13.0, 7.0), (0.0, -4.5, 6.0, 5.8, 0.0)] {
        let m = Vec2::new(x, y);
        let wall = rings(m, [(0.95 * r, -1.5), (r, 0.5 * h), (0.9 * r, h), (1.28 * r, h - 0.4)]);
        turned(b, 8, &wall[..3], PLASTER);
        if roof > 0.0 {
            turned(b, 8, &wall[2..], shade(BEAM, 0.8));
            cap(b, m, 8, (wall[3].r, wall[3].z), roof, Vec2::new(0.06 * x, 0.3));
            for k in [7, 0, 1, 3, 5] {
                arch(b, &spot(8, k, wall[1], wall[2], 0.54 * h), 1.6, 0.37 * h);
            }
        } else {
            for (k, wide) in [(7, 1.9), (0, 2.6), (1, 1.9)] {
                arch(b, &spot(8, k, wall[0], wall[1], 0.0), wide, 3.9);
            }
        }
    }
    walkway(b, Vec2::new(0.0, -3.2), 10, (9.2, 6.2), 2.2, true);
}

/// In the order of `kit::id`, after the great tree.
pub fn near() -> Vec<Model> {
    vec![
        model("Home tree", home_tree),
        model("Tree tower", tree_tower),
        model("Tree hall", tree_hall),
        model("Rope bridge", |b| {
            // One metre long: it is stretched from rim to rim, and hangs through by one metre.
            let at = |k: i32| {
                let x = k as f32 / 6.0 - 0.5;
                (x, 4.0 * x * x - 1.0)
            };
            for k in 0..6 {
                let ((x0, z0), (x1, z1)) = (at(k), at(k + 1));
                b.face(&[v(x0, -0.9, z0), v(x1, -0.9, z1), v(x1, 0.9, z1), v(x0, 0.9, z0)], FLOOR);
                b.face(&[v(x0, 0.9, z0 - 0.1), v(x1, 0.9, z1 - 0.1), v(x1, -0.9, z1 - 0.1), v(x0, -0.9, z0 - 0.1)], shade(WOOD, 0.7));
                // A rope on each side, to hold on to.
                b.face(&[v(x0, -0.9, z0 + 0.95), v(x1, -0.9, z1 + 0.95), v(x1, -0.9, z1 + 1.15), v(x0, -0.9, z0 + 1.15)], PALE);
                b.face(&[v(x1, 0.9, z1 + 0.95), v(x0, 0.9, z0 + 0.95), v(x0, 0.9, z0 + 1.15), v(x1, 0.9, z1 + 1.15)], PALE);
            }
        }),
    ]
}

fn steep_house(b: &mut Builder) {
    b.walls(v(-3.2, -3.4, -1.5), v(3.2, 4.4, 3.0), STONE);
    b.walls(v(-3.4, -3.8, 3.0), v(3.4, 4.6, 5.6), TIMBER);
    balcony(b, Vec2::new(0.0, -3.4), -0.25 * TAU, Vec2::new(3.4, 1.9), (3.1, 1.3), 4, false);
    // Half the roof's width at height `z`: steep, a little flatter at the eaves.
    let wide = |z: f32| if z < 6.4 { 3.3 + (6.4 - z) * 0.65 } else { 3.3 * (13.6 - z) / 7.2 };
    // The ridge sticks out further than the eaves, like a beak.
    let (front, back) = (|z: f32| -4.1 - 0.16 * (z - 5.0), |z: f32| 4.9 + 0.05 * (z - 5.0));
    for s in [1.0f32, -1.0] {
        // A face of the right side of the roof, mirrored for the left.
        let quad = |b: &mut Builder, c: [Vec3; 4], color| {
            if s > 0.0 { b.face(&c, color) } else { b.face(&[c[3], c[2], c[1], c[0]], color) }
        };
        for (low, high) in [(5.0, 6.4), (6.4, 13.6)] {
            let p = |y: f32, z: f32| v(s * wide(z), y, z);
            quad(b, [p(front(low), low), p(back(low), low), p(back(high), high), p(front(high), high)], DARK_ROOF);
            // What sticks out over the front, from below.
            quad(b, [p(-3.8, low), p(front(low), low), p(front(high), high), p(-3.8, high)], shade(TIMBER, 0.8));
        }
        // A large panel stands open, with its hinge near the ridge.
        let (y0, y1) = if s > 0.0 { (-3.4, 1.2) } else { (-0.6, 4.0) };
        let (hinge, sill) = (12.5, 6.9);
        let hole = |y: f32, z: f32| v(s * (wide(z) + 0.1), y, z);
        quad(b, [hole(y0, sill), hole(y1, sill), hole(y1, hinge), hole(y0, hinge)], LIT);
        let open = |y: f32| v(s * 4.5, y, 8.6);
        quad(b, [open(y0), open(y1), hole(y1, hinge), hole(y0, hinge)], shade(DARK_ROOF, 1.15));
        quad(b, [open(y1), open(y0), hole(y0, hinge), hole(y1, hinge)], shade(TIMBER, 0.85));
    }
    // The gables: a tall window to the street.
    b.face(&[v(-3.4, -3.8, 5.6), v(3.4, -3.8, 5.6), v(3.3, -3.8, 6.4), v(0.0, -3.8, 13.6), v(-3.3, -3.8, 6.4)], TIMBER);
    b.face(&[v(3.4, 4.6, 5.6), v(-3.4, 4.6, 5.6), v(-3.3, 4.6, 6.4), v(0.0, 4.6, 13.6), v(3.3, 4.6, 6.4)], TIMBER);
    b.face(&[v(-1.9, -3.87, 7.0), v(1.9, -3.87, 7.0), v(0.0, -3.87, 11.4)], LIT);
    for (x, y, z, wide, high) in [(-2.1, 3.8, 3.2, 1.5, 2.8), (0.0, 3.8, 3.2, 1.5, 2.8), (2.1, 3.8, 3.2, 1.5, 2.8), (0.0, 3.4, 0.0, 1.5, 2.4)] {
        arch(b, &Spot { at: v(x, -y, z), along: Vec3::X, up: Vec3::Z }, wide, high);
    }
    arch(b, &Spot { at: v(0.0, 4.6, 3.3), along: -Vec3::X, up: Vec3::Z }, 1.8, 2.6);
}

/// A hollow tree: it swells around its one big room.
fn trunk_house(b: &mut Builder) {
    const SIDES: u32 = 8;
    let trunk = grown([(0.0, 0.0, 4.5, -1.5, 0.0), (0.0, 0.0, 3.3, 1.9, 0.0), (0.1, 0.0, 4.1, 3.7, 0.0), (0.1, 0.0, 4.0, 6.3, 0.0), (0.5, 0.3, 1.9, 9.2, 0.4)]);
    turned(b, SIDES, &trunk, TRUNK);
    arch(b, &spot(SIDES, 0, trunk[0], trunk[1], 0.0), 1.4, 2.2);
    porthole(b, &spot(SIDES, 0, trunk[2], trunk[3], 5.2), Vec2::new(1.25, 1.0));
    balcony(b, Vec2::new(0.1, -2.6), -0.25 * TAU, Vec2::new(2.9, 2.4), (3.5, 1.5), 4, true);
    for k in [1, 3, 5, 7] {
        arch(b, &spot(SIDES, k, trunk[2], trunk[3], 3.9), 1.3, 2.1);
    }
    for (x, y, z, s) in [(0.3, 0.6, 11.0, 1.1), (2.6, -1.0, 9.0, 0.75), (-2.0, 1.4, 9.2, 0.8)] {
        clump(b, v(x, y, z), v(3.7, 3.7, 2.4) * s, x, LEAF);
    }
}

fn round_house(b: &mut Builder) {
    const SIDES: u32 = 8;
    let wall = rings(Vec2::ZERO, [(3.3, -1.5), (3.7, 3.2), (3.1, 6.2), (4.7, 5.8)]);
    turned(b, SIDES, &wall[..3], PLASTER);
    turned(b, SIDES, &wall[2..], shade(BEAM, 0.8));
    cap(b, Vec2::ZERO, SIDES, (4.7, 5.8), 4.6, Vec2::new(0.5, 0.4));
    balcony(b, Vec2::new(0.0, -2.2), -0.25 * TAU, Vec2::new(3.5, 2.5), (3.3, 1.9), 6, true);
    arch(b, &spot(SIDES, 0, wall[0], wall[1], 0.0), 1.5, 2.4);
    for k in [0, 2, 4, 6] {
        arch(b, &spot(SIDES, k, wall[1], wall[2], 3.5), 1.3, 2.2);
    }
    porthole(b, &spot(SIDES, 7, wall[0], wall[1], 1.7), Vec2::new(0.75, 0.75));
}

/// Two round floors with a balcony between them, and on top a dome of glass.
fn dome_house(b: &mut Builder) {
    const SIDES: u32 = 8;
    let wall = rings(Vec2::ZERO, [(4.1, -1.5), (3.9, 4.2), (4.3, 8.4)]);
    turned(b, SIDES, &wall, PLASTER);
    for k in [0, 1, 7] {
        arch(b, &spot(SIDES, k, wall[0], wall[1], 0.0), 1.7, 2.9);
    }
    for k in [0, 1, 2, 4, 6, 7] {
        arch(b, &spot(SIDES, k, wall[1], wall[2], 4.4), 1.8, 3.4);
    }
    walkway(b, Vec2::ZERO, SIDES, (5.3, 4.3), 1.6, true);
    let dome = rings(Vec2::ZERO, [(4.6, 8.4), (3.7, 11.0), (1.3, 12.5), (0.0, 13.3)]);
    turned(b, SIDES, &dome[..3], LIT);
    turned(b, SIDES, &dome[2..], PALE);
    // Ribs over every second edge of the glass.
    for k in [0, 2, 4, 6] {
        let out = corner(dome[0], SIDES, k).truncate().normalize();
        let (side, lift) = ((out.perp() * 0.24).extend(0.0), (out * 0.06).extend(0.06));
        for i in 0..2 {
            let (low, high) = (corner(dome[i], SIDES, k) + lift, corner(dome[i + 1], SIDES, k) + lift);
            b.face(&[low - side, low + side, high + side, high - side], PALE);
        }
    }
    // A striped awning over the door.
    for k in 0..4 {
        let (x0, x1) = (k as f32 * 1.1 - 2.2, k as f32 * 1.1 - 1.1);
        b.face(&[v(x0, -6.0, 2.5), v(x1, -6.0, 2.5), v(x1, -3.6, 3.5), v(x0, -3.6, 3.5)], if k % 2 == 0 { AWNING } else { PLASTER });
    }
}

/// They count as houses, so they stand among those (`kit::id`).
pub fn houses() -> Vec<Model> {
    vec![
        model("Steep house", steep_house),
        model("Trunk house", trunk_house),
        model("Round house", round_house),
        model("Dome house", dome_house),
    ]
}
