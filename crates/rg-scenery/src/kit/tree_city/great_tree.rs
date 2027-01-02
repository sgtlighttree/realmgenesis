//! The one giant tree of a tree city: about 300 m high and 400 m wide.

use super::*;
use crate::kit::builder::{v, LIT};
use std::f32::consts::PI;

/// The pale, honey-colored wood of the galleries.
const HONEY: Color = [186, 154, 114, 0];
const FUNGUS: Color = [196, 150, 96, 0];
const OLD_GOLD: Color = [126, 116, 68, 0];

const RIBS: u32 = 9;
/// Where the trunk ends and only boughs go on.
const FORK: f32 = 142.0;
const BOUGHS: u32 = 9;

fn sin(a: f32) -> f32 {
    (a as f64).sin_det() as f32
}

/// The trunk's middle at height `z`: it leans and bends a little.
fn heart(z: f32) -> Vec2 {
    let t = z.max(0.0) / FORK;
    Vec2::new(9.0 * sin(2.6 * t), -8.0 * t * t)
}

/// The trunk's radius without its ribs: wide at the foot, and again where the boughs begin.
fn girth(z: f32) -> f32 {
    let t = (z / FORK).clamp(0.0, 1.0);
    29.0 + 31.0 * (-(z as f64) / 21.0).exp_det().min(1.25) as f32 + 9.0 * t * t * t
}

/// How far the ribs have wound around the trunk at height `z`.
fn wind(z: f32) -> f32 {
    0.0075 * z
}

/// The bark at angle `a` and height `z`: round ribs with sharp folds between them, like stems that
/// have grown together.
fn bark(a: f32, z: f32) -> Vec2 {
    let u = (a - wind(z)) * RIBS as f32 / TAU;
    let (rib, f) = (u.floor(), u - u.floor());
    let strong = 0.7 + 0.6 * chance(rib.rem_euclid(RIBS as f32) as u32, 1);
    let deep = 0.17 + 0.2 * (girth(z) - 29.0).max(0.0) / 31.0;
    heart(z) + round(a) * girth(z) * (1.0 + deep * strong * (sin(PI * f) - 0.7))
}

fn trunk(b: &mut Builder) {
    const SIDES: u32 = RIBS * 4;
    let heights = [-22.0, 0.0, 7.0, 15.0, 26.0, 42.0, 62.0, 94.0, 120.0, FORK];
    for (k, z) in heights.windows(2).enumerate() {
        for i in 0..SIDES {
            // The corners wind up the trunk with the ribs, so that the folds stay sharp.
            let at = |i: u32, z: f32| bark(i as f32 * TAU / SIDES as f32 + wind(z) + 1e-4, z).extend(z);
            let fold = if i % 4 == 0 || i % 4 == 3 { 0.84 } else { 1.0 };
            let color = shade(BARK, fold * (0.94 + 0.12 * chance(i * 16 + k as u32, 3)));
            b.face(&[at(i, z[0]), at(i + 1, z[0]), at(i + 1, z[1])], color);
            b.face(&[at(i, z[0]), at(i + 1, z[1]), at(i, z[1])], color);
        }
    }
    // A root runs out from the foot of every rib.
    for k in 0..RIBS {
        let a = (k as f32 + 0.5) * TAU / RIBS as f32;
        let long = 104.0 + 46.0 * chance(k, 6);
        let bend = 0.7 * (chance(k, 7) - 0.5);
        let line = [(46.0, 20.0, 13.0, 0.0), (66.0, 6.0, 10.5, 0.15), (88.0, -1.0, 7.0, 0.7), (0.5 * (88.0 + long), -5.0, 5.0, 0.6), (long, -17.0, 3.0, 1.0)]
            .map(|(r, z, wide, t)| ((round(a + bend * t) * r).extend(z), wide));
        limb(b, &line, 5, shade(BARK, 0.9 + 0.1 * chance(k, 8)));
    }
}

/// A row of tall arches along the trunk from angle `a0` to `a1`, on the floor at height `z`.
fn gallery(b: &mut Builder, (a0, a1): (f32, f32), z: f32, high: f32) {
    let n = ((a1 - a0) * girth(z) / 5.8) as u32;
    // `t` along the row, `up` above its floor, `off` the bark. Its ends sink into the trunk.
    let p = |t: f32, up: f32, off: f32| {
        let a = a0 + (a1 - a0) * t;
        let sink = 4.0 * (1.0 - (t * (1.0 - t) * 14.0).min(1.0));
        (bark(a, z + up) + round(a) * (off - sink)).extend(z + up)
    };
    for k in 0..n {
        let (s, t) = (k as f32 / n as f32, (k + 1) as f32 / n as f32);
        b.face(&[p(s, 0.0, 1.6), p(t, 0.0, 1.6), p(t, high, 1.6), p(s, high, 1.6)], HONEY);
        b.face(&[p(s, high, 3.0), p(t, high, 3.0), p(t, high + 1.8, -1.0)], PALE);
        b.face(&[p(s, high, 3.0), p(t, high + 1.8, -1.0), p(s, high + 1.8, -1.0)], PALE);
        let q = |f: f32, up: f32| p(s + (t - s) * f, up * high, 2.1);
        // In triangles: the trunk swells, so the five corners aren't in one plane.
        let (left, right, tip) = ([q(0.2, 0.04), q(0.2, 0.62)], [q(0.8, 0.04), q(0.8, 0.62)], q(0.5, 0.9));
        for pane in [[left[0], right[0], right[1]], [left[0], right[1], left[1]], [left[1], right[1], tip]] {
            b.face(&pane, LIT);
        }
    }
}

/// A big oval window in a thick rim: `half` is its size to the side and up, `a` where it looks.
fn window(b: &mut Builder, at: Vec3, a: f32, half: Vec2) {
    const SIDES: u32 = 10;
    let (out, side) = (round(a).extend(0.0), round(a + 0.5 * PI).extend(0.0));
    let p = |k: u32, size: f32, off: f32| {
        let r = round(k as f32 * TAU / SIDES as f32) * half * size;
        at + side * r.x + Vec3::Z * r.y + out * off
    };
    let thick = 0.13 * half.y;
    for k in 0..SIDES {
        b.face(&[p(k, 1.25, -thick), p(k + 1, 1.25, -thick), p(k + 1, 1.12, thick), p(k, 1.12, thick)], shade(HONEY, 0.85));
        b.face(&[p(k, 1.12, thick), p(k + 1, 1.12, thick), p(k + 1, 0.95, 0.0), p(k, 0.95, 0.0)], PALE);
    }
    let glass: Vec<Vec3> = (0..SIDES).map(|k| p(k, 0.95, 0.0)).collect();
    b.face(&glass, LIT);
    // Its bars.
    let mut bar = |from: Vec2, to: Vec2, w: Vec2| {
        let q = |r: Vec2| at + side * (r.x * half.x) + Vec3::Z * (r.y * half.y) + out * 0.4;
        b.face(&[q(from - w), q(to - w), q(to + w), q(from + w)], WOOD);
    };
    bar(Vec2::new(-0.93, -0.2), Vec2::new(0.93, -0.2), Vec2::new(0.0, 0.03));
    bar(Vec2::new(-0.33, -0.88), Vec2::new(-0.33, 0.88), Vec2::new(-0.03, 0.0));
    bar(Vec2::new(0.33, -0.88), Vec2::new(0.33, 0.88), Vec2::new(-0.03, 0.0));
}

/// The living trunk swells into a bulb, a room with a big window. `half` as in `window`.
fn bulb(b: &mut Builder, a: f32, z: f32, half: Vec2) {
    const SIDES: u32 = 10;
    let out = round(a).extend(0.0);
    let side = round(a + 0.5 * PI).extend(0.0);
    let at = (heart(z) + round(a) * (1.02 * girth(z) + 0.55 * half.x)).extend(z);
    // Rings from the trunk to the window; below it runs out long, like a drop.
    let rings = [(2.15, -1.25), (1.75, -0.62), (1.42, -0.2), (1.15, 0.0)];
    let p = |k: u32, (size, off): (f32, f32)| {
        let r = round(k as f32 * TAU / SIDES as f32) * half * size;
        let drop = if r.y < 0.0 { 1.0 + 0.5 * (size - 1.15) } else { 1.0 };
        at + side * r.x + Vec3::Z * r.y * drop + out * off * half.x
    };
    for (i, w) in rings.windows(2).enumerate() {
        for k in 0..SIDES {
            let color = shade(BARK, 0.98 + 0.05 * i as f32 + 0.08 * chance(k + 16 * i as u32, z as u32));
            b.face(&[p(k, w[0]), p(k + 1, w[0]), p(k + 1, w[1])], color);
            b.face(&[p(k, w[0]), p(k + 1, w[1]), p(k, w[1])], color);
        }
    }
    window(b, at, a, half);
}

/// A pavilion with a steep roof that swings out at the eaves.
fn pavilion(b: &mut Builder, at: Vec3, r: f32) {
    b.drum(at, 0.72 * r, 0.72 * r, 0.9 * r, 5, false, LIT);
    b.drum(at + Vec3::Z * 0.8 * r, 1.25 * r, 0.6 * r, 0.75 * r, 5, false, DARK_ROOF);
    b.cone(at + Vec3::Z * 1.5 * r, 0.68 * r, 1.9 * r, 5, shade(DARK_ROOF, 1.1));
}

/// A tuft of leaves: a low, crooked tent over `rim.len()` corners, which leans towards `a`.
fn tuft(b: &mut Builder, at: Vec3, size: f32, (a, lean): (f32, f32), key: u32, color: Color) {
    let r = |i: u32, salt| chance(key * 6 + i, salt);
    let sides = if r(5, 41) < 0.75 { 4 } else { 5 };
    let rim: Vec<Vec3> = (0..sides)
        .map(|i| {
            let p = round((i as f32 + 0.8 * r(i, 40)) * TAU / sides as f32 + a) * size * (0.65 + 0.6 * r(i, 41));
            at + p.extend(-lean * p.dot(round(a)) - 0.25 * size * r(i, 42))
        })
        .collect();
    let top = at + (round(a + 6.0 * r(0, 43)) * 0.3 * size).extend(0.24 * size);
    for i in 0..rim.len() {
        b.face(&[rim[i], rim[(i + 1) % rim.len()], top], shade(color, 0.86 + 0.28 * r(i as u32, 45)));
    }
    let below: Vec<Vec3> = rim.iter().rev().copied().collect();
    b.face(&below, shade(color, 0.66));
}

/// A closed round puff of leaves, flat below; `r` is its radius.
struct Puff {
    at: Vec3,
    r: f32,
    key: u32,
    color: Color,
}

impl Puff {
    /// A little too strict, so that it never says yes wrongly.
    fn holds(&self, p: Vec3) -> bool {
        ((p - self.at - Vec3::Z * 0.12 * self.r) / (v(0.7, 0.7, 0.36) * self.r)).length_squared() < 1.0
    }

    /// Without the faces that lie inside one of the `others`: nobody sees them.
    fn draw(&self, b: &mut Builder, others: &[&Puff]) {
        let sides = if self.r > 11.4 { 6 } else { 5 };
        let ring = |k: u32, wide: f32, z: f32, half: f32| {
            let k = k % sides;
            let lump = 0.93 + 0.14 * chance(self.key * 6 + k, 60 + (2.0 * half) as u32);
            self.at + (round((k as f32 + half) * TAU / sides as f32 + self.key as f32) * self.r * wide * lump).extend(self.r * z)
        };
        let low = |k| ring(k, 0.96, -0.26, 0.0);
        let high = |k| ring(k, 0.72, 0.42, 0.5);
        let mut add = |face: &[Vec3], light: f32| {
            if !others.iter().any(|o| face.iter().all(|&p| o.holds(p))) {
                b.face(face, shade(self.color, light));
            }
        };
        for k in 0..sides {
            add(&[low(k), low(k + 1), high(k)], 0.82);
            add(&[low(k + 1), high(k + 1), high(k)], 0.94);
            add(&[high(k), high(k + 1), self.at + Vec3::Z * 0.8 * self.r], 1.08);
        }
        let below: Vec<Vec3> = (0..sides).rev().map(low).collect();
        add(&below, 0.64);
    }
}

/// A billowing cloud of `n` puffs, `size` its radius: a big one in the middle with a small one on
/// top, and others around them.
fn cloud(puffs: &mut Vec<Puff>, at: Vec3, size: f32, n: u32, key: u32, color: Color) {
    for i in 0..n {
        let r = |salt| chance(key * 8 + i, salt);
        let (out, up, wide) = match i {
            0 => (0.0, 0.22, 0.56),
            1 => (0.3, 0.58, 0.34 + 0.1 * r(49)),
            _ => (0.55 + 0.3 * r(47), 0.3 * r(48) - 0.16, 0.34 + 0.2 * r(49)),
        };
        let a = 2.4 * i as f32 + 0.8 * r(46) + key as f32;
        puffs.push(Puff {
            at: at + (round(a) * size * out).extend(size * up),
            r: size * wide,
            key: key * 8 + i,
            color: shade(color, 0.94 + 0.42 * up + 0.08 * r(39)),
        });
    }
}

/// The color of a cloud: teal to deep green, and dull gold for a few small ones.
fn leaf_color(key: u32, small: bool) -> Color {
    let r = chance(key, 22);
    if small && r < 0.1 {
        OLD_GOLD
    } else {
        let green = chance(key, 23);
        shade([(58.0 - 12.0 * green) as u8, 118, (108.0 - 28.0 * green) as u8, 30], 0.84 + 0.2 * chance(key, 24))
    }
}

/// Trees with flat tops, flowers and pavilions, `n` of them, where `at` says (0 to 1 both ways).
fn garden(b: &mut Builder, n: u32, salt: u32, at: impl Fn(f32, f32) -> Vec3) {
    for k in 0..n {
        let r = |s| chance(k + 64 * salt, s);
        let p = at((k as f32 + 0.2 + 0.6 * r(50)) / n as f32, r(51));
        match k % 4 {
            1 => pavilion(b, p, 4.0 + 1.6 * r(52)),
            3 => b.blob(p + Vec3::Z * 1.5, v(3.4, 3.4, 2.4), 5, false, if r(53) < 0.5 { BLOOM } else { GARDEN }),
            _ => {
                let high = 6.0 + 4.0 * r(54);
                b.stick(p, p + Vec3::Z * high, 0.7, 0.4, WOOD);
                tuft(b, p + Vec3::Z * high, 6.0 + 3.0 * r(55), (6.0 * r(56), 0.0), k + 977 * salt, GARDEN);
            }
        }
    }
}

/// A handrail over the edge from `p` to `q`, seen from both sides.
fn rail(b: &mut Builder, p: Vec3, q: Vec3) {
    let (low, high) = (Vec3::Z * 1.3, Vec3::Z * 2.0);
    b.face(&[p + low, q + low, q + high, p + high], WOOD);
    b.face(&[q + low, p + low, p + high, q + high], WOOD);
    b.face(&[p, p.lerp(q, 0.06), p.lerp(q, 0.06) + high, p + high], WOOD);
}

/// A balcony that grows out of the trunk like a bracket fungus: its middle is at angle `a`, it
/// reaches `half` to both sides and `wide` out, and has `floors` rows of arches behind it.
fn shelf(b: &mut Builder, (a, half): (f32, f32), z: f32, wide: f32, floors: u32) {
    let steps = 5 + (wide / 5.5) as u32;
    // Half an ellipse: `out` is 0 at the trunk and 1 at the rim.
    let at = |t: f32, out: f32| {
        let turn = round(PI * t);
        let a = a - half * turn.x;
        let rim = heart(z) + round(a) * (girth(z) + wide * turn.y * (1.0 + 0.1 * sin(9.0 * a)));
        (bark(a, z) - round(a) * 4.0).lerp(rim, out)
    };
    let thin = 1.0 + 0.02 * wide;
    for k in 0..steps {
        let (s, t) = (k as f32 / steps as f32, (k + 1) as f32 / steps as f32);
        // Between two lines along the shelf, each with how far out it is and how deep under the floor.
        let strip = |b: &mut Builder, (o0, d0): (f32, f32), (o1, d1): (f32, f32), color| {
            // Towards its ends the shelf gets thinner.
            let p = |t: f32, out: f32, deep: f32| at(t, out).extend(z - deep * (0.3 + 0.7 * sin(PI * t)));
            b.face(&[p(s, o0, d0), p(t, o0, d0), p(t, o1, d1)], color);
            b.face(&[p(s, o0, d0), p(t, o1, d1), p(s, o1, d1)], color);
        };
        // From the rim inwards: the floor, a pale edge, and below a smooth curve down to the trunk.
        strip(b, (1.0, 0.0), (0.0, 0.0), FLOOR);
        strip(b, (1.0, thin), (1.0, 0.0), PALE);
        strip(b, (0.62, thin + 0.07 * wide), (1.0, thin), shade(HONEY, 0.95));
        strip(b, (0.0, 0.62 * wide), (0.62, thin + 0.07 * wide), shade(BARK, 1.05));
        rail(b, at(s, 0.985).extend(z), at(t, 0.985).extend(z));
    }
    for t in [0.4, 0.6] {
        b.stick(at(t, 0.1).extend(z - 0.66 * wide), at(t, 0.84).extend(z - thin - 0.02 * wide), 1.7, 0.8, WOOD);
    }
    for floor in 0..floors {
        let half = half * (0.86 - 0.14 * floor as f32);
        gallery(b, (a - half, a + half), z + 11.3 * floor as f32, 9.5);
    }
    garden(b, (wide * half / 7.0) as u32, z as u32, |s, out| at(0.16 + 0.68 * s, 0.62 + 0.24 * out).extend(z));
}

/// A walk along a bent line, with a rail on both sides.
fn walk(b: &mut Builder, line: &[Vec3], wide: f32) {
    let edge = |k: usize, side: f32| {
        let along = line[(k + 1).min(line.len() - 1)] - line[k.saturating_sub(1)];
        line[k] + Vec3::new(along.y, -along.x, 0.0).normalize() * side * 0.5 * wide
    };
    for k in 0..line.len() - 1 {
        let [p, q, r, s] = [edge(k, 1.0), edge(k + 1, 1.0), edge(k + 1, -1.0), edge(k, -1.0)];
        b.face(&[p, q, r, s], FLOOR);
        let deep = Vec3::Z * 1.2;
        b.face(&[s - deep, r - deep, q - deep, p - deep], HONEY);
        b.face(&[p - deep, q - deep, q, p], PALE);
        b.face(&[r - deep, s - deep, s, r], PALE);
        rail(b, p, q);
        rail(b, r, s);
    }
}

/// A round terrace far out on a bough.
fn nest(b: &mut Builder, at: Vec3, r: f32, salt: u32) {
    const SIDES: u32 = 11;
    let rim = |k: u32, out: f32, z: f32| {
        let a = k as f32 * TAU / SIDES as f32;
        at + (round(a) * r * out * (1.0 + 0.08 * sin(3.0 * a + salt as f32))).extend(z)
    };
    let floor: Vec<Vec3> = (0..SIDES).map(|k| rim(k, 1.0, 0.0)).collect();
    b.face(&floor, FLOOR);
    for k in 0..SIDES {
        b.face(&[rim(k, 1.0, -1.2), rim(k + 1, 1.0, -1.2), rim(k + 1, 1.0, 0.0), rim(k, 1.0, 0.0)], PALE);
        b.face(&[rim(k, 0.3, -0.55 * r), rim(k + 1, 0.3, -0.55 * r), rim(k + 1, 1.0, -1.2), rim(k, 1.0, -1.2)], HONEY);
        rail(b, rim(k, 0.98, 0.0), rim(k + 1, 0.98, 0.0));
    }
    pavilion(b, at, 0.42 * r);
    garden(b, 2, salt, |s, _| at + (round(s * TAU + 1.0) * 0.72 * r).extend(0.0));
}

/// Bracket fungus on the bark, one above the other.
fn fungus(b: &mut Builder, a: f32, z: f32) {
    for k in 0..3u32 {
        let r = |salt| chance(k + z as u32 * 8, salt);
        let (a, z, wide) = (a + 0.16 * (r(60) - 0.5), z + 4.6 * k as f32, 8.5 - 1.3 * k as f32 + 2.0 * r(61));
        let foot = bark(a, z) - round(a) * 2.0;
        let rim = |i: u32| (foot + round(a + (i as f32 / 5.0 - 0.5) * PI) * wide).extend(z);
        for i in 0..5 {
            b.face(&[rim(i), rim(i + 1), foot.extend(z + 2.2)], if i % 2 == 0 { FUNGUS } else { shade(FUNGUS, 1.1) });
            b.face(&[rim(i + 1), rim(i), foot.extend(z - 3.4)], PALE);
        }
    }
}

/// A bough that forks twice; `level` 0 is the thickest. It rises, and its end hangs down a little.
struct Bough {
    foot: Vec3,
    a: f32,
    long: f32,
    rise: f32,
    wide: f32,
    level: u32,
    key: u32,
}

impl Bough {
    fn at(&self, t: f32) -> Vec3 {
        let bend = 0.9 * (chance(self.key, 20) - 0.5);
        let a = self.a + bend * t + 0.12 * sin(7.0 * t + self.key as f32);
        self.foot + (round(a) * self.long * t).extend(self.rise * (2.9 * t - 2.1 * t * t))
    }

    fn radius(&self, t: f32) -> f32 {
        self.wide * (1.0 - 0.8 * t)
    }

    /// Draws the wood and adds its leaves to `puffs`.
    fn grow(&self, b: &mut Builder, puffs: &mut Vec<Puff>) {
        let r = |salt| chance(self.key, salt);
        let (steps, sides) = [(6, 5), (2, 3), (1, 3)][self.level as usize];
        let line: Vec<(Vec3, f32)> = (0..=steps).map(|k| k as f32 / steps as f32).map(|t| (self.at(t), self.radius(t))).collect();
        limb(b, &line, sides, shade(BARK, 0.92 + 0.1 * r(21)));

        let (size, n) = [(25.0, 7), (24.0, 5), (20.0, 5 - self.key % 2)][self.level as usize];
        cloud(puffs, self.at(1.0) + Vec3::Z * 3.0, size * (0.85 + 0.35 * r(24)), n, self.key, leaf_color(self.key, self.level == 2));
        if self.level == 1 {
            cloud(puffs, self.at(0.55) + Vec3::Z * 9.0, 19.0, 3, self.key + 5000, leaf_color(self.key, false));
        }
        let forks: &[f32] = [&[0.4, 0.58, 0.74, 0.88][..], &[0.45, 0.78], &[]][self.level as usize];
        for (i, &t) in forks.iter().enumerate() {
            let key = self.key * 5 + i as u32 + 1;
            let side = if (i as u32 + self.key).is_multiple_of(2) { 1.0 } else { -1.0 };
            Bough {
                foot: self.at(t),
                a: self.a + side * (0.6 + 0.6 * chance(key, 25)),
                long: self.long * (0.44 + 0.2 * chance(key, 26)),
                rise: self.long * (0.02 + 0.2 * chance(key, 27)),
                wide: 0.62 * self.radius(t),
                level: self.level + 1,
                key,
            }
            .grow(b, puffs);
        }
    }

    /// The bough swells into a room with a window on both sides.
    fn bulb(&self, b: &mut Builder, t: f32) {
        let r = self.radius(t);
        let line = [(-1.0, 0.8), (-0.55, 1.45), (0.0, 1.75), (0.55, 1.45), (1.0, 0.8)].map(|(s, wide)| (self.at(t + 0.13 * s) - Vec3::Z * 0.3 * r * (1.0 - s * s), wide * r));
        limb(b, &line, 8, shade(BARK, 1.06));
        let along = self.at(t + 0.05) - self.at(t - 0.05);
        let out = Vec2::new(along.y, -along.x).normalize();
        for (side, turn) in [(1.0, -0.5 * PI), (-1.0, 0.5 * PI)] {
            window(b, line[2].0 + (out * side * 1.72 * r).extend(0.0), self.a + turn, Vec2::new(0.85, 0.7) * r);
        }
    }
}

pub fn great_tree(b: &mut Builder) {
    trunk(b);
    // Angle and half its width, height, how far out, rows of arches.
    for (a, half, z, wide, floors) in [
        (-1.35, 1.2, 30.0, 44.0, 1),
        (1.25, 1.1, 37.0, 36.0, 1),
        (2.95, 0.9, 51.0, 38.0, 1),
        (-0.3, 0.8, 62.0, 34.0, 1),
        (1.6, 0.9, 77.0, 30.0, 1),
        (-2.15, 0.85, 80.0, 38.0, 1),
        (0.35, 0.85, 100.0, 32.0, 1),
        (-1.5, 0.75, 111.0, 27.0, 1),
    ] {
        shelf(b, (a, half), z, wide, floors);
    }
    for (a, z, wide, high) in [(-1.5, 59.0, 11.0, 8.5), (2.75, 79.0, 9.0, 7.5), (-0.55, 87.0, 9.0, 8.0), (0.45, 62.0, 7.5, 9.0), (-2.2, 50.0, 5.5, 6.0)] {
        bulb(b, a, z, Vec2::new(wide, high));
    }
    // Stairs around the trunk from shelf to shelf.
    for (a0, a1, z0, z1) in [(-0.3, 0.45, 30.0, 37.0), (0.8, 0.5, 77.0, 100.0)] {
        let line: Vec<Vec3> = (0..=5).map(|k| k as f32 / 5.0).map(|t| (a0 + (a1 - a0) * t, z0 + (z1 - z0) * t)).map(|(a, z)| (heart(z) + round(a) * (1.1 * girth(z) + 6.0)).extend(z)).collect();
        walk(b, &line, 5.0);
    }
    for (a, z) in [(0.1, 42.0), (2.2, 94.0), (-1.1, 86.0)] {
        fungus(b, a, z);
    }
    let mut puffs = Vec::new();
    for k in 0..BOUGHS {
        // Every third one goes up to the top of the crown.
        let steep = k % 3 == 1;
        let a = (k as f32 + 0.5 * chance(k, 30)) * TAU / BOUGHS as f32;
        let z = 112.0 + 16.0 * chance(k, 31) + if steep { 10.0 } else { 0.0 };
        let (long, rise) = if steep { (70.0 + 24.0 * chance(k, 32), 120.0 + 16.0 * chance(k, 33)) } else { (108.0 + 18.0 * chance(k, 32), 36.0 + 50.0 * chance(k, 33)) };
        let bough = Bough { foot: (heart(z) + round(a) * if steep { 12.0 } else { 19.0 }).extend(z), a, long, rise, wide: if steep { 9.5 } else { 13.5 }, level: 0, key: k + 1 };
        bough.grow(b, &mut puffs);
        match k {
            0 | 5 => nest(b, bough.at(0.36) + Vec3::Z * (bough.radius(0.36) + 2.0), 15.0, k),
            2 => bough.bulb(b, 0.36),
            _ => {}
        }
    }
    // Leaves over the middle, where the boughs leave a gap.
    for k in 0..11u32 {
        let out = 62.0 * ((k as f32 + 0.5) / 11.0).sqrt();
        let at = (heart(FORK) + round(2.4 * k as f32) * out).extend(246.0 - 0.012 * out * out + 22.0 * (chance(k, 34) - 0.5));
        cloud(&mut puffs, at, 23.5, 5, 7000 + k, leaf_color(7000 + k, false));
    }
    for puff in &puffs {
        let near = |o: &&Puff| !std::ptr::eq(*o, puff) && o.at.distance(puff.at) < o.r + puff.r;
        puff.draw(b, &puffs.iter().filter(near).collect::<Vec<_>>());
    }
    // The doors at its foot.
    for k in [0u32, 3, 6] {
        let a = (k as f32 + 0.5) * TAU / RIBS as f32 - 1.2;
        let p = |a: f32, z: f32| (bark(a, z) + round(a) * 1.8).extend(z);
        b.face(&[p(a - 0.09, 0.0), p(a + 0.09, 0.0), p(a + 0.09, 9.0), p(a, 13.0), p(a - 0.09, 9.0)], LIT);
    }
}
