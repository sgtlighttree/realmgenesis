//! Modern and futuristic cities (`Style::Modern`, `Style::Future`): glass and concrete, towers whose
//! windows are bands, strips that glow.

use super::builder::{shade, v, Builder, Color, LIT, NEON};
use crate::Model;
use glam::{Vec2, Vec3};
use rg_geo::DetMath;
use std::f32::consts::TAU;

/// Glass: lit at night like every window (the alpha says so), bluish by day.
const GLASS: Color = [104, 134, 156, LIT[3]];
const SKY: Color = [132, 172, 196, LIT[3]];
const CONCRETE: Color = [196, 194, 188, 60];
const PLASTER: Color = [226, 220, 208, 30];
const ROOF: Color = [120, 122, 124, 0];
const METAL: Color = [150, 156, 162, 0];
/// The roof's tiles, which take the tint.
const TILES: Color = [150, 100, 80, 220];
const WHITE: Color = [236, 240, 242, 16];
const GARDEN: Color = [92, 148, 86, 0];

/// A strip that glows by night in its own color.
const fn neon(r: u8, g: u8, b: u8) -> Color {
    [r, g, b, NEON]
}
const TEAL: Color = neon(96, 232, 220);
const PINK: Color = neon(244, 110, 190);
const AMBER: Color = neon(255, 184, 92);
const RED: Color = neon(240, 70, 60);

fn model(name: &'static str, make: impl FnOnce(&mut Builder)) -> Model {
    let mut b = Builder::new(name);
    make(&mut b);
    b.0
}

fn round(a: f32) -> Vec2 {
    let (s, c) = (a as f64).sin_cos_det();
    Vec2::new(c as f32, s as f32)
}

/// A box's corners, counter-clockwise from the front left.
fn block(wide: f32, deep: f32) -> [Vec2; 4] {
    let (x, y) = (0.5 * wide, 0.5 * deep);
    [Vec2::new(-x, -y), Vec2::new(x, -y), Vec2::new(x, y), Vec2::new(-x, y)]
}

/// The corners of an oval.
fn oval(sides: u32, half: Vec2, turned: f32) -> Vec<Vec2> {
    (0..sides).map(|k| round((k as f32 + 0.5) * TAU / sides as f32 + turned) * half).collect()
}

/// A wall around from one outline to another.
fn skin(b: &mut Builder, low: &[Vec2], z0: f32, high: &[Vec2], z1: f32, color: Color) {
    let n = low.len();
    for k in 0..n {
        let j = (k + 1) % n;
        let (p, q, r, s) = (low[k].extend(z0), low[j].extend(z0), high[j].extend(z1), high[k].extend(z1));
        // In triangles where the wall twists.
        if (q - p).cross(s - p).normalize().dot(r - p).abs() > 0.02 {
            b.face(&[p, q, r], color);
            b.face(&[p, r, s], color);
        } else {
            b.face(&[p, q, r, s], color);
        }
    }
}

fn lid(b: &mut Builder, rim: &[Vec2], z: f32, color: Color) {
    b.face(&rim.iter().map(|p| p.extend(z)).collect::<Vec<_>>(), color);
}

/// Storeys: a band of wall and a band of glass for each of `rows`, the glass `panes` to a side (wide sides
/// first). `at(share of the height)` is the outline there.
struct Tower {
    z: (f32, f32),
    rows: u32,
    /// How much of a row is glass.
    open: f32,
    panes: [u32; 2],
    wall: Color,
    glass: Color,
}

impl Tower {
    fn build(&self, b: &mut Builder, at: impl Fn(f32) -> Vec<Vec2>) {
        let z = |t: f32| self.z.0 + (self.z.1 - self.z.0) * t;
        for row in 0..self.rows {
            let t = [row as f32, row as f32 + 1.0 - self.open, row as f32 + 1.0].map(|x| x / self.rows as f32);
            let [low, sill, top] = t.map(&at);
            skin(b, &low, z(t[0]), &sill, z(t[1]), self.wall);
            let n = low.len();
            for k in 0..n {
                let j = (k + 1) % n;
                let panes = self.panes[k % 2];
                for i in 0..panes {
                    let (f, g) = (i as f32 / panes as f32, (i + 1) as f32 / panes as f32);
                    let part = |f: f32, line: &[Vec2]| line[k].lerp(line[j], f);
                    skin_part(b, [part(f, &sill), part(g, &sill)], z(t[1]), [part(f, &top), part(g, &top)], z(t[2]), self.glass);
                }
            }
        }
    }
}

fn skin_part(b: &mut Builder, low: [Vec2; 2], z0: f32, high: [Vec2; 2], z1: f32, color: Color) {
    let (p, q, r, s) = (low[0].extend(z0), low[1].extend(z0), high[1].extend(z1), high[0].extend(z1));
    b.face(&[p, q, r], color);
    b.face(&[p, r, s], color);
}

/// In the order of `kit::id`; they count as houses.
pub fn houses() -> Vec<Model> {
    vec![
        model("Bungalow", bungalow),
        model("Row of houses", row),
        model("Apartments", apartments),
        model("Shops", shops),
        model("Office", office),
        model("Tower block", tower_block),
        model("Glass tower", glass_tower),
        model("Pod house", pod),
        model("Terraces", terraces),
        model("Fin tower", fin),
        model("Spire", spire),
        model("Disc tower", discs),
    ]
}

/// The others.
pub fn near() -> Vec<Model> {
    vec![model("TV tower", tv_tower), model("Arcology", arcology), model("Cargo ship", cargo_ship), model("Ferry", ferry)]
}

fn bungalow(b: &mut Builder) {
    let (lo, hi) = (Vec2::new(-6.5, -3.5), Vec2::new(3.5, 5.0));
    b.walls(lo.extend(-1.5), hi.extend(3.0), PLASTER);
    b.hip_roof(lo, hi, 3.0, 5.4, 0.6, TILES);
    // The garage.
    b.block(v(3.5, -2.0, -1.5), v(7.5, 4.0, 2.7), shade(PLASTER, 0.94));
    b.patch(0, 2.0, 5.5, 0.1, Vec2::new(3.0, 2.2), METAL);
    b.patch(0, 3.5, -3.8, 0.9, Vec2::new(3.0, 1.4), GLASS);
    b.patch(0, 3.5, 1.6, 0.9, Vec2::new(1.8, 1.4), GLASS);
    b.patch(0, 3.5, -1.2, 0.0, Vec2::new(1.0, 2.2), [120, 78, 58, 0]);
}

fn row(b: &mut Builder) {
    for (k, x) in [-7.5f32, 0.0, 7.5].into_iter().enumerate() {
        let wall = shade(PLASTER, [1.0, 0.9, 0.96][k]);
        b.gabled(Vec2::new(x - 3.75, -5.0), Vec2::new(x + 3.75, 5.0), 6.2, 9.2, true, wall, TILES);
        b.patch(0, 5.0, x - 1.2, 3.8, Vec2::new(2.4, 1.5), GLASS);
        b.patch(0, 5.0, x - 1.4, 0.9, Vec2::new(2.2, 1.5), GLASS);
        b.patch(0, 5.0, x + 2.0, 0.0, Vec2::new(1.1, 2.3), [[96, 60, 52, 0], [60, 84, 96, 0], [88, 92, 66, 0]][k]);
    }
}

/// Boxes on a flat roof: lifts, air conditioning.
fn machines(b: &mut Builder, at: Vec2, z: f32, size: Vec3) {
    b.block((at - 0.5 * size.truncate()).extend(z - 0.2), (at + 0.5 * size.truncate()).extend(z + size.z), shade(METAL, 0.9));
}

fn apartments(b: &mut Builder) {
    let rim = block(28.0, 12.0);
    b.walls(rim[0].extend(-1.5), rim[2].extend(0.3), shade(CONCRETE, 0.8));
    Tower { z: (0.3, 18.9), rows: 6, open: 0.52, panes: [5, 2], wall: CONCRETE, glass: GLASS }.build(b, |_| rim.to_vec());
    skin(b, &rim, 18.9, &rim, 19.7, CONCRETE);
    lid(b, &rim, 19.7, ROOF);
    machines(b, Vec2::new(-4.0, 0.0), 19.7, Vec3::new(5.0, 4.0, 2.6));
}

fn shops(b: &mut Builder) {
    let rim = block(20.0, 15.0);
    b.walls(rim[0].extend(-1.5), rim[2].extend(0.3), shade(CONCRETE, 0.7));
    Tower { z: (0.1, 4.2), rows: 1, open: 0.86, panes: [4, 2], wall: METAL, glass: GLASS }.build(b, |_| rim.to_vec());
    let wide = block(21.6, 16.6);
    skin(b, &wide, 4.2, &wide, 5.1, [200, 196, 190, 170]);
    lid(b, &[wide[3], wide[2], wide[1], wide[0]], 4.2, CONCRETE);
    lid(b, &wide, 5.1, ROOF);
    Tower { z: (5.0, 8.6), rows: 1, open: 0.5, panes: [4, 2], wall: PLASTER, glass: GLASS }.build(b, |_| block(17.0, 12.0).to_vec());
    lid(b, &block(17.0, 12.0), 8.6, ROOF);
    b.patch(0, 8.3, 0.0, 4.3, Vec2::new(9.0, 0.7), AMBER);
    machines(b, Vec2::new(4.0, 1.0), 8.6, Vec3::new(4.0, 3.0, 1.6));
}

fn office(b: &mut Builder) {
    let rim = block(27.0, 18.0);
    b.walls(rim[0].extend(-1.5), rim[2].extend(0.2), shade(CONCRETE, 0.7));
    Tower { z: (0.2, 5.2), rows: 1, open: 0.84, panes: [3, 2], wall: METAL, glass: SKY }.build(b, |_| block(25.0, 16.0).to_vec());
    lid(b, &[rim[3], rim[2], rim[1], rim[0]], 5.2, CONCRETE);
    Tower { z: (5.2, 44.0), rows: 9, open: 0.56, panes: [4, 3], wall: CONCRETE, glass: GLASS }.build(b, |_| rim.to_vec());
    skin(b, &rim, 44.0, &rim, 45.2, CONCRETE);
    lid(b, &rim, 45.2, ROOF);
    machines(b, Vec2::new(5.0, 1.0), 45.2, Vec3::new(8.0, 7.0, 3.6));
}

fn tower_block(b: &mut Builder) {
    let foot = block(31.0, 27.0);
    b.walls(foot[0].extend(-1.5), foot[2].extend(0.2), shade(CONCRETE, 0.7));
    Tower { z: (0.2, 9.0), rows: 2, open: 0.66, panes: [3, 3], wall: CONCRETE, glass: GLASS }.build(b, |_| foot.to_vec());
    lid(b, &foot, 9.0, GARDEN);
    let (low, high) = (block(23.0, 21.0), block(17.0, 15.0));
    Tower { z: (8.8, 84.0), rows: 13, open: 0.58, panes: [3, 3], wall: [204, 196, 184, 90], glass: GLASS }.build(b, |_| low.to_vec());
    lid(b, &low, 84.0, ROOF);
    Tower { z: (83.8, 104.0), rows: 4, open: 0.58, panes: [2, 2], wall: [204, 196, 184, 90], glass: GLASS }.build(b, |_| high.to_vec());
    lid(b, &high, 104.0, ROOF);
    b.stick(v(0.0, 0.0, 104.0), v(0.0, 0.0, 124.0), 0.7, 0.2, METAL);
    b.drum(v(0.0, 0.0, 123.5), 0.6, 0.6, 1.4, 4, true, RED);
}

fn glass_tower(b: &mut Builder) {
    // A square whose corners are cut more and more.
    let at = |t: f32| {
        let (half, cut) = (14.0 - 4.5 * t, 1.5 + 5.0 * t);
        let near = half - cut;
        [(-near, -half), (near, -half), (half, -near), (half, near), (near, half), (-near, half), (-half, near), (-half, -near)].map(|(x, y)| Vec2::new(x, y)).to_vec()
    };
    let foot = at(0.0);
    skin(b, &foot, -1.5, &foot, 0.5, METAL);
    Tower { z: (0.5, 168.0), rows: 17, open: 0.86, panes: [1, 1], wall: shade(METAL, 1.15), glass: SKY }.build(b, at);
    // Its crown leans to one side.
    let rim = at(1.0);
    let tip: Vec<Vec3> = rim.iter().map(|p| p.extend(176.0 + 0.7 * p.x)).collect();
    for k in 0..rim.len() {
        let j = (k + 1) % rim.len();
        b.face(&[rim[k].extend(168.0), rim[j].extend(168.0), tip[j], tip[k]], shade(SKY, 1.1));
    }
    b.face(&tip, METAL);
    b.stick(v(3.0, 0.0, 176.0), v(3.0, 0.0, 204.0), 0.8, 0.15, METAL);
}

fn pod(b: &mut Builder) {
    let ring = |r: f32| oval(10, Vec2::splat(r), 0.0);
    skin(b, &ring(3.6), -1.5, &ring(5.2), 1.4, shade(WHITE, 0.8));
    skin(b, &ring(5.2), 1.4, &ring(5.3), 3.0, GLASS);
    skin(b, &ring(5.3), 3.0, &ring(3.9), 5.2, WHITE);
    skin(b, &ring(3.9), 5.2, &ring(1.5), 6.5, WHITE);
    lid(b, &ring(1.5), 6.5, TEAL);
}

/// A rim with a garden on it: what the terraces and discs are made of.
fn terrace(b: &mut Builder, rim: &[Vec2], under: &[Vec2], z: f32, thick: f32) {
    skin(b, under, z - thick, rim, z, WHITE);
    lid(b, rim, z, GARDEN);
}

fn terraces(b: &mut Builder) {
    let at = |k: f32| {
        let off = round(k * 1.9) * 1.6;
        oval(9, Vec2::new(14.5 - 1.5 * k, 10.5 - 1.1 * k), 0.3 * k).into_iter().map(|p| p + off).collect::<Vec<_>>()
    };
    let inner = |line: &[Vec2], by: f32| {
        let m = line.iter().sum::<Vec2>() / line.len() as f32;
        line.iter().map(|p| m + (*p - m) * by).collect::<Vec<_>>()
    };
    let foot = at(0.0);
    skin(b, &foot, -1.5, &foot, 0.3, shade(WHITE, 0.8));
    lid(b, &foot, 0.3, GARDEN);
    for k in 0..6 {
        let (here, next) = (at(k as f32), at(k as f32 + 1.0));
        let z = 0.3 + 5.0 * k as f32;
        let wall = inner(&next, 0.84);
        skin(b, &wall, z - 0.1, &wall, z + 3.9, if k % 2 == 0 { GLASS } else { SKY });
        let _ = here;
        terrace(b, &next, &wall, z + 5.0, 1.2);
    }
    b.cone(v(at(6.0)[0].x * 0.2, 0.0, 30.0), 3.2, 4.5, 6, [74, 134, 82, 0]);
}

fn fin(b: &mut Builder) {
    // A sail: the outline is a lens that gets shorter on one side.
    let at = |t: f32| {
        let long = 15.0 * (1.0 - t * t * 0.86);
        let back = -15.0 + long;
        [(-1.0f32, 0.0f32), (-0.5, -0.8), (0.0, -1.0), (0.5, -0.8), (1.0, 0.0), (0.5, 0.8), (0.0, 1.0), (-0.5, 0.8)].map(|(x, y)| Vec2::new(back + x * long, y * 7.0 * (1.0 - 0.45 * t))).to_vec()
    };
    let foot = at(0.0);
    skin(b, &foot, -1.5, &foot, 0.5, shade(WHITE, 0.8));
    Tower { z: (0.5, 142.0), rows: 14, open: 0.7, panes: [1, 1], wall: WHITE, glass: SKY }.build(b, at);
    let rim = at(1.0);
    lid(b, &rim, 142.0, WHITE);
    // The mast along its straight edge.
    b.stick(v(-15.2, 0.0, -1.0), v(-15.2, 0.0, 168.0), 0.7, 0.3, TEAL);
}

fn spire(b: &mut Builder) {
    // Six sides that turn a third of the way around, thin at the waist.
    let at = |t: f32| {
        let wide = 15.0 * (1.0 - t) * (1.0 - t) + 7.5 * (1.0 - t * 0.55);
        oval(6, Vec2::splat(wide.min(17.0)), 2.0 * t)
    };
    let foot = at(0.0);
    skin(b, &foot, -1.5, &foot, 0.5, shade(WHITE, 0.8));
    Tower { z: (0.5, 226.0), rows: 20, open: 0.66, panes: [1, 1], wall: WHITE, glass: SKY }.build(b, at);
    lid(b, &at(1.0), 226.0, WHITE);
    for (t, color) in [(0.45f32, TEAL), (0.8, PINK)] {
        let z = 226.0 * t;
        let wide = |by: f32| at(t).into_iter().map(|p| p * by).collect::<Vec<_>>();
        skin(b, &wide(1.0), z - 2.5, &wide(1.45), z, WHITE);
        skin(b, &wide(1.45), z, &wide(1.45), z + 1.0, color);
        lid(b, &wide(1.45), z + 1.0, GARDEN);
    }
    b.stick(v(0.0, 0.0, 226.0), v(0.0, 0.0, 282.0), 1.6, 0.15, WHITE);
}

fn discs(b: &mut Builder) {
    b.drum(v(0.0, 0.0, -1.5), 7.0, 3.4, 20.0, 8, false, WHITE);
    b.drum(v(0.0, 0.0, 18.5), 3.4, 3.0, 84.0, 8, false, WHITE);
    for (z, r, color) in [(40.0f32, 11.0f32, AMBER), (66.0, 15.5, TEAL), (98.0, 12.5, PINK)] {
        let ring = |r: f32| oval(12, Vec2::splat(r), 0.0);
        skin(b, &ring(3.2), z - 5.0, &ring(0.86 * r), z - 1.0, shade(WHITE, 0.86));
        skin(b, &ring(0.86 * r), z - 1.0, &ring(r), z + 0.4, color);
        skin(b, &ring(r), z + 0.4, &ring(0.95 * r), z + 4.4, GLASS);
        skin(b, &ring(0.95 * r), z + 4.4, &ring(0.72 * r), z + 6.4, WHITE);
        lid(b, &ring(0.72 * r), z + 6.4, GARDEN);
    }
    b.stick(v(0.0, 0.0, 104.0), v(0.0, 0.0, 124.0), 0.7, 0.1, METAL);
}

fn tv_tower(b: &mut Builder) {
    b.drum(v(0.0, 0.0, -1.5), 14.0, 7.0, 26.0, 10, false, CONCRETE);
    b.drum(v(0.0, 0.0, 24.5), 7.0, 3.6, 150.0, 10, false, CONCRETE);
    b.drum(v(0.0, 0.0, 168.0), 3.8, 12.0, 8.0, 12, false, shade(METAL, 0.9));
    b.drum(v(0.0, 0.0, 176.0), 12.0, 12.0, 5.0, 12, false, GLASS);
    b.drum(v(0.0, 0.0, 181.0), 12.0, 9.5, 4.0, 12, false, METAL);
    b.drum(v(0.0, 0.0, 185.0), 9.5, 9.5, 4.0, 12, true, GLASS);
    b.drum(v(0.0, 0.0, 188.5), 2.6, 1.8, 34.0, 8, true, CONCRETE);
    for k in 0..5 {
        let z = 222.0 + 13.0 * k as f32;
        b.drum(v(0.0, 0.0, z), 1.2 - 0.18 * k as f32, 1.1 - 0.18 * k as f32, 13.0, 4, true, if k % 2 == 0 { [214, 70, 58, 0] } else { WHITE });
    }
    b.drum(v(0.0, 0.0, 286.5), 0.9, 0.9, 2.0, 4, true, RED);
}

/// A city in one building: ring on ring of terraces with gardens, held by ribs, light from inside.
fn arcology(b: &mut Builder) {
    const SIDES: u32 = 12;
    let ring = |r: f32, turned: f32| oval(SIDES, Vec2::splat(r), turned);
    let half = 0.5 * TAU / SIDES as f32;
    skin(b, &ring(76.0, 0.0), -12.0, &ring(76.0, 0.0), 2.0, shade(WHITE, 0.8));
    lid(b, &ring(76.0, 0.0), 2.0, GARDEN);
    let (mut z, mut r) = (2.0f32, 64.0f32);
    for k in 0..9 {
        let high = 13.0 + 1.6 * k as f32;
        let turned = half * k as f32;
        let (wall, rim) = (ring(0.9 * r, turned), ring(r, turned));
        Tower { z: (z, z + high - 3.0), rows: 2, open: 0.8, panes: [1, 1], wall: WHITE, glass: if k % 2 == 0 { GLASS } else { SKY } }.build(b, |_| wall.clone());
        skin(b, &wall, z + high - 3.0, &rim, z + high - 1.0, WHITE);
        skin(b, &rim, z + high - 1.0, &rim, z + high, if k % 3 == 1 { TEAL } else { shade(WHITE, 0.94) });
        lid(b, &rim, z + high, GARDEN);
        for t in 0..6 {
            let at = round(turned + t as f32 * TAU / 6.0 + 0.4 * k as f32) * r * 0.91;
            b.cone(at.extend(z + high), 2.8, 7.5, 4, [74, 134, 82, 0]);
        }
        z += high;
        r *= 0.82;
    }
    // Ribs from the ground to the top.
    for k in 0..6 {
        let d = round(k as f32 * TAU / 6.0);
        let side = d.perp() * 1.8;
        let line = [(80.0f32, -12.0f32), (70.0, 42.0), (50.0, 88.0), (30.0, 134.0), (10.0, 190.0)].map(|(r, z)| (d * r).extend(z));
        for w in line.windows(2) {
            let s = side.extend(0.0);
            let thick = (d * 3.0).extend(0.0);
            b.face(&[w[0] - s, w[0] + s, w[1] + s, w[1] - s], WHITE);
            b.face(&[w[0] + s, w[0] + s - thick, w[1] + s - thick, w[1] + s], shade(WHITE, 0.9));
            b.face(&[w[0] - s - thick, w[0] - s, w[1] - s, w[1] - s - thick], shade(WHITE, 0.9));
        }
    }
    b.stick(v(0.0, 0.0, z), v(0.0, 0.0, z + 74.0), 3.4, 0.3, WHITE);
    b.drum(v(0.0, 0.0, z + 20.0), 5.0, 5.0, 2.0, 8, true, TEAL);
}

/// Bow towards +x, the water at z = 0.
fn cargo_ship(b: &mut Builder) {
    const HULL: Color = [70, 86, 110, 200];
    let deck = [Vec2::new(-44.0, -6.5), Vec2::new(32.0, -6.5), Vec2::new(46.0, 0.0), Vec2::new(32.0, 6.5), Vec2::new(-44.0, 6.5)];
    let keel = deck.map(|p| Vec2::new(p.x * 0.95, p.y * 0.86));
    skin(b, &keel, -2.0, &deck, 5.5, HULL);
    lid(b, &deck, 5.5, [122, 96, 84, 0]);
    let boxes: [Color; 6] = [[176, 74, 58, 0], [66, 110, 146, 0], [206, 160, 74, 0], [92, 132, 96, 0], [198, 196, 190, 0], [146, 84, 60, 0]];
    for k in 0..6 {
        let x = -22.0 + 9.4 * k as f32;
        for (j, y) in [-3.1f32, 3.1].into_iter().enumerate() {
            let high = 3.0 + 2.8 * ((k * 5 + j * 3) % 3) as f32;
            b.block(v(x - 4.4, y - 2.9, 5.5), v(x + 4.4, y + 2.9, 5.5 + high), boxes[(k * 2 + j * 3) % 6]);
        }
    }
    b.block(v(-42.0, -5.0, 5.5), v(-33.0, 5.0, 17.0), WHITE);
    b.patch(1, -33.0, 0.0, 13.6, Vec2::new(8.6, 1.6), GLASS);
    b.block(v(-41.0, -2.0, 17.0), v(-37.5, 2.0, 22.0), [200, 96, 64, 220]);
    // A coaster: the ships of the ocean are too long for the piers.
    for c in &mut b.0.corners {
        c.at = c.at.map(|x| 0.6 * x);
    }
}

fn ferry(b: &mut Builder) {
    let hull = [Vec2::new(-12.0, -3.2), Vec2::new(6.0, -3.2), Vec2::new(13.0, 0.0), Vec2::new(6.0, 3.2), Vec2::new(-12.0, 3.2)];
    let keel = hull.map(|p| p * Vec2::new(0.9, 0.8));
    skin(b, &keel, -1.0, &hull, 1.9, [226, 230, 232, 90]);
    lid(b, &hull, 1.9, [170, 160, 146, 0]);
    let cabin = [Vec2::new(-10.0, -2.5), Vec2::new(5.0, -2.5), Vec2::new(7.5, 0.0), Vec2::new(5.0, 2.5), Vec2::new(-10.0, 2.5)];
    Tower { z: (1.9, 4.5), rows: 1, open: 0.6, panes: [3, 1], wall: WHITE, glass: GLASS }.build(b, |_| cabin.to_vec());
    lid(b, &cabin, 4.5, WHITE);
    b.block(v(0.0, -1.7, 4.5), v(3.6, 1.7, 6.8), WHITE);
    b.patch(1, 3.6, 0.0, 5.2, Vec2::new(3.0, 1.1), GLASS);
    b.block(v(-5.0, -0.8, 4.5), v(-3.0, 0.8, 7.2), [200, 96, 64, 230]);
}
