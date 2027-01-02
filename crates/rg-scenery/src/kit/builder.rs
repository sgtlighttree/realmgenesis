//! Puts models together from flat faces.
#![allow(clippy::too_many_arguments)] // Shapes have many numbers; a struct for each would hide them.

use crate::{Corner, Model};
use glam::{Vec2, Vec3};
use rg_geo::DetMath;

pub type Color = [u8; 4];

/// A window with lamps behind it at night. The alpha is a mark for the renderer and the town's file; as
/// a share of the tint it is too small to see.
pub const LIT: Color = [92, 92, 94, 1];

/// The alpha of a strip that glows by night in its own color.
pub const NEON: u8 = 2;

pub struct Builder(pub Model);

pub fn v(x: f32, y: f32, z: f32) -> Vec3 {
    Vec3::new(x, y, z)
}

/// Lighter (above 1) or darker, with the same share of tint.
pub fn shade(c: Color, by: f32) -> Color {
    let s = |x: u8| (x as f32 * by).clamp(0.0, 255.0) as u8;
    [s(c[0]), s(c[1]), s(c[2]), c[3]]
}

fn turn(k: u32, sides: u32, offset: f32) -> Vec2 {
    let a = (k % sides) as f64 + offset as f64;
    let (s, c) = (a / sides as f64 * std::f64::consts::TAU).sin_cos_det();
    Vec2::new(c as f32, s as f32)
}

impl Builder {
    pub fn new(name: &'static str) -> Self {
        Self(Model { name, corners: Vec::new(), indices: Vec::new() })
    }

    /// A flat face, its corners counter-clockwise seen from outside.
    pub fn face(&mut self, points: &[Vec3], color: Color) {
        let normal = (points[1] - points[0]).cross(points[2] - points[0]).normalize().to_array();
        let first = self.0.corners.len() as u32;
        self.0.corners.extend(points.iter().map(|p| Corner { at: p.to_array(), normal, color }));
        self.0.indices.extend((1..points.len() as u32 - 1).flat_map(|k| [first, first + k, first + k + 1]));
    }

    /// Four walls without floor or lid.
    pub fn walls(&mut self, lo: Vec3, hi: Vec3, color: Color) {
        let (a, b, c, d) = (v(lo.x, lo.y, 0.0), v(hi.x, lo.y, 0.0), v(hi.x, hi.y, 0.0), v(lo.x, hi.y, 0.0));
        for (p, q) in [(a, b), (b, c), (c, d), (d, a)] {
            self.face(&[p + Vec3::Z * lo.z, q + Vec3::Z * lo.z, q + Vec3::Z * hi.z, p + Vec3::Z * hi.z], color);
        }
    }

    /// Without its floor: nobody sees it.
    pub fn block(&mut self, lo: Vec3, hi: Vec3, color: Color) {
        self.walls(lo, hi, color);
        self.lid(lo, hi, color);
    }

    pub fn lid(&mut self, lo: Vec3, hi: Vec3, color: Color) {
        self.face(&[v(lo.x, lo.y, hi.z), v(hi.x, lo.y, hi.z), v(hi.x, hi.y, hi.z), v(lo.x, hi.y, hi.z)], color);
    }

    /// A house with a gable roof: walls down to 1.5 m under the ground (for slopes), eaves that stick
    /// out. The ridge runs along x, or along y.
    pub fn gabled(&mut self, lo: Vec2, hi: Vec2, eaves: f32, ridge: f32, along_x: bool, wall: Color, roof: Color) {
        self.walls(lo.extend(-1.5), hi.extend(eaves), wall);
        self.gable_roof(lo, hi, eaves, ridge, 0.45, along_x, wall, roof);
    }

    pub fn gable_roof(&mut self, lo: Vec2, hi: Vec2, eaves: f32, ridge: f32, over: f32, along_x: bool, wall: Color, roof: Color) {
        let m = 0.5 * (lo + hi);
        let (run, half) = if along_x { (0.5 * (hi.x - lo.x), 0.5 * (hi.y - lo.y)) } else { (0.5 * (hi.y - lo.y), 0.5 * (hi.x - lo.x)) };
        // (along the ridge, across it, up) → the model; turning it keeps the faces' sense.
        let p = |a: f32, b: f32, z: f32| if along_x { v(m.x + a, m.y + b, z) } else { v(m.x - b, m.y + a, z) };
        let low = eaves - over * (ridge - eaves) / half;
        let (r, h) = (run + over * 0.7, half + over);
        self.face(&[p(-r, -h, low), p(r, -h, low), p(r, 0.0, ridge), p(-r, 0.0, ridge)], roof);
        self.face(&[p(r, h, low), p(-r, h, low), p(-r, 0.0, ridge), p(r, 0.0, ridge)], roof);
        self.face(&[p(run, -half, eaves), p(run, half, eaves), p(run, 0.0, ridge)], wall);
        self.face(&[p(-run, half, eaves), p(-run, -half, eaves), p(-run, 0.0, ridge)], wall);
    }

    /// A roof that slopes to all four sides; `ridge_half` 0 makes a pyramid.
    pub fn hip_roof(&mut self, lo: Vec2, hi: Vec2, eaves: f32, top: f32, over: f32, roof: Color) {
        let (lo, hi) = (lo - over, hi + over);
        let m = 0.5 * (lo + hi);
        let half = 0.5 * (hi - lo);
        let (rx, ry) = if half.x > half.y { (half.x - half.y, 0.0) } else { (0.0, half.y - half.x) };
        let (a, b, c, d) = (v(lo.x, lo.y, eaves), v(hi.x, lo.y, eaves), v(hi.x, hi.y, eaves), v(lo.x, hi.y, eaves));
        let (e, f) = (v(m.x - rx, m.y - ry, top), v(m.x + rx, m.y + ry, top));
        if rx > 0.01 {
            self.face(&[a, b, f, e], roof);
            self.face(&[b, c, f], roof);
            self.face(&[c, d, e, f], roof);
            self.face(&[d, a, e], roof);
        } else if ry > 0.01 {
            self.face(&[a, b, e], roof);
            self.face(&[b, c, f, e], roof);
            self.face(&[c, d, f], roof);
            self.face(&[d, a, e, f], roof);
        } else {
            for (p, q) in [(a, b), (b, c), (c, d), (d, a)] {
                self.face(&[p, q, e], roof);
            }
        }
    }

    /// Doors and windows: flat patches just in front of a wall that looks south (-y), east, north or west.
    pub fn patch(&mut self, side: u32, wall: f32, along: f32, low: f32, size: Vec2, color: Color) {
        let h = 0.5 * size.x;
        let at = |s: f32, z: f32| match side {
            0 => v(along + s, -wall - 0.06, z),
            1 => v(wall + 0.06, along + s, z),
            2 => v(along - s, wall + 0.06, z),
            _ => v(-wall - 0.06, along - s, z),
        };
        self.face(&[at(-h, low), at(h, low), at(h, low + size.y), at(-h, low + size.y)], color);
    }

    pub fn cone(&mut self, foot: Vec3, radius: f32, height: f32, sides: u32, color: Color) {
        for k in 0..sides {
            let rim = |k| foot + (turn(k, sides, 0.0) * radius).extend(0.0);
            self.face(&[rim(k), rim(k + 1), foot + Vec3::Z * height], color);
        }
    }

    /// A round thing that gets narrower or wider, without floor; `lid` closes it above.
    pub fn drum(&mut self, foot: Vec3, r0: f32, r1: f32, height: f32, sides: u32, lid: bool, color: Color) {
        let at = |k, r: f32, z: f32| foot + (turn(k, sides, 0.5) * r).extend(z);
        for k in 0..sides {
            self.face(&[at(k, r0, 0.0), at(k + 1, r0, 0.0), at(k + 1, r1, height), at(k, r1, height)], color);
        }
        if lid {
            let top: Vec<Vec3> = (0..sides).map(|k| at(k, r1, height)).collect();
            self.face(&top, color);
        }
    }

    /// A thin leaning stick from one point to another (three sides).
    pub fn stick(&mut self, a: Vec3, b: Vec3, r0: f32, r1: f32, color: Color) {
        let along = (b - a).normalize();
        let x = along.cross(if along.z.abs() > 0.8 { Vec3::X } else { Vec3::Z }).normalize();
        let y = along.cross(x);
        let rim = |p: Vec3, k, r: f32| p + (x * turn(k, 3, 0.0).x + y * turn(k, 3, 0.0).y) * r;
        for k in 0..3 {
            if r1 > 0.0 {
                self.face(&[rim(a, k, r0), rim(a, k + 1, r0), rim(b, k + 1, r1), rim(b, k, r1)], color);
            } else {
                self.face(&[rim(a, k, r0), rim(a, k + 1, r0), b], color);
            }
        }
    }

    /// A lumpy ball for leaves and rocks: darker below, lighter above. `closed` gives it an underside.
    pub fn blob(&mut self, middle: Vec3, half: Vec3, sides: u32, closed: bool, color: Color) {
        let seed = (middle.x * 7.3 + middle.y * 3.1 + half.z * 5.7 + middle.z) as f64;
        let at = |k: u32, r: f32, z: f32, offset: f32| {
            let lump = 1.0 + 0.09 * ((seed + (k % sides) as f64 * 2.4 + z as f64 * 3.0) * 1.7).sin_det() as f32;
            let p = turn(k, sides, offset) * r * lump;
            middle + v(p.x, p.y, z * lump) * half
        };
        let (low, high) = (|k| at(k, 0.94, -0.35, 0.0), |k| at(k, 0.72, 0.56, 0.5));
        for k in 0..sides {
            if closed {
                self.face(&[low(k + 1), low(k), middle - Vec3::Z * half.z * 0.9], shade(color, 0.72));
            }
            self.face(&[low(k), low(k + 1), high(k)], shade(color, 0.9));
            self.face(&[low(k + 1), high(k + 1), high(k)], color);
            self.face(&[high(k), high(k + 1), middle + Vec3::Z * half.z], shade(color, 1.12));
        }
    }
}
