//! What the people of the tree cities build and grow (`Style::TreeCity`): one giant tree that the town
//! gathers around, with wide shelves like bracket fungus and rows of windows in its trunk; slender
//! towers with a broad flat top; houses in hollow trunks; houses with tall steep roofs whose panels
//! stand open.

mod great_tree;
mod houses;

pub use houses::houses;

use super::builder::{shade, Builder, Color};
use crate::Model;
use glam::{Vec2, Vec3};
use rg_geo::DetMath;
use std::f32::consts::TAU;

const BARK: Color = [126, 98, 74, 0];
const WOOD: Color = [112, 84, 62, 0];
const PALE: Color = [214, 200, 174, 0];
const FLOOR: Color = [190, 170, 138, 0];
const TEAL: Color = [58, 124, 112, 40];
const GOLD: Color = [188, 160, 74, 0];
const DARK_ROOF: Color = [98, 80, 66, 200];
const GARDEN: Color = [92, 138, 74, 60];
const BLOOM: Color = [176, 120, 168, 0];

fn model(name: &'static str, make: impl FnOnce(&mut Builder)) -> Model {
    let mut b = Builder::new(name);
    make(&mut b);
    b.0
}

fn round(a: f32) -> Vec2 {
    let (s, c) = (a as f64).sin_cos_det();
    Vec2::new(c as f32, s as f32)
}

/// A number from 0 to 1 that looks like chance.
fn chance(k: u32, salt: u32) -> f32 {
    (rg_noise::pcg3d(k, salt, 0x7ee).0 >> 8) as f32 / (1 << 24) as f32
}

/// A limb along a bent line, `sides` faces around.
fn limb(b: &mut Builder, line: &[(Vec3, f32)], sides: u32, color: Color) {
    let ring = |k: usize| {
        let along = (line[(k + 1).min(line.len() - 1)].0 - line[k.saturating_sub(1)].0).normalize();
        let x = along.cross(if along.z.abs() > 0.9 { Vec3::X } else { Vec3::Z }).normalize();
        let y = along.cross(x);
        (0..sides)
            .map(|i| {
                let r = round(i as f32 * TAU / sides as f32);
                line[k].0 + (x * r.x + y * r.y) * line[k].1
            })
            .collect::<Vec<Vec3>>()
    };
    for k in 0..line.len() - 1 {
        let (low, high) = (ring(k), ring(k + 1));
        for i in 0..sides as usize {
            let j = (i + 1) % sides as usize;
            b.face(&[low[i], low[j], high[j]], color);
            b.face(&[low[i], high[j], high[i]], shade(color, 0.95));
        }
    }
}

/// In the order of `kit::id`, from the great tree on.
pub fn near() -> Vec<Model> {
    let mut all = vec![model("Great tree", great_tree::great_tree)];
    all.extend(houses::near());
    all
}
