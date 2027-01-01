//! Draws the models, and invented places made of them, into PNGs, without a GPU:
//! `cargo run --release -p rg-scenery --example tabletop -- <folder> [kit|…]`
#![allow(clippy::disallowed_methods)] // Pictures to look at; nothing here has to be the same everywhere.

mod draw;

use draw::{draw, tinted, Tri};
use glam::{Mat4, Vec3};
use rg_scenery::{kit, Model, Piece};

fn stand(tris: &mut Vec<Tri>, model: &Model, p: &Piece) {
    let turn = Mat4::from_rotation_z(p.turn);
    let size = Vec3::from(p.size);
    for t in model.indices.chunks(3) {
        let c = [0, 1, 2].map(|k| model.corners[t[k] as usize]);
        let at = c.map(|c| turn.transform_point3(Vec3::from(c.at) * size) + Vec3::new(p.at[0], p.at[1], p.ground_m));
        let normal = turn.transform_vector3(Vec3::from(c[0].normal) / size).normalize();
        tris.push(Tri { at, normal, color: tinted(c[0].color, p.tint), alpha: 1.0, lift: 0.0 });
    }
}

/// Flat ground in squares of 20 m (the renderer drops triangles that reach behind the camera).
fn flat(tris: &mut Vec<Tri>, middle: Vec3, half: i32, color: Vec3) {
    for k in 0..4 * half * half {
        let p = |x: i32, y: i32| middle + Vec3::new((k % (2 * half) - half + x) as f32 * 20.0, (k / (2 * half) - half + y) as f32 * 20.0, 0.0);
        for at in [[p(0, 0), p(1, 0), p(1, 1)], [p(0, 0), p(1, 1), p(0, 1)]] {
            tris.push(Tri { at, normal: Vec3::Z, color, alpha: 1.0, lift: 0.0 });
        }
    }
}

fn sheet(folder: &str) {
    let models = kit::models();
    let mut tris = Vec::new();
    let (mut x, mut y, mut row) = (0.0f32, 0.0f32, 0.0f32);
    for (k, (m, half)) in models.iter().zip(kit::footprints()).enumerate() {
        let stretch = if ["Wall", "Fence", "Hedge"].contains(&m.name) { 8.0 } else { 1.0 };
        let wide = half.x * stretch * 2.0 + 5.0;
        if x + wide > 190.0 {
            (x, y, row) = (0.0, y - row - 5.0, 0.0);
        }
        row = row.max(half.y * 2.0 + 5.0);
        let tint = if (kit::id::FIR..=kit::id::REEDS).contains(&(k as u32)) || k as u32 >= kit::id::FAR_TREES { [96, 128, 60, 0] } else { [176, 90, 58, 0] };
        stand(&mut tris, m, &Piece { at: [x + wide * 0.5 - 92.0, y - half.y], ground_m: 0.0, turn: 0.35, size: [stretch, 1.0, 1.0], model: k as u32, tint });
        println!("{k:2} {:16} {:3} triangles, {:.1} × {:.1} m", m.name, m.indices.len() / 3, half.x * 2.0, half.y * 2.0);
        x += wide;
    }
    let middle = Vec3::new(0.0, 0.5 * y - 8.0, 0.0);
    flat(&mut tris, middle, 8, Vec3::new(0.34, 0.42, 0.22));
    draw(&tris, 1700, 1000, middle, 400.0, 42.0, 0.0).save(&format!("{folder}/kit.png"));
}

fn main() {
    let mut args = std::env::args().skip(1);
    let folder = args.next().expect("a folder for the pictures");
    let what = args.next().unwrap_or("all".into());
    if ["all", "kit"].contains(&what.as_str()) {
        sheet(&folder);
    }
}
