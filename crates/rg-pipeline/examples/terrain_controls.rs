//! What each terrain control does (`docs/design/terrain-controls.md`), as a sheet of pictures of one place:
//! a row for each control, from the least over natural to the most.
//!
//! `cargo run -p rg-pipeline --release --example terrain_controls -- <seed> <lat> <lon> <size_km> <n> <out.png> [what]`
//!
//! `what`: names of controls with commas (all if left out), `presets`, or settings of one shape like
//! `slopes=-50,ice=100`. `RG_CACHE=<folder>` keeps the world between runs, `RG_WORLD` opens a file.
#[path = "common/mod.rs"]
mod common;
#[path = "common/history.rs"]
mod history;

use rg_geo::{DetMath, Window};
use rg_pipeline::close_up;
use rg_pipeline::terrain_controls::{picture, PRESETS};
use rg_pipeline::LandShape;
use std::sync::Arc;

type Set = fn(&mut LandShape, i8);
const CONTROLS: [(&str, Set); 8] = [
    ("layers", |s, v| s.layers = v),
    ("blocks", |s, v| s.blocks = v),
    ("steps", |s, v| s.steps = v.max(0)),
    ("slopes", |s, v| s.slopes = v),
    ("valleys", |s, v| s.valleys = v),
    ("floors", |s, v| s.floors = v.max(0)),
    ("ice", |s, v| s.ice = v),
    ("lowlands", |s, v| s.lowlands = v),
];

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let number = |k: usize| a[k].parse::<f64>().expect("a number");
    let (mut world, h) = history::load(number(0) as u64);
    world.history = Some(Arc::new(h));
    let window = Window::new(number(1), number(2), number(3) * 1000.0, number(4) as usize, world.params.tectonics.radius_m);
    let ready = close_up::prepare(&world, &|_| true).expect("a world that can have close-ups");
    let what = a.get(6).map_or("", |s| s.as_str());
    let mut rows: Vec<Vec<LandShape>> = Vec::new();
    if what == "presets" {
        rows.extend(PRESETS.chunks(3).map(|c| c.iter().map(|p| p.shape).collect()));
    } else if what.contains('=') {
        let mut s = LandShape::default();
        for part in what.split(',') {
            let (name, v) = part.split_once('=').expect("name=value");
            CONTROLS.iter().find(|c| c.0 == name).expect("a control").1(&mut s, v.parse().unwrap());
        }
        rows.push(vec![s]);
    } else {
        for (_, set) in CONTROLS.iter().filter(|c| what.is_empty() || what.split(',').any(|w| w == c.0)) {
            let one = |v: i8| {
                let mut s = LandShape::default();
                set(&mut s, v);
                s
            };
            rows.push(vec![one(-100), one(0), one(100)]);
        }
    }
    let (n, gap) = (window.n, 8);
    let columns = rows.iter().map(|r| r.len()).max().unwrap();
    let (wide, high) = (columns * (n + gap) - gap, rows.len() * (n + gap) - gap);
    let mut rgb = vec![255u8; 3 * wide * high];
    let mut made: Vec<(LandShape, Vec<u8>)> = Vec::new();
    for (y, row) in rows.iter().enumerate() {
        for (x, shape) in row.iter().enumerate() {
            if !made.iter().any(|m| m.0 == *shape) {
                let t = std::time::Instant::now();
                let c = close_up::preview(&world, &ready, window, *shape, &|_| true).unwrap();
                let s = summary(&c);
                eprintln!("{shape:?}: {:.1} s; {s}", t.elapsed().as_secs_f64());
                made.push((*shape, picture(&c, &world)));
            }
            let rgba = &made.iter().find(|m| m.0 == *shape).unwrap().1;
            for j in 0..n {
                let from = 3 * ((y * (n + gap) + j) * wide + x * (n + gap));
                for i in 0..n {
                    rgb[from + 3 * i..from + 3 * i + 3].copy_from_slice(&rgba[4 * (j * n + i)..4 * (j * n + i) + 3]);
                }
            }
        }
    }
    let mut e = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(&a[5]).unwrap()), wide as u32, high as u32);
    e.set_color(png::ColorType::Rgb);
    e.write_header().unwrap().write_image_data(&rgb).unwrap();
}

/// How high and how steep it is, so that sheets can be compared by numbers too.
fn summary(c: &close_up::CloseUp) -> String {
    let n = c.window.n;
    let edge = n / 8;
    let land: Vec<usize> = (0..n * n).filter(|&i| c.window.from_edge(i) >= edge && !c.is_sea(i)).collect();
    let relief = c.relief();
    let mut slopes: Vec<f32> = land.iter().map(|&i| relief[i][0].hypot_det(relief[i][1]).atan_det().to_degrees()).collect();
    slopes.sort_by(f32::total_cmp);
    let at = |q: f64| slopes.get((slopes.len() as f64 * q) as usize).copied().unwrap_or(0.0);
    let mean = land.iter().map(|&i| c.top_m(i) as f64).sum::<f64>() / land.len().max(1) as f64;
    let sea = (0..n * n).filter(|&i| c.is_sea(i)).count();
    let lakes = (0..n * n).filter(|&i| c.is_lake(i)).count();
    let high = land.iter().map(|&i| c.top_m(i)).fold(0.0, f32::max);
    format!("mean {mean:.0} m, highest {high:.0}, slopes {:.1} / {:.1} / {:.1} degrees, {sea} of sea, {lakes} of lake", at(0.5), at(0.9), at(0.99))
}
