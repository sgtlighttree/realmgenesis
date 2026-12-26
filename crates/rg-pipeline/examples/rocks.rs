//! Rocks, deposits and what the land could feed (`docs/design/rocks-and-ores.md`):
//!
//! `cargo run -p rg-pipeline --release --example rocks -- <seed> <folder> [wide] [lat lon km]`
#[path = "common/mod.rs"]
mod common;

use rg_pipeline::picture::{ground, View};
use rg_pipeline::rocks::{finds, Rock, Rocks};
use rg_pipeline::vector::RegionalMap;
use rg_pipeline::{alive::society_grid, Layer};
use std::collections::BTreeMap;
use std::time::Instant;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [seed, folder, rest @ ..] = a.as_slice() else { return Err("usage: rocks <seed> <folder> [wide] [lat lon km]".into()) };
    let numbers: Vec<f64> = rest.iter().filter_map(|s| s.parse().ok()).collect();
    let wide = numbers.first().map_or(2000, |&v| v as u32);
    let world = common::world(seed.parse().map_err(|_| "not a seed")?);
    std::fs::create_dir_all(folder).map_err(|e| e.to_string())?;

    let clock = Instant::now();
    let rocks = Rocks::of(&world);
    println!("fields: {:.2} s", clock.elapsed().as_secs_f64());
    let grid = society_grid();
    let height = world.normal.as_ref().map_or(&world.tectonics.height_m, |n| &n.height_m);
    let mut share = [0.0; 7];
    for a in (0..grid.n).filter(|&a| height.sample(grid.dir[a]) > 0.0) {
        share[rocks.at(grid.dir[a]) as usize] += grid.weight[a] as f64;
    }
    let all: f64 = share.iter().sum();
    for (r, s) in Rock::ALL.iter().zip(share) {
        println!("{:32} {:4.1}% of the land", r.label(), 100.0 * s / all);
    }
    let clock = Instant::now();
    let deposits = finds::find(&rocks);
    println!("{} deposits in {:.2} s", deposits.len(), clock.elapsed().as_secs_f64());
    let mut reasons = BTreeMap::new();
    for d in &deposits {
        reasons.entry((d.ore, d.why)).or_insert([0; 3])[d.size as usize] += 1;
    }
    for ((ore, why), n) in reasons {
        println!("{:14} {:3} small {:3} large {:2} great  {why}", ore.label(), n[0], n[1], n[2]);
    }

    let map = match numbers.get(1..4) {
        Some(&[lat, lon, km]) => Some(RegionalMap { centre_deg: [lat, lon], size_km: [km, km * 0.7] }),
        _ => None,
    };
    let view = View { map, world: Default::default(), long_side: wide };
    let [w, h] = view.size();
    for (name, layer) in [("rocks", Layer::Rocks), ("food", Layer::Food), ("deposits", Layer::Elevation)] {
        let clock = Instant::now();
        let mut rgb = ground(&world, &view, layer)?;
        println!("{name}: painted in {:.2} s", clock.elapsed().as_secs_f64());
        let near = if map.is_some() { "-near" } else { "" };
        if name == "deposits" {
            // Small ones only from near by.
            for d in deposits.iter().filter(|d| map.is_some() || d.size > finds::Size::Small) {
                let Some([x, y]) = view.pixel(&world, d.at) else { continue };
                dot(&mut rgb, w, h, x, y, [4.0, 6.0, 9.0][d.size as usize], d.ore.colour());
            }
        }
        write(&format!("{folder}/{name}-{seed}{near}.png"), w, h, &rgb)?;
    }
    Ok(())
}

/// A round mark with a dark edge.
fn dot(rgb: &mut [u8], w: u32, h: u32, x: f64, y: f64, r: f64, colour: [u8; 3]) {
    for py in (y - r).max(0.0) as u32..((y + r + 1.0) as u32).min(h) {
        for px in (x - r).max(0.0) as u32..((x + r + 1.0) as u32).min(w) {
            let far = glam::DVec2::new(px as f64 + 0.5 - x, py as f64 + 0.5 - y).length();
            if far <= r {
                let k = 3 * (py * w + px) as usize;
                rgb[k..k + 3].copy_from_slice(&if far > r - 1.3 { [20, 20, 20] } else { colour });
            }
        }
    }
}

fn write(path: &str, w: u32, h: u32, rgb: &[u8]) -> Result<(), String> {
    let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let mut png = png::Encoder::new(std::io::BufWriter::new(file), w, h);
    png.set_color(png::ColorType::Rgb);
    let mut png = png.write_header().map_err(|e| e.to_string())?;
    png.write_image_data(rgb).map_err(|e| e.to_string())
}
