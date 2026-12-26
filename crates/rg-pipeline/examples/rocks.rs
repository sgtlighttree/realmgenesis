//! Rocks, deposits and what the land could feed (`docs/design/rocks-and-ores.md`):
//!
//! `cargo run -p rg-pipeline --release --example rocks -- <seed> <folder> [wide] [lat lon km]`
#[path = "common/mod.rs"]
mod common;

use rg_pipeline::picture::{ground, View};
use rg_pipeline::rocks::{Rock, Rocks};
use rg_pipeline::vector::RegionalMap;
use rg_pipeline::{alive::society_grid, Layer};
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
    drop(rocks);

    let map = match numbers.get(1..4) {
        Some(&[lat, lon, km]) => Some(RegionalMap { centre_deg: [lat, lon], size_km: [km, km * 0.7] }),
        _ => None,
    };
    let view = View { map, world: Default::default(), long_side: wide };
    let [w, h] = view.size();
    for (name, layer) in [("rocks", Layer::Rocks)] {
        let clock = Instant::now();
        let rgb = ground(&world, &view, layer)?;
        println!("{name}: painted in {:.2} s", clock.elapsed().as_secs_f64());
        let near = if map.is_some() { "-near" } else { "" };
        write(&format!("{folder}/{name}-{seed}{near}.png"), w, h, &rgb)?;
    }
    Ok(())
}

fn write(path: &str, w: u32, h: u32, rgb: &[u8]) -> Result<(), String> {
    let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let mut png = png::Encoder::new(std::io::BufWriter::new(file), w, h);
    png.set_color(png::ColorType::Rgb);
    let mut png = png.write_header().map_err(|e| e.to_string())?;
    png.write_image_data(rgb).map_err(|e| e.to_string())
}
