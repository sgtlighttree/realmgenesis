//! The coats of arms of a saved world's states, made anew, as one picture and a list:
//! `cargo run --release -p rg-pipeline --example arms -- <world.rgworld> <out.png>`

use rg_pipeline::alive::{populate, rg_arms::{blazon, raster}, rg_names::Kind};
use rg_world::WorldFile;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let bytes = std::fs::read(&args[0]).expect("can't read the world");
    let w = rg_pipeline::file::from_file(&WorldFile::read_from(&bytes[..]).expect("a world file")).expect("a world");
    let a = populate(&w, &|_| true).expect("people");
    let (cell, across) = (150usize, 12usize);
    let high = cell * 6 / 5;
    let rows = a.arms.len().div_ceil(across);
    let (wide, tall) = (cell * across, high * rows);
    let mut sheet = vec![120u8; wide * tall * 3];
    for (k, x) in a.arms.iter().enumerate() {
        println!("{:3} {}: {}. {}", k + 1, a.name(Kind::State, x.state.0).map_or("?", |n| &n.text), blazon(&x.shown), x.meaning().unwrap_or_default());
        let (x0, y0, width) = (k % across * cell + 8, k / across * high + 6, cell - 16);
        let (height, px) = raster(&x.shown, width);
        for (i, p) in px.chunks_exact(4).enumerate().take(width * height) {
            let to = 3 * ((y0 + i / width) * wide + x0 + i % width);
            for c in 0..3 {
                sheet[to + c] = ((sheet[to + c] as u32 * (255 - p[3] as u32) + p[c] as u32 * p[3] as u32) / 255) as u8;
            }
        }
    }
    let mut e = png::Encoder::new(std::fs::File::create(&args[1]).expect("can't write"), wide as u32, tall as u32);
    e.set_color(png::ColorType::Rgb);
    e.write_header().expect("png").write_image_data(&sheet).expect("png");
}
