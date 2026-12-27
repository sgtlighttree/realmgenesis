//! The clouds of a world as pictures of the whole planet (`docs/design/clouds.md`):
//! `cargo run -p rg-pipeline --release --example clouds -- <seed | world.rgworld> <folder> [months 1-12,…] [day] [samples along a face]`
//! `clouds-<month>.png`: how much they hide (red), how high they stand (green). `ground.png`: the
//! planet below. Both equirectangular.
#[path = "common/mod.rs"]
mod common;

use rg_geo::DetMath;
use rg_pipeline::clouds::{clouds, Weather};
use rg_pipeline::layers::{dir, lat_of_row, lon_of_col, Equirect, When};
use rg_pipeline::Layer;

const WIDE: u32 = 4096;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, rest @ ..] = a.as_slice() else {
        return Err("usage: clouds <seed | world.rgworld> <folder> [months] [day] [samples]".into());
    };
    let world = match source.parse::<u64>() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
            rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?
        }
    };
    std::fs::create_dir_all(folder).map_err(|e| e.to_string())?;
    let ground = format!("{folder}/ground.png");
    if !std::path::Path::new(&ground).exists() {
        let rgba = Equirect::new(&world, WIDE, WIDE / 2).bake(&world, Layer::Satellite);
        write(&ground, &rgba.chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect::<Vec<_>>())?;
    }
    let day = rest.get(1).and_then(|v| v.parse().ok()).unwrap_or(0);
    let res = rest.get(2).and_then(|v| v.parse().ok()).unwrap_or(1024);
    for month in rest.first().map_or("7", |s| s.as_str()).split(',').filter_map(|m| m.parse::<u8>().ok()) {
        let start = std::time::Instant::now();
        let c = clouds(&world, Weather { when: When::Month(month - 1), day, amount: 1.0 }, res);
        let took = start.elapsed();
        let (mut rgb, mut hidden, mut area) = (Vec::new(), 0.0, 0.0);
        for y in 0..WIDE / 2 {
            let lat = lat_of_row(y, WIDE / 2);
            for x in 0..WIDE {
                let (thick, high) = c.at(dir(lat, lon_of_col(x, WIDE)));
                hidden += thick * lat.cos_det();
                area += lat.cos_det();
                rgb.extend([(thick * 255.0) as u8, (high * 255.0) as u8, 0]);
            }
        }
        println!("month {month}: {took:.1?}, {:.0}% of the planet hidden", 100.0 * hidden / area);
        write(&format!("{folder}/clouds-{month}.png"), &rgb)?;
    }
    Ok(())
}

fn write(path: &str, rgb: &[u8]) -> Result<(), String> {
    let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let mut out = png::Encoder::new(std::io::BufWriter::new(file), WIDE, WIDE / 2);
    out.set_color(png::ColorType::Rgb);
    out.write_header().and_then(|mut w| w.write_image_data(rgb)).map_err(|e| e.to_string())
}
