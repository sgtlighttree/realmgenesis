//! The whole world in all ten projections, on contact sheets (`docs/design/projections.md`):
//! `cargo run -p rg-pipeline --release --example projections -- <seed | world.rgworld> <folder> [wide] [kind | all] [lat,lon,turn] [svg]`
//! `ground.png`: painted pixel by pixel with rivers, grid and edge as lines on top. `drawn.png`: the
//! SVG export. For each map it prints how much of the land the two disagree about. `svg` also
//! writes each SVG as a file.
#[path = "common/mod.rs"]
mod common;

use glam::DVec2;
use rg_geo::{MapProjection, ProjectionKind};
use rg_pipeline::looks;
use rg_pipeline::picture::{self, View};
use rg_pipeline::vector::{self, svg_out, MapLayer, VectorOptions};
use rg_pipeline::Layer;

/// Rows of RGB pixels.
struct Picture {
    size: [usize; 2],
    rgb: Vec<u8>,
}

impl Picture {
    fn empty(size: [usize; 2]) -> Self {
        Self { size, rgb: vec![255; size[0] * size[1] * 3] }
    }

    fn put(&mut self, other: &Picture, at: [usize; 2]) {
        for y in 0..other.size[1] {
            let (to, from) = (((at[1] + y) * self.size[0] + at[0]) * 3, y * other.size[0] * 3);
            self.rgb[to..to + other.size[0] * 3].copy_from_slice(&other.rgb[from..from + other.size[0] * 3]);
        }
    }

    fn save(&self, path: &std::path::Path) -> Result<(), String> {
        let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
        let mut out = png::Encoder::new(file, self.size[0] as u32, self.size[1] as u32);
        out.set_color(png::ColorType::Rgb);
        out.write_header().and_then(|mut w| w.write_image_data(&self.rgb)).map_err(|e| e.to_string())
    }
}

/// An SVG as a picture. The programs people use have Helvetica; here is only our own font.
fn drawn(svg: &str, long: u32) -> Result<Picture, String> {
    let mut bytes = Vec::new();
    looks::png(&svg.replace("Helvetica, Arial, sans-serif", "Alegreya Sans"), long, &mut bytes)?;
    let mut reader = png::Decoder::new(std::io::Cursor::new(bytes)).read_info().map_err(|e| e.to_string())?;
    let mut rgb = vec![0; reader.output_buffer_size().ok_or("too large")?];
    let info = reader.next_frame(&mut rgb).map_err(|e| e.to_string())?;
    Ok(Picture { size: [info.width as usize, info.height as usize], rgb })
}

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, rest @ ..] = a.as_slice() else {
        return Err("usage: projections <seed | world.rgworld> <folder> [wide] [kind | all] [lat,lon,turn] [svg]".into());
    };
    let world = match source.parse::<u64>() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
            rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?
        }
    };
    let folder = std::path::Path::new(folder);
    std::fs::create_dir_all(folder).map_err(|e| e.to_string())?;
    let wide: usize = rest.first().and_then(|s| s.parse().ok()).unwrap_or(700);
    let wanted = rest.get(1).map_or("all", |s| s.as_str());
    let turned: Option<Vec<f64>> = rest.get(2).map(|s| s.split(',').filter_map(|v| v.parse().ok()).collect());
    let kinds: Vec<MapProjection> = ProjectionKind::ALL
        .into_iter()
        .filter(|k| wanted == "all" || k.key() == wanted)
        .map(|kind| match turned.as_deref() {
            Some(&[lat, lon, turn]) => MapProjection { kind, middle_deg: [lat, lon], turn_deg: turn },
            _ => MapProjection::new(kind),
        })
        .collect();

    let mut layers = vector::world_layers(&world, &VectorOptions::default());
    vector::add_grid(&mut layers, 15.0);
    let land_only = MapLayer { style: vector::Style { fill: Some([0; 3]), ..Default::default() }, ..layers[0].clone() };
    let grid_and_rivers: Vec<MapLayer> = layers.iter().filter(|l| l.name == "Grid" || l.name == "Rivers").cloned().collect();

    let surface = rg_pipeline::terrain_sampler(&world);
    let columns = if kinds.len() > 1 { 2 } else { 1 };
    let cell = [wide + 16, if columns > 1 { wide / 2 + 60 } else { wide + 16 }];
    let sheet_size = [cell[0] * columns, cell[1] * kinds.len().div_ceil(columns)];
    let mut sheets = [Picture::empty(sheet_size), Picture::empty(sheet_size)];
    for (k, &what) in kinds.iter().enumerate() {
        // Round maps are as high as the cell.
        let [w, h] = (View { map: None, world: what, long_side: 1000 }).size();
        let long = (1000.0 * (wide as f64 / w as f64).min((cell[1] - 16) as f64 / h as f64)) as u32;
        let view = View { map: None, world: what, long_side: long };
        let size = view.size().map(|v| v as usize);
        let at = [k % columns * cell[0] + (cell[0] - size[0]) / 2, k / columns * cell[1] + (cell[1] - size[1]) / 2];

        let clock = std::time::Instant::now();
        let mut ground = Picture { size, rgb: picture::ground(&world, &view, Layer::Satellite)? };
        let took_ground = clock.elapsed();
        let clock = std::time::Instant::now();
        let text = vector::world_map_svg(&world, &layers, what, rg_names::Kind::State, what.kind.label());
        let took_svg = clock.elapsed();
        if rest.get(3).is_some_and(|s| s == "svg") {
            std::fs::write(folder.join(format!("{}.svg", what.kind.key())), &text).map_err(|e| e.to_string())?;
        }

        // Land by outline and land pixel by pixel: they may differ along the coast only.
        let bare = svg_out::Sheet { ocean: None, long_side: long as f64, line: 0.0, ..vector::world_sheet_in(what) };
        let by_line = drawn(&svg_out::svg(std::slice::from_ref(&land_only), &bare, ""), long)?;
        assert_eq!(by_line.size, size, "both pictures have the same size");
        let by_pixel: Vec<Option<bool>> = (0..size[0] * size[1])
            .map(|i| bare.unplace(DVec2::new((i % size[0]) as f64 + 0.5, (i / size[0]) as f64 + 0.5)).map(|d| surface.macro_height(d) > 0.0))
            .collect();
        let (mut land, mut off) = (0, 0);
        for y in 2..size[1] - 2 {
            for x in 2..size[0] - 2 {
                let around = |f: &dyn Fn(Option<bool>) -> bool| (y - 2..=y + 2).all(|y| (x - 2..=x + 2).all(|x| f(by_pixel[y * size[0] + x])));
                let dark = by_line.rgb[(y * size[0] + x) * 3] < 128;
                land += (by_pixel[y * size[0] + x] == Some(true)) as u32;
                // Two pixels from any coast and from the edge of the map.
                off += (around(&|p| p == Some(true)) && !dark || around(&|p| p != Some(true)) && dark) as u32;
            }
        }
        println!("{:22} {:4} x {:4}  ground {:5.2} s  svg {:5.2} s {:5.1} MB  land {land} px, wrong {off}", what.kind.key(), size[0], size[1], took_ground.as_secs_f64(), took_svg.as_secs_f64(), text.len() as f64 / 1e6);

        // Lines on top of the painted ground, by hand: the SVG has a white ground of its own.
        let lines = drawn(&svg_out::svg(&grid_and_rivers, &svg_out::Sheet { ocean: None, long_side: long as f64, line: 1.2, ..vector::world_sheet_in(what) }, ""), long)?;
        for (g, l) in ground.rgb.iter_mut().zip(&lines.rgb) {
            *g = (*g as u32 * *l as u32 / 255) as u8;
        }
        sheets[0].put(&ground, at);
        sheets[1].put(&drawn(&text, long)?, at);
    }
    for (s, name) in sheets.iter().zip(["ground.png", "drawn.png"]) {
        s.save(&folder.join(name))?;
    }
    Ok(())
}
