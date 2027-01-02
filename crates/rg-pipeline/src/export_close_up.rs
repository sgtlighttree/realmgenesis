//! One close-up as pictures for Blender, compositing and game engines: the same products as the
//! whole-world rasters (`export_raster`), but the square itself, north up, not a map of the planet.

use crate::close_up::{CloseUp, Water};
use crate::export_raster::{exr::ExrWriter, png_rows, text, Files, HeightCoding, Pixels, SEA_GREY};
use crate::layers::{river_color, Layer};
use crate::World;
use rg_geo::DetMath;
use std::io::Write;
use std::path::{Path, PathBuf};

/// Write a close-up into the folder `dir` as `<name>.json` plus one file per product. Returns the
/// files written; they appear under their final names only when all are complete.
pub fn export_close_up(world: &World, close_up: &CloseUp, dir: &Path, name: &str) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let mut files = Files::default();
    let written = write_all(world, close_up, dir, name, &mut files);
    files.finish(written.is_ok())?;
    written?;
    Ok(files.names)
}

fn write_all(world: &World, c: &CloseUp, dir: &Path, name: &str, files: &mut Files) -> Result<(), String> {
    let w = c.window;
    let (n, size) = (w.n * w.n, w.n as u32);
    let surface: Vec<f32> = (0..n).map(|i| c.top_m(i)).collect();
    let (lo, hi) = surface.iter().fold((f32::MAX, f32::MIN), |(lo, hi), &h| (lo.min(h), hi.max(h)));
    let coding = HeightCoding::finest(0.125, lo, hi);

    let png_name = format!("{name}_height.png");
    let note = format!("Height above sea level: meters = (gray - {SEA_GREY}) * {}. Not a color image.", coding.step_m);
    let mut png16 = png_rows(files.create(dir, &png_name)?, size, size, Pixels::Grey16, &note)?;
    png16.write_all(&surface.iter().flat_map(|&h| coding.encode(h).to_be_bytes()).collect::<Vec<u8>>()).map_err(text)?;
    png16.finish().map_err(text)?;
    for (kind, what, metres) in [("height", "Height above sea level in meters, lakes filled", &surface), ("ground", "Height above sea level in meters, beds of lakes included", &c.height_m)] {
        let mut exr = ExrWriter::new(files.create(dir, &format!("{name}_{kind}.exr"))?, size, size, "Y", &format!("{what}. North up, {} m per pixel.", w.cell_m())).map_err(text)?;
        exr.write_rows(metres).map_err(text)?;
        exr.finish().map_err(text)?;
    }

    let rgb: Vec<u8> = c.paint(world, Layer::Satellite, None).as_chunks::<4>().0.iter().flat_map(|p| [p[0], p[1], p[2]]).collect();
    let mut albedo = png_rows(files.create(dir, &format!("{name}_albedo.png"))?, size, size, Pixels::Color, "Surface color without shading, sRGB.")?;
    albedo.write_all(&rgb).map_err(text)?;
    albedo.finish().map_err(text)?;

    let flag = |on: bool| if on { 255u8 } else { 0 };
    let mut rivers = river_cover(c);
    for (i, r) in rivers.iter_mut().enumerate() {
        // Only on dry land, so the water masks never overlap.
        if c.is_sea(i) || c.is_lake(i) {
            *r = 0;
        }
    }
    let masks: [(&str, &str, Vec<u8>); 4] = [
        ("land", "255 = land (lakes included), 0 = sea", (0..n).map(|i| flag(!c.is_sea(i))).collect()),
        ("lakes", "255 = lake", (0..n).map(|i| flag(c.is_lake(i))).collect()),
        ("rivers", "River line coverage, 0 to 255", rivers),
        ("fjords", "255 = fjord; it is sea in the land mask", (0..n).map(|i| flag(c.water[i] == Water::Fjord)).collect()),
    ];
    for (kind, note, mask) in &masks {
        let mut out = png_rows(files.create(dir, &format!("{name}_{kind}.png"))?, size, size, Pixels::Mask, note)?;
        out.write_all(mask).map_err(text)?;
        out.finish().map_err(text)?;
    }

    let (lat, lon) = (w.centre.z.clamp(-1.0, 1.0).asin_det().to_degrees(), w.centre.y.atan2_det(w.centre.x).to_degrees());
    let sidecar = serde_json::json!({
        "format": "realmgenesis-close-up",
        "version": 1,
        "seed": world.params.tectonics.seed,
        "projection": "gnomonic about the center, north up: a flat square that touches the planet in its middle",
        "centre_deg": { "lat": lat, "lon": lon },
        "radius_m": w.radius_m,
        "size_m": w.size_m,
        "pixels": w.n,
        "pixel_m": w.cell_m(),
        "pixel_grid": "Pixels are points: the centers of the first and the last one of a row are size_m apart.",
        "min_m": lo,
        "max_m": hi,
        "height_png": {
            "file": png_name,
            "bits": 16,
            "scale_m": coding.step_m,
            "offset_m": coding.offset_m(),
            "sea_level_grey": SEA_GREY,
            "formula": "meters = gray * scale_m + offset_m; land is gray > sea_level_grey",
            "color_space": "none (data)",
        },
        "height_exr": { "file": format!("{name}_height.exr"), "channel": "Y", "type": "float32", "unit": "m", "lakes": "filled", "color_space": "none (data)" },
        "ground_exr": { "file": format!("{name}_ground.exr"), "channel": "Y", "type": "float32", "unit": "m", "lakes": "their beds", "color_space": "none (data)" },
        "blender": {
            // An image runs to the outer sides of its pixels: one pixel more than from centre to centre.
            "plane_size_m": w.n as f64 * w.cell_m(),
            "displace_midlevel": SEA_GREY as f64 / 65_535.0,
            "displace_strength_m": 65_535.0 * coding.step_m,
        },
        "albedo": { "file": format!("{name}_albedo.png"), "color_space": "sRGB", "shading": "none", "rivers": "not drawn; use the river mask with river_srgb", "river_srgb": river_color(Layer::Satellite) },
        "masks": masks.iter().map(|(kind, note, _)| (kind.to_string(), serde_json::json!({ "file": format!("{name}_{kind}.png"), "meaning": note }))).collect::<serde_json::Map<_, _>>(),
    });
    let mut out = files.create(dir, &format!("{name}.json"))?;
    out.write_all(serde_json::to_string_pretty(&sidecar).map_err(text)?.as_bytes()).map_err(text)?;
    out.flush().map_err(text)
}

/// How much of each pixel is river, 0 to 255: in true width where that is more than a pixel,
/// thinner ones as soft lines a pixel wide.
fn river_cover(c: &CloseUp) -> Vec<u8> {
    let w = c.window;
    let mut out = vec![0u8; w.n * w.n];
    for line in c.rivers() {
        // The first and last point are guides.
        for pair in line[1..line.len() - 1].windows(2) {
            let half = (0.5 * pair[0].width_m as f64 / w.cell_m()).max(0.5);
            let (Some(a), Some(b)) = (w.place(pair[0].dir), w.place(pair[1].dir)) else { continue };
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let length2 = (dx * dx + dy * dy).max(1e-12);
            let reach = half + 0.5;
            let range = |p: f64, q: f64| ((p.min(q) - reach).ceil().max(0.0) as usize)..=((p.max(q) + reach).floor().clamp(0.0, (w.n - 1) as f64) as usize);
            for y in range(a.1, b.1) {
                for x in range(a.0, b.0) {
                    let (px, py) = (x as f64 - a.0, y as f64 - a.1);
                    let t = ((px * dx + py * dy) / length2).clamp(0.0, 1.0);
                    let far = (px - t * dx).hypot_det(py - t * dy);
                    let cover = ((reach - far).clamp(0.0, 1.0) * 255.0).round() as u8;
                    let at = &mut out[y * w.n + x];
                    *at = (*at).max(cover);
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::close_up::tests::with_rivers;
    use crate::close_up::SAMPLES;

    #[test]
    fn a_close_up_becomes_pictures() {
        let world = crate::alive::tests::small_world();
        let mut c = with_rivers();
        let n = SAMPLES;
        c.height_m[50 * n + 50] = -30.0; // the bed of a lake
        c.lake_level_m[50 * n + 50] = 420.0;
        let dir = std::env::temp_dir().join(format!("rg-close-up-test-{}", std::process::id()));
        let files = export_close_up(&world, &c, &dir, "x").unwrap();
        let read = |name: &str| {
            let mut r = png::Decoder::new(std::io::BufReader::new(std::fs::File::open(dir.join(name)).unwrap())).read_info().unwrap();
            let mut buf = vec![0; r.output_buffer_size().unwrap()];
            r.next_frame(&mut buf).unwrap();
            buf
        };
        let (height, land, lakes, rivers) = (read("x_height.png"), read("x_land.png"), read("x_lakes.png"), read("x_rivers.png"));
        let json: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("x.json")).unwrap()).unwrap();
        let found = std::fs::read_dir(&dir).unwrap().count();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!((files.len(), found), (9, 9));
        let step = json["height_png"]["scale_m"].as_f64().unwrap();
        assert_eq!(step, 0.125);
        assert!((json["blender"]["plane_size_m"].as_f64().unwrap() / c.window.size_m - n as f64 / (n - 1) as f64).abs() < 1e-9);
        let metres = |i: usize| (u16::from_be_bytes([height[2 * i], height[2 * i + 1]]) as f64 - SEA_GREY as f64) * step;
        assert_eq!((metres(0), metres(50 * n + 50), metres(950 * n)), (100.0, 420.0, -20.0));
        assert_eq!((land[0], land[50 * n + 50], land[950 * n]), (255, 255, 0));
        assert_eq!((lakes[0], lakes[50 * n + 50]), (0, 255));
        // The big river, dry land beside it, and the sea it ends in.
        assert_eq!((rivers[700 * n + 500] > 240, rivers[700 * n + 510], rivers[901 * n + 500]), (true, 0, 0));
        assert!(rivers[300 * n + 400] > 100, "the small one");
    }
}
