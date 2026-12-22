//! Whole-world rasters for Blender, compositing and game engines (R5,
//! `docs/design/exports-raster.md`, which also has import recipes).
//!
//! All images are **equirectangular** (plate carrée) with the same pixel grid: row 0 is the
//! north edge, column 0 starts at 180° W, and pixel centres sit at half steps. That is what a
//! UV-mapped sphere expects, so the left and right edges join without a doubled column.
//!
//! Heights are the displayed surface ([`crate::terrain_sampler`]), not a separate
//! interpolation: what you see in the app is what you get in the file. At lakes this is the
//! lake **bed**, as in the app.
//!
//! The export works through the image in bands of rows, so memory stays small at any width.

pub mod exr;

use crate::layers::{self, dir, lat_of_row, lon_of_col};
use crate::World;
use exr::ExrWriter;
use rg_terrain::TerrainSampler;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Rows computed and written at a time (a multiple of the EXR block size).
const BAND_ROWS: u32 = 64;

/// Widest image we write. Wider than this belongs in tiles.
pub const MAX_WIDTH: u32 = 32_768;

/// How metres become 16-bit grey levels: `metres = (grey − 32768) · step_m`.
///
/// Sea level is always grey 32768, the middle of the range, and the step is a power of two
/// (0.5 m unless the world's relief needs more). A stretch from the lowest to the highest
/// point would be up to 1.6× finer, but then every world has its own sea level and scale,
/// and importers need them typed in again. 32768 is also Unreal's landscape zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeightCoding {
    pub step_m: f64,
}

/// The grey level of sea level.
pub const SEA_GREY: u16 = 32_768;

impl HeightCoding {
    /// The coding for heights between `min_m` and `max_m`, with some headroom: the displayed
    /// surface is a spline, which can overshoot the samples a little.
    pub fn for_range(min_m: f32, max_m: f32) -> Self {
        let reach = 1.1 * (min_m.abs().max(max_m.abs()) as f64);
        let mut step_m = 0.5;
        while reach > step_m * 32_767.0 {
            step_m *= 2.0;
        }
        Self { step_m }
    }

    /// The nearest grey level, except that land never rounds down to sea level: `grey > 32768`
    /// is land and nothing else is, exactly as in the masks.
    pub fn encode(self, h_m: f32) -> u16 {
        let steps = (h_m as f64 / self.step_m).round();
        let steps = if h_m > 0.0 { steps.max(1.0) } else { steps };
        (steps + SEA_GREY as f64).clamp(0.0, 65_535.0) as u16
    }

    pub fn decode(self, grey: u16) -> f64 {
        (grey as f64 - SEA_GREY as f64) * self.step_m
    }

    /// Metres at grey 0 (the `offset` of `metres = grey · scale + offset`).
    pub fn offset_m(self) -> f64 {
        self.decode(0)
    }
}

/// Computes the images band by band. Every product is derived from the same heights, so a
/// pixel's colour, masks and height always agree about land and water.
pub struct RasterRows<'a> {
    pub world: &'a World,
    pub width: u32,
    pub height: u32,
    sampler: TerrainSampler,
}

impl<'a> RasterRows<'a> {
    /// `width` must be even; the image is `width × width/2`.
    pub fn new(world: &'a World, width: u32) -> Result<Self, String> {
        if width < 2 || !width.is_multiple_of(2) || width > MAX_WIDTH {
            return Err(format!("export width must be even and between 2 and {MAX_WIDTH}, not {width}"));
        }
        Ok(Self { world, width, height: width / 2, sampler: crate::terrain_sampler(world) })
    }

    /// Heights of rows `y0 .. y0 + rows`, metres above sea level.
    pub fn heights(&self, y0: u32, rows: u32) -> Vec<f32> {
        let mut out = vec![0f32; (rows * self.width) as usize];
        layers::par_rows(&mut out, self.width as usize, |y, row| {
            let lat = lat_of_row(y0 + y as u32, self.height);
            for (x, v) in row.iter_mut().enumerate() {
                *v = self.sampler.macro_height(dir(lat, lon_of_col(x as u32, self.width))) as f32;
            }
        });
        out
    }
}

/// Export the world into the folder `dir` as `<name>.json` plus one file per product.
/// Returns the files written.
///
/// `on_progress` gets the finished share (0..1); returning false stops the export. Files
/// appear under their final names only when everything has been written, so a stopped export
/// leaves an earlier one untouched.
pub fn export_rasters(world: &World, width: u32, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let mut files = Files::default();
    let written = write_all(world, width, dir, name, on_progress, &mut files);
    files.finish(written.is_ok())?;
    written?;
    Ok(files.names)
}

fn write_all(world: &World, width: u32, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool, files: &mut Files) -> Result<(), String> {
    let rows = RasterRows::new(world, width)?;
    let height = rows.height;
    let (lo, hi) = world.tectonics.height_m.min_max();
    let coding = HeightCoding::for_range(lo, hi);
    let radius_m = world.params.tectonics.radius_m;

    let png_name = format!("{name}_height.png");
    let exr_name = format!("{name}_height.exr");
    let png_note = format!("Height above sea level: metres = (grey - {SEA_GREY}) * {}. Equirectangular, not a colour image.", coding.step_m);
    let mut png16 = png_rows(files.create(dir, &png_name)?, width, height, Pixels::Height16, &png_note)?;
    let exr_note = format!("Height above sea level in metres. Equirectangular, 180 W at the left edge, north up. Planet radius {radius_m} m.");
    let mut exr = ExrWriter::new(files.create(dir, &exr_name)?, width, height, "Y", &exr_note).map_err(text)?;

    let (mut min_m, mut max_m) = (f32::MAX, f32::MIN);
    for y0 in (0..height).step_by(BAND_ROWS as usize) {
        if !on_progress(y0 as f64 / height as f64) {
            return Err("export stopped".into());
        }
        let h = rows.heights(y0, BAND_ROWS.min(height - y0));
        for &v in &h {
            min_m = min_m.min(v);
            max_m = max_m.max(v);
        }
        let grey: Vec<u8> = h.iter().flat_map(|&v| coding.encode(v).to_be_bytes()).collect(); // PNG is big-endian
        png16.write_all(&grey).map_err(text)?;
        exr.write_rows(&h).map_err(text)?;
    }
    png16.finish().map_err(text)?;
    exr.finish().map_err(text)?;

    let equator_m = 2.0 * std::f64::consts::PI * radius_m;
    let sidecar = serde_json::json!({
        "format": "realmgenesis-raster",
        "version": 1,
        "seed": world.params.tectonics.seed,
        "projection": "equirectangular",
        "bounds_deg": { "west": -180, "east": 180, "south": -90, "north": 90 },
        "width": width,
        "height": height,
        "pixel_grid": "Pixels are areas. Centre of column x: lon = -180 + (x + 0.5) * 360 / width. Centre of row y: lat = 90 - (y + 0.5) * 180 / height.",
        "radius_m": radius_m,
        "pixel_m_at_equator": equator_m / width as f64,
        // Pixels finer than this only interpolate: the world holds no more detail.
        "world_cell_m": equator_m / 4.0 / world.tectonics.height_m.res as f64,
        "sea_level_m": 0,
        "min_m": min_m,
        "max_m": max_m,
        "lakes": "heights are the lake bed",
        "height_png": {
            "file": png_name,
            "bits": 16,
            "scale_m": coding.step_m,
            "offset_m": coding.offset_m(),
            "sea_level_grey": SEA_GREY,
            "formula": "metres = grey * scale_m + offset_m; land is grey > sea_level_grey",
            "color_space": "none (data)",
        },
        "height_exr": { "file": exr_name, "channel": "Y", "type": "float32", "unit": "m", "color_space": "none (data)" },
    });
    let mut out = files.create(dir, &format!("{name}.json"))?;
    out.write_all(serde_json::to_string_pretty(&sidecar).map_err(text)?.as_bytes()).map_err(text)?;
    out.flush().map_err(text)
}

pub(crate) fn text(e: impl std::fmt::Display) -> String {
    e.to_string()
}

/// Files being written. They get a `.part` suffix until the whole export has succeeded.
#[derive(Default)]
struct Files {
    names: Vec<PathBuf>,
}

impl Files {
    fn create(&mut self, dir: &Path, name: &str) -> Result<BufWriter<File>, String> {
        let path = dir.join(name);
        let file = File::create(part(&path)).map_err(|e| format!("can't create {}: {e}", path.display()))?;
        self.names.push(path);
        Ok(BufWriter::with_capacity(1 << 20, file))
    }

    /// Give the files their final names, or remove them if the export failed.
    fn finish(&self, ok: bool) -> Result<(), String> {
        for path in &self.names {
            if ok {
                std::fs::rename(part(path), path).map_err(|e| format!("can't write {}: {e}", path.display()))?;
            } else {
                let _ = std::fs::remove_file(part(path));
            }
        }
        Ok(())
    }
}

fn part(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".part");
    s.into()
}

/// The kinds of PNG we write.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Pixels {
    /// 16-bit grey heights.
    Height16,
}

/// A PNG that takes its rows as they come (`write_all`), then `finish`.
pub(crate) fn png_rows<W: Write>(out: W, width: u32, height: u32, pixels: Pixels, note: &str) -> Result<png::StreamWriter<'static, W>, String> {
    let mut enc = png::Encoder::new(out, width, height);
    let (color, depth) = match pixels {
        Pixels::Height16 => (png::ColorType::Grayscale, png::BitDepth::Sixteen),
    };
    enc.set_color(color);
    enc.set_depth(depth);
    enc.add_text_chunk("Comment".into(), note.into()).map_err(text)?;
    enc.write_header().and_then(|w| w.into_stream_writer_with_size(1 << 16)).map_err(text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{generate, WorldParams};
    use rg_geo::CubeField;

    fn small_world() -> World {
        let mut p = WorldParams::default();
        p.tectonics.res = 32;
        generate(&p)
    }

    /// An empty folder for one test's files.
    fn folder(test: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("rg-export-{}-{test}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    fn read_png(path: &Path) -> (png::OutputInfo, Vec<u8>) {
        let mut r = png::Decoder::new(std::io::BufReader::new(File::open(path).unwrap())).read_info().unwrap();
        let mut buf = vec![0; r.output_buffer_size().unwrap()];
        let info = r.next_frame(&mut buf).unwrap();
        (info, buf)
    }

    fn read_grey16(path: &Path) -> Vec<u16> {
        let (info, buf) = read_png(path);
        assert_eq!((info.color_type, info.bit_depth), (png::ColorType::Grayscale, png::BitDepth::Sixteen));
        buf.as_chunks::<2>().0.iter().map(|b| u16::from_be_bytes(*b)).collect()
    }

    #[test]
    fn coding_keeps_heights_within_a_step_and_the_coast_exact() {
        for (lo, hi, step) in [(-10_994.0, 8_849.0, 0.5), (-200.0, 100.0, 0.5), (-11_000.0, 24_000.0, 1.0)] {
            let c = HeightCoding::for_range(lo, hi);
            assert_eq!(c.step_m, step);
            for k in 0..=10_000 {
                let h = lo + (hi - lo) * k as f32 / 10_000.0;
                let g = c.encode(h);
                assert!((c.decode(g) - h as f64).abs() <= step, "{h} -> {g}");
                assert_eq!(g > SEA_GREY, h > 0.0, "{h} -> {g}");
            }
        }
        let c = HeightCoding { step_m: 0.5 };
        assert_eq!((c.encode(0.0), c.encode(0.01), c.encode(-0.01)), (SEA_GREY, SEA_GREY + 1, SEA_GREY));
        assert_eq!(c.offset_m(), -16_384.0);
    }

    /// The files hold what the world's own sampler returns, at the documented positions.
    #[test]
    fn files_match_the_worlds_sampler() {
        let world = small_world();
        let out = folder("sampler");
        let files = export_rasters(&world, 250, &out, "w", &|_| true).unwrap();
        assert!(files.iter().all(|f| f.exists()));
        let (w, h, metres) = exr::read_back(&std::fs::read(out.join("w_height.exr")).unwrap());
        assert_eq!((w, h), (250, 125));
        let grey = read_grey16(&out.join("w_height.png"));
        let info: serde_json::Value = serde_json::from_slice(&std::fs::read(out.join("w.json")).unwrap()).unwrap();
        let num = |v: &serde_json::Value| v.as_f64().unwrap();
        let (scale, offset) = (num(&info["height_png"]["scale_m"]), num(&info["height_png"]["offset_m"]));

        let sampler = crate::terrain_sampler(&world);
        for y in 0..h {
            for x in 0..w {
                // The sidecar's own formula, in degrees.
                let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / w as f64).to_radians();
                let lat = (90.0 - (y as f64 + 0.5) * 180.0 / h as f64).to_radians();
                let truth = sampler.macro_height(dir(lat, lon));
                let k = y * w + x;
                assert!((metres[k] as f64 - truth).abs() < 0.01, "EXR at {x},{y}");
                assert!((grey[k] as f64 * scale + offset - truth).abs() <= scale + 0.01, "PNG at {x},{y}");
            }
        }
        let max = metres.iter().copied().fold(f32::MIN, f32::max);
        assert_eq!(num(&info["max_m"]) as f32, max);
        assert_eq!(num(&info["radius_m"]), world.params.tectonics.radius_m);
        std::fs::remove_dir_all(out).unwrap();
    }

    /// North is up, column 0 is at 180° W and east is to the right.
    #[test]
    fn orientation() {
        let mut world = small_world();
        // Height rises to the north, more gently to 90° E.
        world.tectonics.height_m = CubeField::from_fn(64, |d| (d.z * 4000.0 + d.y * 1000.0) as f32);
        let rows = RasterRows::new(&world, 360).unwrap();
        let h = rows.heights(0, rows.height);
        let at = |x: usize, y: usize| h[y * 360 + x];
        assert!(at(0, 0) > 3900.0 && at(0, 179) < -3900.0, "north is the top row");
        assert!((at(270, 90) - 1000.0).abs() < 60.0, "90° E is three quarters across");
        assert!((at(90, 90) + 1000.0).abs() < 60.0, "90° W is one quarter across");
        assert!((at(0, 90) - at(359, 90)).abs() < 40.0, "the edges meet at 180°");
    }

    #[test]
    fn a_stopped_export_leaves_the_old_files_alone() {
        let world = small_world();
        let out = folder("stop");
        std::fs::create_dir_all(&out).unwrap();
        std::fs::write(out.join("w_height.png"), b"old").unwrap();
        assert!(export_rasters(&world, 256, &out, "w", &|share| share < 0.4).is_err());
        assert_eq!(std::fs::read(out.join("w_height.png")).unwrap(), b"old");
        assert_eq!(std::fs::read_dir(&out).unwrap().count(), 1, "no leftovers");
        assert!(export_rasters(&world, 255, &out, "w", &|_| true).is_err(), "odd width");
        std::fs::remove_dir_all(out).unwrap();
    }
}
