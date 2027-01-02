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

use crate::layers::{self, dir, lat_of_row, lon_of_col, ClimateSample, Layer, RIVER_FIELD_BIAS, RIVER_FIELD_SPAN};
use crate::alive::{Areas, atlas, rg_realms::NOBODY};
use crate::clouds::{self, Weather};
use crate::fjords::{coverage, fjord_lines};
use crate::palette::Rgb;
use crate::World;
use exr::ExrWriter;
use crate::picture::View;
use glam::{DVec2, DVec3};
use rg_geo::{CubeField, DetMath, MapProjection};
use rg_tectonics::util::par_map;
use rg_terrain::{lake_share, TerrainSampler};
use std::collections::BTreeMap;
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
        Self::finest(0.5, min_m, max_m)
    }

    /// The same with another step (a power of two) to start from.
    pub fn finest(mut step_m: f64, min_m: f32, max_m: f32) -> Self {
        let reach = 1.1 * (min_m.abs().max(max_m.abs()) as f64);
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
    ground: Ground<'a>,
}

impl<'a> RasterRows<'a> {
    /// `width` must be even; the image is `width × width/2`.
    pub fn new(world: &'a World, width: u32) -> Result<Self, String> {
        if width < 2 || !width.is_multiple_of(2) || width > MAX_WIDTH {
            return Err(format!("export width must be even and between 2 and {MAX_WIDTH}, not {width}"));
        }
        Ok(Self { world, width, height: width / 2, ground: Ground::new(world) })
    }

    /// Heights of rows `y0 .. y0 + rows`, metres above sea level.
    pub fn heights(&self, y0: u32, rows: u32) -> Vec<f32> {
        let mut out = vec![0f32; (rows * self.width) as usize];
        layers::par_rows(&mut out, self.width as usize, |y, row| {
            let lat = lat_of_row(y0 + y as u32, self.height);
            for (x, v) in row.iter_mut().enumerate() {
                *v = self.ground.height_m(dir(lat, lon_of_col(x as u32, self.width)));
            }
        });
        out
    }

    /// Lake pixels (true) of the rows starting at `y0`, given their heights.
    pub fn lakes(&self, y0: u32, heights: &[f32]) -> Vec<bool> {
        let mut out = vec![false; heights.len()];
        let w = self.width as usize;
        layers::par_rows(&mut out, w, |y, row| {
            let lat = lat_of_row(y0 + y as u32, self.height);
            for (x, v) in row.iter_mut().enumerate() {
                *v = self.ground.is_lake(dir(lat, lon_of_col(x as u32, self.width)), heights[y * w + x]);
            }
        });
        out
    }

    /// Unshaded surface colour (sRGB bytes, 3 per pixel) of the rows starting at `y0`.
    pub fn albedo(&self, y0: u32, heights: &[f32], lakes: &[bool]) -> Vec<u8> {
        let mut out = vec![0u8; heights.len() * 3];
        let w = self.width as usize;
        layers::par_rows(&mut out, w * 3, |y, row| {
            let lat = lat_of_row(y0 + y as u32, self.height);
            for (x, px) in row.as_chunks_mut::<3>().0.iter_mut().enumerate() {
                let k = y * w + x;
                *px = self.ground.color(lat, lon_of_col(x as u32, self.width), heights[k], lakes[k]);
            }
        });
        out
    }
}

/// The world's surface at a point: the one definition of height, lake and colour that all
/// exports share.
pub(crate) struct Ground<'a> {
    world: &'a World,
    sampler: TerrainSampler,
    /// Lake depths with the specks removed, as the app draws them.
    lakes: Option<CubeField<f32>>,
}

impl<'a> Ground<'a> {
    pub(crate) fn new(world: &'a World) -> Self {
        Self { world, sampler: crate::terrain_sampler(world), lakes: layers::shown_lakes(world) }
    }

    pub(crate) fn height_m(&self, d: DVec3) -> f32 {
        self.sampler.macro_height(d) as f32
    }

    /// The app's rule (`Equirect::bake`): the lakes and shores the globe shows.
    pub(crate) fn is_lake(&self, d: DVec3, height_m: f32) -> bool {
        height_m > 0.0 && self.lakes.as_ref().is_some_and(|l| lake_share(l, d) > 0.0)
    }

    /// How far `d` is inside a lake: positive exactly where [`Self::is_lake`] says so. For
    /// tracing outlines, which need a value on both sides.
    pub(crate) fn lake_margin(&self, d: DVec3) -> f64 {
        self.lakes.as_ref().map_or(-0.5, |l| lake_share(l, d).min(self.height_m(d) as f64))
    }

    /// The satellite layer's colour. It has no hillshade; the renderer lights it separately.
    pub(crate) fn color(&self, lat: f64, lon: f64, height_m: f32, lake: bool) -> Rgb {
        if lake {
            return layers::satellite_lake(&ClimateSample::at(self.world, lat, lon, height_m));
        }
        // The satellite colours count exactly 0 m as land; the masks and heights as sea.
        let h = if height_m > 0.0 { height_m } else { height_m.min(-0.01) };
        layers::satellite(&ClimateSample::at(self.world, lat, lon, h), h, lat)
    }
}

/// River line coverage (0..255) from a byte of [`layers::bake_rivers`]: a soft-edged line one
/// pixel wide, a little wider for big rivers. Rivers are far narrower than a pixel, so this is
/// a map line and not the river's true width.
fn river_coverage(field: u8) -> u8 {
    if field == 255 {
        return 0; // no river near
    }
    let from_line_px = field as f64 / 255.0 * RIVER_FIELD_SPAN - RIVER_FIELD_BIAS;
    ((1.0 - from_line_px).clamp(0.0, 1.0) * 255.0).round() as u8
}

/// Export the world into the folder `dir` as `<name>.json` plus one file per product.
/// Returns the files written.
///
/// `weather`: which clouds. `on_progress` gets the finished share (0..1); returning false stops the export. Files
/// appear under their final names only when everything has been written, so a stopped export
/// leaves an earlier one untouched.
pub fn export_rasters(world: &World, width: u32, weather: Weather, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let mut files = Files::default();
    let written = write_all(world, width, weather, dir, name, on_progress, &mut files);
    files.finish(written.is_ok())?;
    written?;
    Ok(files.names)
}

fn write_all(world: &World, width: u32, weather: Weather, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool, files: &mut Files) -> Result<(), String> {
    let rows = RasterRows::new(world, width)?;
    let height = rows.height;
    let (lo, hi) = world.tectonics.height_m.min_max();
    let coding = HeightCoding::for_range(lo, hi);
    let radius_m = world.params.tectonics.radius_m;

    let png_name = format!("{name}_height.png");
    let exr_name = format!("{name}_height.exr");
    let png_note = format!("Height above sea level: meters = (gray - {SEA_GREY}) * {}. Equirectangular, not a color image.", coding.step_m);
    let mut png16 = png_rows(files.create(dir, &png_name)?, width, height, Pixels::Grey16, &png_note)?;
    let exr_note = format!("Height above sea level in meters. Equirectangular, 180 W at the left edge, north up. Planet radius {radius_m} m.");
    let mut exr = ExrWriter::new(files.create(dir, &exr_name)?, width, height, "Y", &exr_note).map_err(text)?;

    let albedo_name = format!("{name}_albedo.png");
    let mut albedo = png_rows(files.create(dir, &albedo_name)?, width, height, Pixels::Color, "Surface color without shading, sRGB. Equirectangular.")?;
    let mut mask = |kind: &str, note: &str| {
        let file = format!("{name}_{kind}.png");
        png_rows(files.create(dir, &file)?, width, height, Pixels::Mask, note).map(|w| (file, w))
    };
    let (land_name, mut land_png) = mask("land", "255 = land (lakes included), 0 = ocean")?;
    let (lakes_name, mut lakes_png) = mask("lakes", "255 = lake")?;
    let (rivers_name, mut rivers_png) = mask("rivers", "River line coverage, 0 to 255")?;
    let (fjords_name, mut fjords_png) = mask("fjords", "Part of the pixel that is fjord, 0 to 255")?;
    let (clouds_name, mut clouds_png) = mask("clouds", "Clouds of one day: 0 = clear, 255 = nothing of the ground is seen")?;
    // As fine as the picture, down to 5 km on the Earth.
    let sky = clouds::clouds(world, weather, (width / 4).clamp(16, 2048));
    let fjords = world.hydrology.as_ref().map_or(BTreeMap::new(), |hy| coverage(&fjord_lines(hy, &rows.ground.sampler, 3), radius_m, width, height));
    // One byte per pixel for the whole image: the only product that isn't made in bands.
    let river_field = world.hydrology.as_ref().map(|hy| layers::bake_rivers(width, height, &hy.rivers, &[]));

    // States, cultures and religions: a coloured map and one with a grey level for each (`atlas::key`).
    let mut people = Vec::new();
    if let Some(a) = &crate::alive::as_drawn(world) {
        for (kind, layer) in [("states", Layer::States), ("cultures", Layer::Cultures), ("religions", Layer::Religions)] {
            let Some(areas) = Areas::new(a, layer, width, height) else { continue };
            let note = format!("Map of {kind}, sRGB; see {name}_peoples.json. Equirectangular.");
            let color = png_rows(files.create(dir, &format!("{name}_{kind}.png"))?, width, height, Pixels::Color, &note)?;
            let note = format!("One gray level for each of the {kind}, 0 = none; see {name}_peoples.json. Not a color image.");
            let id = png_rows(files.create(dir, &format!("{name}_{kind}_id.png"))?, width, height, Pixels::Grey16, &note)?;
            people.push((areas, color, id));
        }
    }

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

        let lakes = rows.lakes(y0, &h);
        albedo.write_all(&rows.albedo(y0, &h, &lakes)).map_err(text)?;
        let land: Vec<u8> = h.iter().map(|&v| if v > 0.0 { 255 } else { 0 }).collect();
        land_png.write_all(&land).map_err(text)?;
        let lake: Vec<u8> = lakes.iter().map(|&l| if l { 255 } else { 0 }).collect();
        lakes_png.write_all(&lake).map_err(text)?;
        // Fjords and rivers only on dry land, so the water masks never overlap.
        let first = (y0 * width) as usize;
        let mut fjord = vec![0u8; h.len()];
        for (&k, &part) in fjords.range(first..first + h.len()) {
            if h[k - first] > 0.0 && !lakes[k - first] {
                fjord[k - first] = part;
            }
        }
        fjords_png.write_all(&fjord).map_err(text)?;
        let river: Vec<u8> = (0..h.len())
            .map(|k| match &river_field {
                Some(f) if h[k] > 0.0 && !lakes[k] => river_coverage(f[first + k]).min(255 - fjord[k]),
                _ => 0,
            })
            .collect();
        rivers_png.write_all(&river).map_err(text)?;
        let cloud: Vec<u8> = par_map(h.len(), |k| {
            let (x, y) = (k as u32 % width, y0 + k as u32 / width);
            (sky.at(layers::dir(lat_of_row(y, height), lon_of_col(x, width))).0 * 255.0).round() as u8
        });
        clouds_png.write_all(&cloud).map_err(text)?;
        for (areas, color, id) in &mut people {
            let (mut colors, mut ids) = (Vec::with_capacity(h.len() * 3), Vec::with_capacity(h.len() * 2));
            for (k, &v) in h.iter().enumerate() {
                let (x, y) = (k % width as usize, y0 as usize + k / width as usize);
                // Areas run on into coastal water; on the maps they end at the coast.
                let owner = if v > 0.0 { areas.owner(x, y) } else { NOBODY };
                let there = if v > 0.0 { areas.colour(x, y).unwrap_or(layers::NOBODYS_LAND) } else { layers::PEOPLE_SEA };
                colors.extend_from_slice(&there);
                ids.extend_from_slice(&owner.wrapping_add(1).to_be_bytes()); // NOBODY is the largest number: 0
            }
            color.write_all(&colors).map_err(text)?;
            id.write_all(&ids).map_err(text)?;
        }
    }
    for (_, color, id) in people {
        color.finish().map_err(text)?;
        id.finish().map_err(text)?;
    }
    if let Some(a) = &world.alive {
        let mut out = files.create(dir, &format!("{name}_peoples.json"))?;
        out.write_all(serde_json::to_string_pretty(&atlas::key(a)).map_err(text)?.as_bytes()).map_err(text)?;
        out.flush().map_err(text)?;
    }
    for p in [albedo, land_png, lakes_png, rivers_png, fjords_png, clouds_png] {
        p.finish().map_err(text)?;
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
            "formula": "meters = gray * scale_m + offset_m; land is gray > sea_level_grey",
            "color_space": "none (data)",
        },
        "height_exr": { "file": exr_name, "channel": "Y", "type": "float32", "unit": "m", "color_space": "none (data)" },
        "albedo": { "file": albedo_name, "color_space": "sRGB", "shading": "none", "rivers": "not drawn; use the river mask with river_srgb", "river_srgb": layers::river_color(Layer::Satellite) },
        "masks": {
            "color_space": "none (data)",
            "land": { "file": land_name, "meaning": "255 = land (lakes included), 0 = ocean" },
            "lakes": { "file": lakes_name, "meaning": "255 = lake" },
            "rivers": { "file": rivers_name, "meaning": "0..255 line coverage; lines are about one pixel wide, not true widths" },
            "fjords": { "file": fjords_name, "meaning": "0..255 = part of the pixel that is fjord, in true width; heights and the land mask don't have them" },
            "clouds": { "file": clouds_name, "meaning": "0..255 = how much of the ground clouds hide; use it as the alpha of white" },
        },
        "peoples": world.alive.as_ref().map(|_| format!("{name}_peoples.json")),
    });
    let mut out = files.create(dir, &format!("{name}.json"))?;
    out.write_all(serde_json::to_string_pretty(&sidecar).map_err(text)?.as_bytes()).map_err(text)?;
    out.flush().map_err(text)
}

/// The whole world in any projection, as pictures `long_side` pixels long: `<name>_height.png` (as
/// in [`export_rasters`], sea level beside the map), `<name>_albedo.png`, `<name>_land.png`,
/// `<name>_map.png` (255 where there is map, 0 beside it) and `<name>.json`. For a sphere in
/// another program use [`export_rasters`]: that needs the plain grid.
pub fn export_projected(world: &World, what: MapProjection, long_side: u32, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let mut files = Files::default();
    let written = write_projected(world, what, long_side, dir, name, on_progress, &mut files);
    files.finish(written.is_ok())?;
    written?;
    Ok(files.names)
}

fn write_projected(world: &World, what: MapProjection, long_side: u32, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool, files: &mut Files) -> Result<(), String> {
    if !(16..=MAX_WIDTH).contains(&long_side) {
        return Err(format!("a picture can be 16 to {MAX_WIDTH} pixels long, not {long_side}"));
    }
    let view = View { map: None, world: what, long_side };
    let sheet = view.sheet(world)?;
    let [width, height] = view.size();
    let ground = Ground::new(world);
    let (lo, hi) = world.tectonics.height_m.min_max();
    let coding = HeightCoding::for_range(lo, hi);
    let label = what.kind.label();
    let note = format!("Height above sea level: meters = (gray - {SEA_GREY}) * {}. {label}, not a color image.", coding.step_m);
    let names = ["height", "albedo", "land", "map"].map(|k| format!("{name}_{k}.png"));
    let mut heights = png_rows(files.create(dir, &names[0])?, width, height, Pixels::Grey16, &note)?;
    let mut albedo = png_rows(files.create(dir, &names[1])?, width, height, Pixels::Color, &format!("Surface color without shading, sRGB. {label}."))?;
    let mut land = png_rows(files.create(dir, &names[2])?, width, height, Pixels::Mask, "255 = land (lakes included), 0 = ocean")?;
    let mut inside = png_rows(files.create(dir, &names[3])?, width, height, Pixels::Mask, "255 = map, 0 = beside the map")?;
    for y0 in (0..height).step_by(BAND_ROWS as usize) {
        if !on_progress(y0 as f64 / height as f64) {
            return Err("export stopped".into());
        }
        let rows = BAND_ROWS.min(height - y0);
        // Height and colour of each pixel that is on the map.
        type Seen = Option<(f32, Rgb)>;
        let seen: Vec<Seen> = par_map((width * rows) as usize, |k| {
            let k = k as u32;
            let d = sheet.unplace(DVec2::new((k % width) as f64 + 0.5, (y0 + k / width) as f64 + 0.5))?;
            let h = ground.height_m(d);
            let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
            Some((h, ground.color(lat, lon, h, ground.is_lake(d, h))))
        });
        let bytes = |f: &dyn Fn(&Seen) -> u8| seen.iter().map(f).collect::<Vec<u8>>();
        let grey: Vec<u8> = seen.iter().flat_map(|s| s.map_or(SEA_GREY, |s| coding.encode(s.0)).to_be_bytes()).collect();
        heights.write_all(&grey).map_err(text)?;
        albedo.write_all(&seen.iter().flat_map(|s| s.map_or([255; 3], |s| s.1)).collect::<Vec<u8>>()).map_err(text)?;
        land.write_all(&bytes(&|s| if s.is_some_and(|s| s.0 > 0.0) { 255 } else { 0 })).map_err(text)?;
        inside.write_all(&bytes(&|s| if s.is_some() { 255 } else { 0 })).map_err(text)?;
    }
    heights.finish().map_err(text)?;
    for p in [albedo, land, inside] {
        p.finish().map_err(text)?;
    }
    let radius_m = world.params.tectonics.radius_m;
    let sidecar = serde_json::json!({
        "format": "realmgenesis-projected",
        "version": 1,
        "seed": world.params.tectonics.seed,
        "projection": what,
        "true_areas": what.kind.true_areas(),
        "true_angles": what.kind.true_angles(),
        "width": width,
        "height": height,
        "radius_m": radius_m,
        // At the equator or in the middle of the map; elsewhere the scale differs.
        "pixel_m_in_the_middle": view.km_per_px(world) * 1000.0,
        "height_png": { "file": names[0], "scale_m": coding.step_m, "offset_m": coding.offset_m(), "sea_level_grey": SEA_GREY },
        "albedo": names[1],
        "land": names[2],
        "map": names[3],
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
pub(crate) struct Files {
    pub(crate) names: Vec<PathBuf>,
}

impl Files {
    pub(crate) fn create(&mut self, dir: &Path, name: &str) -> Result<BufWriter<File>, String> {
        let path = dir.join(name);
        let file = File::create(part(&path)).map_err(|e| format!("can't create {}: {e}", path.display()))?;
        self.names.push(path);
        Ok(BufWriter::with_capacity(1 << 20, file))
    }

    /// Give the files their final names, or remove them if the export failed.
    pub(crate) fn finish(&self, ok: bool) -> Result<(), String> {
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
    /// 16-bit grey: heights, or the id of a state.
    Grey16,
    /// 8-bit sRGB colour.
    Color,
    /// 8-bit grey mask.
    Mask,
    /// 8-bit red, green and blue that are numbers, not colour.
    Normal,
    /// Four 8-bit masks in one: red, green, blue and alpha.
    Four,
}

/// A PNG that takes its rows as they come (`write_all`), then `finish`.
pub(crate) fn png_rows<W: Write>(out: W, width: u32, height: u32, pixels: Pixels, note: &str) -> Result<png::StreamWriter<'static, W>, String> {
    png_encoder(out, width, height, pixels, note)?.write_header().and_then(|w| w.into_stream_writer_with_size(1 << 16)).map_err(text)
}

pub(crate) fn png_encoder<W: Write>(out: W, width: u32, height: u32, pixels: Pixels, note: &str) -> Result<png::Encoder<'static, W>, String> {
    let mut enc = png::Encoder::new(out, width, height);
    let (color, depth) = match pixels {
        Pixels::Grey16 => (png::ColorType::Grayscale, png::BitDepth::Sixteen),
        Pixels::Color => (png::ColorType::Rgb, png::BitDepth::Eight),
        Pixels::Mask => (png::ColorType::Grayscale, png::BitDepth::Eight),
        Pixels::Normal => (png::ColorType::Rgb, png::BitDepth::Eight),
        Pixels::Four => (png::ColorType::Rgba, png::BitDepth::Eight),
    };
    if pixels == Pixels::Color {
        enc.set_source_srgb(png::SrgbRenderingIntent::Perceptual);
    }
    enc.set_color(color);
    enc.set_depth(depth);
    enc.add_text_chunk("Comment".into(), note.into()).map_err(text)?;
    Ok(enc)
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
    fn a_projected_export() {
        let world = crate::vector::tests::eroded_world();
        let dir = std::env::temp_dir().join(format!("rg-projected-{}", std::process::id()));
        let what = MapProjection { kind: rg_geo::ProjectionKind::Mollweide, middle_deg: [0.0, 90.0], turn_deg: 0.0 };
        let files = export_projected(world, what, 200, &dir, "m", &|_| true).unwrap();
        assert_eq!(files.len(), 5);
        let read = |name: &str| {
            let mut r = png::Decoder::new(std::io::BufReader::new(File::open(dir.join(name)).unwrap())).read_info().unwrap();
            let mut data = vec![0; r.output_buffer_size().unwrap()];
            r.next_frame(&mut data).unwrap();
            data
        };
        let (height, land, inside) = (read("m_height.png"), read("m_land.png"), read("m_map.png"));
        // An ellipse fills π/4 of its box, which here has 0.3% of the width as room on each side.
        let share = inside.iter().filter(|&&v| v == 255).count() as f64 / inside.len() as f64;
        assert!((share - std::f64::consts::FRAC_PI_4 / (1.006 * 1.012)).abs() < 0.01, "{share}");
        for (k, &l) in land.iter().enumerate() {
            let grey = u16::from_be_bytes([height[2 * k], height[2 * k + 1]]);
            assert_eq!(grey > SEA_GREY, l == 255);
            assert!(l == 0 || inside[k] == 255);
        }
        let json: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("m.json")).unwrap()).unwrap();
        assert_eq!(serde_json::from_value::<MapProjection>(json["projection"].clone()).unwrap(), what);
        std::fs::remove_dir_all(&dir).unwrap();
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
        let files = export_rasters(&world, 250, Weather::default(), &out, "w", &|_| true).unwrap();
        assert!(files.iter().all(|f| f.exists()));
        let (w, h, metres) = exr::read_back(&std::fs::read(out.join("w_height.exr")).unwrap());
        assert_eq!((w, h), (250, 125));
        let grey = read_grey16(&out.join("w_height.png"));
        let info: serde_json::Value = serde_json::from_slice(&std::fs::read(out.join("w.json")).unwrap()).unwrap();
        let num = |v: &serde_json::Value| v.as_f64().unwrap();
        let (scale, offset) = (num(&info["height_png"]["scale_m"]), num(&info["height_png"]["offset_m"]));

        let (_, cloud) = read_png(&out.join(info["masks"]["clouds"]["file"].as_str().unwrap()));
        let sky = clouds::clouds(&world, Weather::default(), 62);
        let sampler = crate::terrain_sampler(&world);
        for y in 0..h {
            for x in 0..w {
                // The sidecar's own formula, in degrees.
                let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / w as f64).to_radians();
                let lat = (90.0 - (y as f64 + 0.5) * 180.0 / h as f64).to_radians();
                let truth = sampler.macro_height(dir(lat, lon));
                let k = y * w + x;
                assert_eq!(cloud[k], (sky.at(dir(lat, lon)).0 * 255.0).round() as u8, "cloud at {x},{y}");
                assert!((metres[k] as f64 - truth).abs() < 0.01, "EXR at {x},{y}");
                assert!((grey[k] as f64 * scale + offset - truth).abs() <= scale + 0.01, "PNG at {x},{y}");
            }
        }
        let max = metres.iter().copied().fold(f32::MIN, f32::max);
        assert_eq!(num(&info["max_m"]) as f32, max);
        assert_eq!(num(&info["radius_m"]), world.params.tectonics.radius_m);
        std::fs::remove_dir_all(out).unwrap();
    }

    /// Colour, masks and heights agree pixel by pixel, and the colours are the app's own
    /// satellite layer.
    #[test]
    fn colour_and_masks_agree_with_the_heights() {
        let mut world = small_world();
        // This tiny world is a seed scanner without rivers or lakes: give it some.
        let mut p = world.params.clone();
        p.erosion.canonical_res = 0;
        world = generate(&WorldParams { tectonics: world.params.tectonics.clone(), ..p });
        let hy = world.hydrology.as_mut().unwrap();
        let land_dir = world.tectonics.height_m.iter_samples().find(|s| world.tectonics.height_m.data[s.0] > 1500.0).unwrap().4;
        hy.lake_depth_m = CubeField::from_fn(hy.lake_depth_m.res, |d| if d.dot(land_dir) > 0.995 { 40.0 } else { 0.0 });

        // And a fjord, 60 km wide so that it shows on a small map.
        let dry = |d: DVec3| world.tectonics.height_m.sample(d) > 50.0 && d.dot(land_dir) < 0.97;
        let r = hy.rivers.iter().find(|r| dry(r.from) && dry(r.to)).unwrap();
        hy.fjords = vec![rg_erosion::fjords::FjordReach { from: r.from, to: r.to, width_m: [6.0e4; 2], depth_m: [500.0; 2] }];

        let out = folder("colour");
        export_rasters(&world, 512, Weather::default(), &out, "w", &|_| true).unwrap();
        let grey = read_grey16(&out.join("w_height.png"));
        let mask = |kind: &str| read_png(&out.join(format!("w_{kind}.png"))).1;
        let (land, lakes, rivers) = (mask("land"), mask("lakes"), mask("rivers"));
        let fjords = mask("fjords");
        let (info, color) = read_png(&out.join("w_albedo.png"));
        assert_eq!((info.width, info.height, info.color_type), (512, 256, png::ColorType::Rgb));
        let lake_color = layers::lake_color(Layer::Satellite);
        for k in 0..grey.len() {
            assert_eq!(land[k] == 255, grey[k] > SEA_GREY);
            assert!(lakes[k] == 0 || land[k] == 255, "lakes are on land");
            assert!(rivers[k] == 0 || (land[k] == 255 && lakes[k] == 0), "rivers are on dry land");
            assert!(fjords[k] == 0 || (land[k] == 255 && lakes[k] == 0 && rivers[k] as u32 + fjords[k] as u32 <= 255), "so are fjords, and no water is counted twice");
            if lakes[k] == 255 {
                // Water, or paler where it freezes.
                assert!(color[k * 3..k * 3 + 3].iter().zip(lake_color).all(|(&c, water)| c >= water));
            }
        }
        assert!(lakes.contains(&255) && rivers.contains(&255) && fjords.iter().any(|&f| f > 60), "all kinds of water are present");

        // The app's layer has the same heights and colours, but for a few pixels on the edge of a
        // climate class, and islands that fall between its pixels.
        let app = layers::Equirect::new(&world, 512, 256);
        let baked = app.bake(&world, Layer::Satellite);
        let metres = exr::read_back(&std::fs::read(out.join("w_height.exr")).unwrap()).2;
        let higher = (0..grey.len()).filter(|&k| (app.heights[k] - metres[k]).abs() > 1.0).count();
        assert!(higher < grey.len() / 1000, "{higher} pixels have another height");
        let off = (0..grey.len()).filter(|&k| (0..3).any(|c| baked[k * 4 + c].abs_diff(color[k * 3 + c]) > 8)).count();
        assert!(off < grey.len() / 500, "{off} of {} pixels differ from the app's satellite layer", grey.len());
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
        assert!(export_rasters(&world, 256, Weather::default(), &out, "w", &|share| share < 0.4).is_err());
        assert_eq!(std::fs::read(out.join("w_height.png")).unwrap(), b"old");
        assert_eq!(std::fs::read_dir(&out).unwrap().count(), 1, "no leftovers");
        assert!(export_rasters(&world, 255, Weather::default(), &out, "w", &|_| true).is_err(), "odd width");
        std::fs::remove_dir_all(out).unwrap();
    }
}
