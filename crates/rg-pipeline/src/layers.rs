//! Display layers baked to equirectangular images.
//!
//! Climate runs at 1°, which is coarse. For display it's **downscaled per pixel**
//! (ARCHITECTURE §7): monthly temperature and precipitation are interpolated, temperature
//! is corrected by the lapse rate for the difference between the pixel's true height and
//! the height the climate model saw, and Köppen is re-classified per pixel. That's what
//! gives sharp climate edges along coasts and mountain ranges.

use rg_geo::{DetMath, Window};
use crate::alive::{Alive, Areas};
use crate::palette::{self, Rgb};
use crate::rocks::{food::Food, Rocks};
use crate::World;
use glam::DVec3;
use rg_climate::{derived, ClimateFields, Koppen};
use rg_noise::{salt, Fbm};
use rg_terrain::lake_share;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Layer {
    Satellite,
    Elevation,
    Plates,
    Margins,
    Koppen,
    /// °C.
    Temperature(When),
    /// Rain and snow, mm.
    Rain(When),
    /// Snow on the land and ice on the sea: how many months of the year, or how much in a month.
    Snow(When),
    /// How hard the wind blows; `flow_lines::winds` has its ways.
    Wind(When),
    /// How fast the sea's currents run; `flow_lines::currents` has their ways.
    Currents,
    /// Days of the year on which things grow without watering.
    GrowingSeason,
    /// What wild plants grow in a year (`rg_climate::derived::plant_growth_t_ha`).
    PlantGrowth,
    /// Rain against what could evaporate.
    Dryness,
    /// How many people a square kilometre can feed (`rocks::food`).
    Food,
    /// What the ground is made of (`rocks::Rock`).
    Rocks,
    /// Land and water without colours, for other things on top.
    Plain,
    /// False colours for finding flaws, see [`height_bands`].
    HeightBands,
    /// Who rules the land, who lives on it, and what they believe (`alive::Areas`).
    States,
    Cultures,
    Religions,
}

/// The year, or one month of it: 0 is January.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum When {
    #[default]
    Year,
    Month(u8),
}

impl When {
    /// The mean of the year, or the month's value.
    pub fn mean(self, months: &[f32; 12]) -> f32 {
        match self {
            When::Year => months.iter().sum::<f32>() / 12.0,
            When::Month(m) => months[m as usize % 12],
        }
    }

    /// The year's total, or the month's.
    pub fn sum(self, months: &[f32; 12]) -> f32 {
        match self {
            When::Year => months.iter().sum(),
            When::Month(m) => months[m as usize % 12],
        }
    }
}

pub const MONTHS: [&str; 12] = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"];

/// A name for the year and one for each month.
macro_rules! named {
    ($when:expr, $name:literal) => {
        match $when {
            When::Year => concat!($name, " · year"),
            When::Month(m) => [
                concat!($name, " · January"),
                concat!($name, " · February"),
                concat!($name, " · March"),
                concat!($name, " · April"),
                concat!($name, " · May"),
                concat!($name, " · June"),
                concat!($name, " · July"),
                concat!($name, " · August"),
                concat!($name, " · September"),
                concat!($name, " · October"),
                concat!($name, " · November"),
                concat!($name, " · December"),
            ][m as usize % 12],
        }
    };
}

impl Layer {
    /// Every layer once; those that have months as the year. [`Layer::at`] gives the months.
    pub const ALL: [Layer; 20] = [
        Layer::Satellite,
        Layer::Elevation,
        Layer::Plates,
        Layer::Margins,
        Layer::Koppen,
        Layer::Temperature(When::Year),
        Layer::Rain(When::Year),
        Layer::Snow(When::Year),
        Layer::Wind(When::Year),
        Layer::Currents,
        Layer::GrowingSeason,
        Layer::PlantGrowth,
        Layer::Dryness,
        Layer::Food,
        Layer::Rocks,
        Layer::Plain,
        Layer::HeightBands,
        Layer::States,
        Layer::Cultures,
        Layer::Religions,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Layer::Satellite => "Satellite",
            Layer::Elevation => "Elevation",
            Layer::Plates => "Tectonic plates",
            Layer::Margins => "Coast margins",
            Layer::Koppen => "Köppen climate",
            Layer::Temperature(when) => named!(when, "Temperature"),
            Layer::Rain(when) => named!(when, "Rain and snowfall"),
            Layer::Snow(when) => named!(when, "Snow and sea ice"),
            Layer::Wind(when) => named!(when, "Wind"),
            Layer::Currents => "Ocean currents",
            Layer::GrowingSeason => "Growing season",
            Layer::PlantGrowth => "Plant growth",
            Layer::Dryness => "Dryness",
            Layer::Food => "Food from the land",
            Layer::Rocks => "Rocks",
            Layer::Plain => "Plain",
            Layer::HeightBands => "Height bands · check",
            Layer::States => "States",
            Layer::Cultures => "Cultures",
            Layer::Religions => "Religions",
        }
    }

    /// The year or the month it shows. None: it has no months.
    pub fn when(self) -> Option<When> {
        match self {
            Layer::Temperature(when) | Layer::Rain(when) | Layer::Snow(when) | Layer::Wind(when) => Some(when),
            _ => None,
        }
    }

    /// The same layer at another time. Layers without months stay as they are.
    pub fn at(self, when: When) -> Layer {
        match self {
            Layer::Temperature(_) => Layer::Temperature(when),
            Layer::Rain(_) => Layer::Rain(when),
            Layer::Snow(_) => Layer::Snow(when),
            Layer::Wind(_) => Layer::Wind(when),
            other => other,
        }
    }

    /// Does it show the people, in one colour for each state, culture or religion?
    pub fn is_people(self) -> bool {
        matches!(self, Layer::States | Layer::Cultures | Layer::Religions)
    }
}

/// How much cooler it gets with height inside one climate cell, °C per metre: Earth's, from
/// WorldClim's 10' normals against their 1° means (s10). Less than the air's own 6.5 °C/km.
const LAPSE: f32 = 0.0049;
/// The same for rain: this share more per metre where it is dry, fading to none where the year
/// brings [`WET_MM`] (wet lowlands get as much as the hills above them).
const RAIN_WITH_HEIGHT: f32 = 0.00034;
const WET_MM: f32 = 1200.0;

/// An equirectangular raster of the world at display resolution, with fine heights
/// cached (they're needed by every layer).
pub struct Equirect {
    pub width: u32,
    pub height: u32,
    /// Metres above sea level, row 0 = north.
    pub heights: Vec<f32>,
    /// Unit ice-edge noise per pixel (see `ragged`). It depends only on the position, so it's
    /// computed once here instead of in every bake.
    pub ragged: Vec<f32>,
}

impl Equirect {
    pub fn new(world: &World, width: u32, height: u32) -> Self {
        let n = (width * height) as usize;
        let seed = world.params.tectonics.seed;
        let surface = crate::terrain_sampler(world);
        let mut heights = vec![0f32; n];
        par_rows(&mut heights, width as usize, |y, row| {
            let lat = lat_of_row(y as u32, height);
            for (x, v) in row.iter_mut().enumerate() {
                *v = surface.macro_height(dir(lat, lon_of_col(x as u32, width))) as f32;
            }
        });
        // An island (or strait) that falls between the pixels gets the nearest one, or it would have
        // no colour of its own.
        for (k, _, _, _, d) in world.tectonics.height_m.iter_samples() {
            let own = world.tectonics.height_m.data[k];
            let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
            let x = ((lon / std::f64::consts::TAU + 0.5) * width as f64) as i64;
            let y = ((0.5 - lat / std::f64::consts::PI) * height as f64) as i64;
            let pixel = |x: i64, y: i64| (y.clamp(0, height as i64 - 1) * width as i64 + x.rem_euclid(width as i64)) as usize;
            let alone = || (-1..=1).all(|dy| (-1..=1).all(|dx| (heights[pixel(x + dx, y + dy)] > 0.0) != (own > 0.0)));
            if (heights[pixel(x, y)] > 0.0) != (own > 0.0) && alone() {
                heights[pixel(x, y)] = if own > 0.0 { own } else { own.min(-1e-3) };
            }
        }
        let mut noise = vec![0f32; n];
        par_rows(&mut noise, width as usize, |y, row| {
            let lat = lat_of_row(y as u32, height);
            for (x, v) in row.iter_mut().enumerate() {
                *v = ragged(seed, dir(lat, lon_of_col(x as u32, width)));
            }
        });
        Self { width, height, heights, ragged: noise }
    }

    /// Bake one layer to RGBA8 sRGB bytes. Alpha is 255 on land, 128 in lakes (on layers
    /// that show them) and 0 at sea.
    pub fn bake(&self, world: &World, layer: Layer) -> Vec<u8> {
        let (w, h) = (self.width, self.height);
        let lakes = shown_lakes(world);
        let people = if layer.is_people() { crate::alive::as_drawn(world) } else { None };
        let areas = people.and_then(|a| Areas::new(&a, layer, w, h));
        let ready = Ready::for_layer(world, layer);
        let mut out = vec![0u8; (w * h * 4) as usize];
        par_rows(&mut out, w as usize * 4, |y, row| {
            let lat = lat_of_row(y as u32, h);
            for (x, px) in row.chunks_exact_mut(4).enumerate() {
                let lon = lon_of_col(x as u32, w);
                let i = y * w as usize + x;
                let hf = self.heights[i];
                let lake = || lakes.as_ref().is_some_and(|l| lake_share(l, dir(lat, lon)) > 0.0);
                let shown = shows_lakes(layer) && hf > 0.0 && lake();
                let rgb = if layer == Layer::HeightBands {
                    height_bands(&self.heights, w as usize, x, y)
                } else {
                    let owner = || areas.as_ref().and_then(|a| a.colour(x, y));
                    ground_colour(world, layer, &ready, (lat, lon), hf, || self.ragged[i], owner, || shown)
                };
                px.copy_from_slice(&[rgb[0], rgb[1], rgb[2], if shown { 128 } else if hf > 0.0 { 255 } else { 0 }]);
            }
        });
        out
    }
}

/// The climate for a renderer that works out Köppen's zones for every pixel: seven images as in
/// `rg_render::ClimateImage`.
pub fn climate_images(world: &World) -> Vec<[f32; 4]> {
    climate_images_of(world, &world.climate)
}

/// The same for another climate of this world, such as `climate_by_hand::preview`'s.
pub fn climate_images_of(world: &World, c: &ClimateFields) -> Vec<[f32; 4]> {
    let months = |of: &[[f32; 12]], m: usize| of.iter().map(|v| [v[m], v[m + 1], v[m + 2], v[m + 3]]).collect::<Vec<_>>();
    let mut out: Vec<[f32; 4]> = [&c.temp_c, &c.precip_mm].iter().flat_map(|of| [0, 4, 8].map(|m| months(of, m))).flatten().collect();
    out.extend(world.climate_heights.data.iter().map(|h| [h.max(0.0), 0.0, 0.0, 0.0]));
    out
}

/// How warmth and rain change with height inside a climate cell, for the same renderer.
pub const CLIMATE_RULE: [f32; 3] = [LAPSE, RAIN_WITH_HEIGHT, WET_MM];

/// Köppen's colours by the class's number; 0 is no class.
pub fn koppen_colours() -> [Rgb; 31] {
    std::array::from_fn(|k| Koppen::from_u8(k as u8).map_or(KOPPEN_OCEAN, |c| c.color()))
}

/// The ground of each class on the satellite layer, the same way.
pub fn ground_colours() -> [Rgb; 31] {
    std::array::from_fn(|k| Koppen::from_u8(k as u8).map_or([0; 3], satellite_base))
}

/// Who holds each place, for layers that show people: one colour per state, culture or religion,
/// RGBA8 sRGB. It goes on under the sea and lakes. Alpha is 0 where nobody lives, so that the layer
/// can lie over another. `None` for other layers. `people`: from [`crate::alive::as_drawn`].
pub fn bake_areas(people: Option<&Alive>, layer: Layer, width: u32, height: u32) -> Option<Vec<u8>> {
    if !layer.is_people() {
        return None;
    }
    let areas = people.and_then(|a| Areas::new(a, layer, width, height));
    let mut out = vec![0u8; (width * height * 4) as usize];
    par_rows(&mut out, width as usize * 4, |y, row| {
        for (x, px) in row.chunks_exact_mut(4).enumerate() {
            let owner = areas.as_ref().and_then(|a| a.colour(x, y));
            let [r, g, b] = owner.unwrap_or(NOBODYS_LAND);
            px.copy_from_slice(&[r, g, b, if owner.is_some() { 255 } else { 0 }]);
        }
    });
    Some(out)
}

/// The coast and the shores of lakes for the renderer, on the cube's faces: samples along a cell's
/// side times the planet's cells, and per face that many plus one squared. The cells' centres are
/// samples, so no small island is lost. Two bytes each: land against sea, lake against land. 128 on the line, more on land or in a lake, full range at `COAST_SPAN` of
/// [`rg_terrain::TerrainSampler::land_share`]. Read smoothly between the samples, they give sharp
/// lines at any zoom.
pub fn bake_coast(world: &World) -> (u32, Vec<u8>) {
    let surface = crate::terrain_sampler(world);
    let lakes = shown_lakes(world);
    let byte = |share: f64| (128.0 + 127.0 * share / COAST_SPAN).round().clamp(0.0, 255.0) as u8;
    let res = world.tectonics.height_m.res;
    let res = res * (COAST_RES / res).max(1);
    let n = res as usize + 1;
    let mut out = vec![0u8; 6 * n * n * 2];
    par_rows(&mut out, 2 * n, |row_of, row| {
        let (face, j) = (rg_geo::CubeFace::ALL[row_of / n], row_of % n);
        let place = |k: usize| 2.0 * k as f64 / res as f64 - 1.0;
        for (i, v) in row.chunks_exact_mut(2).enumerate() {
            let d = face.uv_to_dir(place(i), place(j));
            v[0] = byte(surface.land_share(d));
            v[1] = lakes.as_ref().map_or(0, |l| byte(lake_share(l, d)));
        }
    });
    (res, out)
}

/// About as fine as this along a face: 5 km on an Earth, 50 MB on the GPU.
const COAST_RES: u32 = 2048;
const COAST_SPAN: f64 = 0.25;

fn shows_lakes(layer: Layer) -> bool {
    layer.is_people() || matches!(layer, Layer::Satellite | Layer::Elevation | Layer::Rain(_) | Layer::Snow(_) | Layer::GrowingSeason | Layer::PlantGrowth | Layer::Dryness | Layer::Food | Layer::Rocks | Layer::Plain)
}

/// The colour of one place on a layer: the globe's picture and the close-ups share it. The rest is
/// only asked for where it matters: the unit ice-edge noise, the owner's colour, whether it lies
/// in a lake (standing water in a closed basin). `ready`: made for the same layer. Not for `Layer::HeightBands`.
#[allow(clippy::too_many_arguments)] // each caller has other ways to answer the last three
fn ground_colour(world: &World, layer: Layer, ready: &Ready, (lat, lon): (f64, f64), h: f32, noise: impl Fn() -> f32, owner: impl Fn() -> Option<Rgb>, lake: impl Fn() -> bool) -> Rgb {
    let climate = || ClimateSample::at_with_noise(world, lat, lon, h, noise());
    if shows_lakes(layer) && h > 0.0 && lake() {
        return if layer == Layer::Satellite { satellite_lake(&climate()) } else { lake_color(layer) };
    }
    match layer {
        Layer::Elevation => palette::elevation(h),
        Layer::Plates => plates_color(world, lat, lon, h),
        Layer::Margins => margins_color(world, lat, lon, h),
        Layer::States | Layer::Cultures | Layer::Religions if h <= 0.0 => PEOPLE_SEA,
        Layer::States | Layer::Cultures | Layer::Religions => owner().unwrap_or(NOBODYS_LAND),
        Layer::Satellite => satellite(&climate(), h, lat),
        Layer::Koppen if h < 0.0 => if climate().sea_ice() { KOPPEN_SEA_ICE } else { KOPPEN_OCEAN },
        Layer::Koppen => climate().koppen(lat).color(),
        Layer::Temperature(_) | Layer::Rain(_) | Layer::Wind(_) if h <= 0.0 => palette::at_sea(over_land_and_sea(world, layer, &climate(), (lat, lon))),
        Layer::Temperature(_) | Layer::Rain(_) | Layer::Wind(_) => over_land_and_sea(world, layer, &climate(), (lat, lon)),
        Layer::Snow(when) if h <= 0.0 => {
            let t = climate().t;
            palette::ramp(&palette::SEA_ICE, match when {
                When::Year => derived::ice_months(&t) / 12.0,
                When::Month(_) => derived::sea_ice(when.mean(&t)),
            })
        }
        Layer::Snow(when) => {
            let c = climate();
            let snow = derived::snow_on_ground_mm(&c.t, &c.p, h);
            match when {
                When::Year => palette::ramp(&palette::SNOW_MONTHS, derived::snow_months(&snow)),
                When::Month(_) => palette::ramp(&palette::SNOW, when.mean(&snow)),
            }
        }
        Layer::Currents if h > 0.0 => PLAIN_LAND,
        Layer::Currents => {
            let c = &world.climate;
            // Not in worlds from older files.
            let runs = |of: &[f32]| if of.is_empty() { 0.0 } else { between(c, lat, lon, |k| of[k]) };
            palette::ramp(&palette::CURRENT, length(runs(&c.current_u), runs(&c.current_v)))
        }
        Layer::GrowingSeason | Layer::PlantGrowth | Layer::Dryness | Layer::Food | Layer::Rocks | Layer::Plain if h <= 0.0 => PLAIN_SEA,
        Layer::Rocks => if let Ready::Rocks(r) = ready { r.at(dir(lat, lon)).colour() } else { PLAIN_LAND },
        Layer::Food => {
            let Ready::Food(f) = ready else { return PLAIN_LAND };
            let c = climate();
            palette::ramp(&palette::FOOD, f.people_per_km2(dir(lat, lon), &c.t, &c.p) as f32)
        }
        Layer::PlantGrowth => {
            let c = climate();
            palette::ramp(&palette::PLANTS, derived::plant_growth_t_ha(&c.t, &c.p))
        }
        Layer::GrowingSeason => {
            let c = climate();
            palette::ramp(&palette::GROWING, derived::growing_days(&c.t, &c.p, lat, world.params.planet.axial_tilt_deg))
        }
        Layer::Dryness => {
            let c = climate();
            palette::ramp(&palette::DRYNESS, derived::aridity(&c.t, &c.p, lat, world.params.planet.axial_tilt_deg))
        }
        Layer::Plain => PLAIN_LAND,
        Layer::HeightBands => BANDS_FLAT,
    }
}

/// What a layer needs worked out once for a whole picture.
enum Ready<'a> {
    Nothing,
    Rocks(Rocks<'a>),
    Food(Food<'a>),
}

impl<'a> Ready<'a> {
    fn for_layer(world: &'a World, layer: Layer) -> Self {
        match layer {
            Layer::Rocks => Ready::Rocks(Rocks::of(world)),
            Layer::Food => Ready::Food(Food::of(world)),
            _ => Ready::Nothing,
        }
    }
}

/// The layers whose colours go on over the sea.
fn over_land_and_sea(world: &World, layer: Layer, sample: &ClimateSample, (lat, lon): (f64, f64)) -> Rgb {
    match layer {
        Layer::Temperature(when) => palette::temperature(when.mean(&sample.t)),
        Layer::Rain(when) => palette::ramp(if when == When::Year { &palette::RAIN_YEAR } else { &palette::RAIN_MONTH }, when.sum(&sample.p)),
        Layer::Wind(when) => {
            let c = &world.climate;
            let blows = |of: &[[f32; 12]]| between(c, lat, lon, |k| when.mean(&of[k]));
            palette::ramp(&palette::WIND, length(blows(&c.wind_u), blows(&c.wind_v)))
        }
        _ => PLAIN_SEA,
    }
}

/// One layer over a window's samples, RGBA8 sRGB, with the window's own heights and lakes.
pub(crate) fn paint_window(world: &World, layer: Layer, people: Option<&Alive>, w: &Window, heights: &[f32], lakes: &[bool]) -> Vec<u8> {
    let seed = world.params.tectonics.seed;
    let areas = people.filter(|_| layer.is_people()).and_then(|a| Areas::in_window(a, layer, w));
    let ready = Ready::for_layer(world, layer);
    let mut out = vec![0u8; 4 * w.n * w.n];
    par_rows(&mut out, w.n * 4, |y, row| {
        for (x, px) in row.chunks_exact_mut(4).enumerate() {
            let i = y * w.n + x;
            let rgb = if layer == Layer::HeightBands {
                height_bands(heights, w.n, x, y)
            } else {
                let d = w.dir(x as f64, y as f64);
                let place = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
                let owner = || areas.as_ref().and_then(|a| a.colour(x, y));
                ground_colour(world, layer, &ready, place, heights[i], || ragged(seed, d), owner, || lakes[i])
            };
            px.copy_from_slice(&[rgb[0], rgb[1], rgb[2], 255]);
        }
    });
    out
}

/// Another layer over the first one, as `rg_render::Overlay` on the globe.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Over {
    pub layer: Layer,
    /// 0 to 1.
    pub strength: f32,
    /// Over seas and lakes too. Layers of areas never are.
    pub water: bool,
}

impl Layer {
    /// Whether it is areas of one colour each when it lies over another layer, with sharp borders
    /// and nothing over water (`rg_render::OverlayKind::Areas`).
    pub fn lies_as_areas(self) -> bool {
        self.is_people() || self == Layer::Koppen
    }
}

/// `under` with `top` over it. As light, not as sRGB numbers: that is how the renderer mixes them.
pub fn mix_over(under: Rgb, top: Rgb, strength: f32) -> Rgb {
    let light = |c: u8| {
        let c = c as f32 / 255.0;
        if c <= 0.04045 { c / 12.92 } else { ((c + 0.055) / 1.055).powf_det(2.4) }
    };
    let byte = |l: f32| {
        let c = if l <= 0.003_130_8 { 12.92 * l } else { 1.055 * l.powf_det(1.0 / 2.4) - 0.055 };
        (255.0 * c).round().clamp(0.0, 255.0) as u8
    };
    let s = strength.clamp(0.0, 1.0);
    std::array::from_fn(|k| byte(light(under[k]) * (1.0 - s) + light(top[k]) * s))
}

/// One layer at any places, RGB8. `seen`: the height of each and whether a lake is there. For
/// layers of the ground.
pub(crate) fn paint_places(world: &World, layer: Layer, places: &[DVec3], seen: &[(f32, bool)]) -> Vec<u8> {
    let seed = world.params.tectonics.seed;
    let ready = Ready::for_layer(world, layer);
    let mut out = vec![0u8; 3 * places.len()];
    const RUN: usize = 256;
    par_rows(&mut out, 3 * RUN, |run, row| {
        for (k, px) in row.chunks_exact_mut(3).enumerate() {
            let i = run * RUN + k;
            let d = places[i];
            let place = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
            px.copy_from_slice(&ground_colour(world, layer, &ready, place, seen[i].0, || ragged(seed, d), || None, || seen[i].1));
        }
    });
    out
}

/// Lakes smaller than this many macro nodes aren't drawn: single- and few-node pits left by
/// the erosion solve read as speckle ("dotted lakes", Matt, s02). Display only: the
/// committed `lake_depth_m` is unchanged.
/// The floor is an **area** (s04): as a node count (4 before s04) the same lake was hidden
/// at Normal and shown at Ultra, where it covers ~10× the nodes. 4 Normal cells ≈ 3,900 km².
/// Shared with refinement, which turns lakes below it into playas.
const MIN_LAKE_KM2: f64 = rg_erosion::refine::MIN_VISIBLE_LAKE_KM2;

/// `MIN_LAKE_KM2` in nodes of a cube grid with `res` cells per face edge (mean cell size).
fn min_lake_nodes(res: u32, radius_m: f64) -> usize {
    let cell_km = std::f64::consts::FRAC_PI_2 * radius_m * 1e-3 / res.max(1) as f64;
    (MIN_LAKE_KM2 / (cell_km * cell_km)).ceil().max(1.0) as usize
}

/// The lakes to draw, above 0 in the cells that count as lake; [`lake_share`] has their shores.
/// Lakes of more than 2 m of standing water, without speckle. Of any size and depth: the lakes an
/// imported map has itself (Laguna de Bay has 900 km²), and those where a river ends. In dry
/// country big rivers can end in very shallow ones, like Lake Eyre's, and would stop in a field.
pub(crate) fn shown_lakes(world: &World) -> Option<rg_geo::CubeField<f32>> {
    let hy = world.hydrology.as_ref()?;
    let depth = &hy.lake_depth_m;
    let t = &world.params.tectonics;
    let mut out = visible_lakes(depth, min_lake_nodes(depth.res, t.radius_m), &river_ends(&hy.rivers));
    let maps: Vec<_> = t.conditioning.masks.iter().filter(|m| m.enabled && m.lakes.is_some()).collect();
    if !maps.is_empty() {
        let cell_m = std::f64::consts::FRAC_PI_2 * t.radius_m / depth.res as f64;
        for (k, _, _, _, d) in depth.iter_samples() {
            if depth.data[k] > 0.0 && out.data[k] <= 0.0 && maps.iter().any(|m| m.is_lake(d, t.radius_m, cell_m)) {
                out.data[k] = depth.data[k] - 2.0;
            }
        }
    }
    Some(out)
}

/// Where rivers end: in the sea or in a lake without an outflow.
fn river_ends(rivers: &[rg_erosion::RiverSegment]) -> Vec<DVec3> {
    let from: std::collections::BTreeSet<_> = rivers.iter().map(|r| place_key(r.from)).collect();
    rivers.iter().map(|r| r.to).filter(|&d| !from.contains(&place_key(d))).collect()
}

/// A direction rounded to about 6 m on the ground, so equal places compare equal.
fn place_key(d: DVec3) -> [i64; 3] {
    (d * 1e6).to_array().map(|v| v.round() as i64)
}

/// Water above 2 m in every lake of at least `min_nodes` samples, all its water in every lake with
/// one of `ends`, and nothing in the others. Lakes are flooded across the cube's edges too, where
/// two or three samples are the same place.
fn visible_lakes(depth: &rg_geo::CubeField<f32>, min_nodes: usize, ends: &[DVec3]) -> rg_geo::CubeField<f32> {
    let mut out = rg_geo::CubeField { res: depth.res, data: depth.data.iter().map(|d| d.min(0.0) - 2.0).collect::<Vec<f32>>() };
    let n = depth.samples_per_edge();
    let per_face = (n * n) as usize;
    let on_edge = |i: u32, j: u32| i == 0 || j == 0 || i + 1 == n || j + 1 == n;
    let mut same: std::collections::BTreeMap<[i64; 3], Vec<usize>> = Default::default();
    for face in rg_geo::CubeFace::ALL {
        for (i, j) in (0..n).flat_map(|a| [(a, 0), (a, n - 1), (0, a), (n - 1, a)]) {
            let k = depth.index(face, i, j);
            if depth.data[k] > 0.0 {
                same.entry(place_key(depth.sample_dir(face, i, j))).or_default().push(k);
            }
        }
    }
    let place = |k: usize| (rg_geo::CubeFace::ALL[k / per_face], (k % per_face) as u32 % n, (k % per_face) as u32 / n);
    let copies = |k: usize| -> &[usize] {
        let (face, i, j) = place(k);
        if on_edge(i, j) { same.get(&place_key(depth.sample_dir(face, i, j))).map_or(&[], |v| v) } else { &[] }
    };
    let is_end: std::collections::BTreeSet<usize> = ends.iter().map(|&d| depth.nearest_index(d)).collect();
    let mut seen = vec![false; depth.data.len()];
    for start in 0..depth.data.len() {
        if seen[start] || depth.data[start] <= 0.0 {
            continue;
        }
        seen[start] = true;
        let (mut lake, mut next, mut ends_here) = (vec![start], 0, false);
        while next < lake.len() {
            let k = lake[next];
            next += 1;
            ends_here |= is_end.contains(&k);
            let (face, i, j) = place(k);
            let beside = [(1, 0), (-1, 0), (0, 1), (0, -1)].map(|(a, b)| (i.checked_add_signed(a), j.checked_add_signed(b)));
            let beside = beside.into_iter().filter_map(|(a, b)| Some((a.filter(|&a| a < n)?, b.filter(|&b| b < n)?)));
            for kk in beside.map(|(a, b)| depth.index(face, a, b)).chain(copies(k).iter().copied()) {
                if !seen[kk] && depth.data[kk] > 0.0 {
                    seen[kk] = true;
                    lake.push(kk);
                }
            }
        }
        if ends_here {
            lake.iter().for_each(|&k| out.data[k] = depth.data[k]);
        } else if lake.len() >= min_nodes {
            lake.iter().for_each(|&k| out.data[k] = depth.data[k] - 2.0);
        }
    }
    out
}

/// Run `f(row_index, row)` over the rows of a row-major image (`row_len` items per row).
/// On native targets the rows are shared out to threads in small blocks; every row is
/// computed independently, so the result is the same either way. wasm32 has no threads and
/// runs the rows in order.
pub(crate) fn par_rows<T: Send>(data: &mut [T], row_len: usize, f: impl Fn(usize, &mut [T]) + Sync) {
    #[cfg(target_arch = "wasm32")]
    {
        for (y, row) in data.chunks_mut(row_len).enumerate() {
            f(y, row);
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        const ROWS_PER_BLOCK: usize = 4;
        let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(16);
        let blocks = std::sync::Mutex::new(data.chunks_mut(row_len * ROWS_PER_BLOCK).enumerate());
        let work = || {
            loop {
                let next = blocks.lock().unwrap().next();
                let Some((b, block)) = next else { break };
                for (k, row) in block.chunks_mut(row_len).enumerate() {
                    f(b * ROWS_PER_BLOCK + k, row);
                }
            }
        };
        let priority = rg_geo::Priority::here();
        std::thread::scope(|s| {
            for _ in 1..threads {
                s.spawn(move || {
                    priority.take_on();
                    work()
                });
            }
            work();
        });
    }
}

/// Monthly climate at one pixel after downscaling.
pub struct ClimateSample {
    pub t: [f32; 12],
    pub p: [f32; 12],
    /// Extra °C of fine, ragged noise that only the ice and snow thresholds use (floe edges
    /// and snow patches). It is not added to `t`, so temperature readouts stay smooth.
    pub ice_fine: f32,
}

/// Noise stream for ice and snow edges (see `ragged`).
const STREAM_ICE: u32 = 0x1CE;

/// Fine noise for ragged ice and snow edges, °C, before fading by temperature: wavelengths
/// ~400 km down to ~100 km. The climate's own currents bend the edges at larger scales.
fn ragged(seed: u64, d: DVec3) -> f32 {
    const FINE: Fbm = Fbm { octaves: 3, frequency: 100.0, lacunarity: 2.0, gain: 0.6 };
    3.5 * FINE.sample(d, salt(seed, STREAM_ICE).wrapping_add(0x100)) as f32
}

fn length(u: f32, v: f32) -> f32 {
    (u * u + v * v).sqrt()
}

/// The four climate cells around a place, and the share of each.
fn cells_around(c: &ClimateFields, lat: f64, lon: f64) -> ([usize; 4], [f32; 4]) {
    let (w, h) = (c.width as i64, c.height as i64);
    // Cell-centred grid: row 0 centre at lat 90 - Δ/2, col 0 centre at lon -180 + Δ/2.
    let fx = (lon + PI) / (2.0 * PI) * w as f64 - 0.5;
    let fy = (PI / 2.0 - lat) / PI * h as f64 - 0.5;
    let (x0, y0) = (fx.floor() as i64, fy.floor() as i64);
    let (tx, ty) = ((fx - x0 as f64) as f32, (fy - y0 as f64) as f32);
    let idx = |x: i64, y: i64| (y.clamp(0, h - 1) * w + x.rem_euclid(w)) as usize;
    ([idx(x0, y0), idx(x0 + 1, y0), idx(x0, y0 + 1), idx(x0 + 1, y0 + 1)], [(1.0 - tx) * (1.0 - ty), tx * (1.0 - ty), (1.0 - tx) * ty, tx * ty])
}

fn between(c: &ClimateFields, lat: f64, lon: f64, of: impl Fn(usize) -> f32) -> f32 {
    let (cells, shares) = cells_around(c, lat, lon);
    cells.iter().zip(shares).map(|(&k, share)| of(k) * share).sum()
}

/// How much of the ice-edge noise applies at a place with this annual mean temperature:
/// 1 below -5 °C, 0 above +10 °C. Warm places are never affected.
fn cold_weight(mean_t: f32) -> f32 {
    let x = ((10.0 - mean_t) / 15.0).clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

impl ClimateSample {
    pub fn at(world: &World, lat: f64, lon: f64, fine_h: f32) -> Self {
        // The same noise a baked pixel uses (hover readouts must agree with the map).
        let unit = ragged(world.params.tectonics.seed, dir(lat, lon));
        Self::at_with_noise(world, lat, lon, fine_h, unit)
    }

    /// Like [`ClimateSample::at`], with the unit ice-edge noise already computed.
    fn at_with_noise(world: &World, lat: f64, lon: f64, fine_h: f32, unit_noise: f32) -> Self {
        let c = &world.climate;
        let (ids, ws) = cells_around(c, lat, lon);
        let mut t = [0f32; 12];
        let mut p = [0f32; 12];
        let mut coarse_h = 0f32;
        for (&k, &wt) in ids.iter().zip(&ws) {
            for m in 0..12 {
                t[m] += c.temp_c[k][m] * wt;
                p[m] += c.precip_mm[k][m] * wt;
            }
            coarse_h += world.climate_heights.data[k].max(0.0) * wt;
        }
        // At sea too: next to a high coast the climate cells hold the mountains' cold, which froze
        // the water there (s10 review: 17 degrees too cold off a 4 km plateau).
        let up = fine_h.max(0.0) - coarse_h;
        for v in &mut t {
            *v -= LAPSE * up;
        }
        let dry = (1.0 - p.iter().sum::<f32>() / WET_MM).max(0.0);
        let more = (RAIN_WITH_HEIGHT * dry * up.clamp(-2000.0, 2000.0)).exp_det();
        for v in &mut p {
            *v *= more;
        }
        let mean_t = t.iter().sum::<f32>() / 12.0;
        Self { t, p, ice_fine: cold_weight(mean_t) * unit_noise }
    }

    pub fn koppen(&self, lat: f64) -> Koppen {
        Koppen::classify(&self.t, &self.p, lat >= 0.0)
    }

    pub fn sea_ice(&self) -> bool {
        self.t.iter().copied().fold(f32::MAX, f32::min) + self.ice_fine < -6.0
    }
}

/// Köppen map colours for open water (sea ice and ice-free).
pub const KOPPEN_SEA_ICE: Rgb = [214, 222, 230];
pub const KOPPEN_OCEAN: Rgb = [196, 210, 222];

/// Base land colour of the satellite layer for a Köppen class, before the rainfall tint,
/// rock and snow are applied. The legend reads this too.
pub fn satellite_base(k: Koppen) -> Rgb {
    use Koppen::*;
    match k {
        Af | Am => [34, 74, 32],
        Aw => [104, 112, 58],
        BWh => [206, 174, 124],
        BWk => [170, 150, 116],
        BSh => [158, 140, 88],
        BSk => [140, 132, 92],
        Csa | Csb | Csc => [112, 116, 70],
        Cfa | Cwa => [62, 96, 44],
        Cfb | Cfc | Cwb | Cwc => [58, 94, 48],
        Dfa | Dfb | Dsa | Dsb | Dwa | Dwb => [54, 84, 44],
        Dfc | Dfd | Dsc | Dsd | Dwc | Dwd => [40, 62, 40],
        ET => [124, 120, 100],
        EF => [236, 240, 246],
    }
}

/// Colour of the ground and what grows on it. Vegetation changes gradually, so this blends
/// between the [`satellite_base`] tones by warmth and moisture: the Köppen classes themselves
/// have sharp limits, and drawing one tone per class put a hard line at every one.
fn ground_tone(s: &ClimateSample, lat: f64, coldest: f32, warmest: f32, mean_t: f32) -> Rgb {
    use Koppen::*;
    let step = |a: f32, b: f32, x: f32| {
        let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
        t * t * (3.0 - 2.0 * t)
    };
    let tone = |k: Koppen| satellite_base(k).map(|c| c as f32);
    let blend = |a: [f32; 3], b: [f32; 3], t: f32| -> [f32; 3] { std::array::from_fn(|c| a[c] + (b[c] - a[c]) * t) };

    // Rain against what plants need: Köppen's limit for dry climates, but without its jumps.
    // Below 0.5 is desert, below 1 steppe.
    let annual: f32 = s.p.iter().sum();
    let summer: f32 = (0..12).filter(|m| (3..=8).contains(m) == (lat >= 0.0)).map(|m| s.p[m]).sum();
    let need = (10.0 * (2.0 * mean_t + 28.0 * summer / annual.max(1.0))).max(80.0);
    let moist = annual / need;
    // Share of the year with less rain than plants use (Gaussen: under 2 mm per °C).
    let drought = (0..12).map(|m| ((2.0 * s.t[m] - s.p[m]) / (s.t[m].max(5.0) + 10.0)).clamp(0.0, 1.0)).sum::<f32>() / 12.0;

    let hot = step(13.0, 22.0, mean_t);
    let desert = blend(tone(BWk), tone(BWh), hot);
    let steppe = blend(tone(BSk), tone(BSh), hot);
    let tropical = blend(tone(Af), tone(Aw), step(0.05, 0.45, drought));
    let mild = blend(blend(tone(Cfb), tone(Cfa), hot), tone(Csa), step(0.12, 0.42, drought));
    let cool = blend(tone(Dfc), tone(Dfb), step(13.0, 19.0, warmest));
    let green = blend(blend(cool, mild, step(-8.0, 4.0, coldest)), tropical, step(10.0, 19.0, coldest));
    let mut c = blend(desert, steppe, step(0.25, 0.8, moist));
    c = blend(c, green, step(0.7, 1.7, moist));
    // Meadows between the last trees and the bare ground, not much brighter than the forest: else every
    // ridge near the tree line shines, and mountains look like the veins of a leaf.
    c = blend(MEADOW.map(|c| c as f32), c, step(9.5, 13.5, warmest));
    c = blend(tone(ET), c, step(3.0, 9.0, warmest));
    c = blend(tone(EF), c, step(-1.0, 1.5, warmest));
    c.map(|v| v.round() as u8)
}

const MEADOW: Rgb = [76, 88, 54];
const SEA_ICE: Rgb = [222, 230, 238];

/// Share of the water's surface under ice, as drawn.
fn ice_cover(s: &ClimateSample) -> f32 {
    // The fine noise shifts the thresholds, which makes ragged floe edges.
    let coldest = s.t.iter().copied().fold(f32::MAX, f32::min) + s.ice_fine;
    let warmest = s.t.iter().copied().fold(f32::MIN, f32::max) + s.ice_fine;
    // Seasonal ice fades in below about -2 °C in the coldest month; pack ice stays where even
    // the warmest month is freezing. Over 1.5 °C, so its edge isn't cut out.
    let seasonal = ((-coldest - 2.0) / 14.0).clamp(0.0, 0.55);
    seasonal + (0.92 - seasonal) * ((-warmest - 0.25) / 1.5).clamp(0.0, 1.0)
}

/// A lake in the satellite layer: water, or the ice on it.
pub(crate) fn satellite_lake(s: &ClimateSample) -> Rgb {
    palette::mix(lake_color(Layer::Satellite), SEA_ICE, ice_cover(s))
}

/// Satellite-like albedo: ground and vegetation from the downscaled climate, nudged by
/// rainfall, with snow, ice and bare rock.
pub(crate) fn satellite(s: &ClimateSample, h: f32, lat: f64) -> Rgb {
    if h < 0.0 {
        return palette::mix(palette::sat_ocean(h), SEA_ICE, ice_cover(s));
    }
    let annual_p: f32 = s.p.iter().sum();
    let warmest = s.t.iter().copied().fold(f32::MIN, f32::max);
    let mean_t = s.t.iter().sum::<f32>() / 12.0;
    let coldest = s.t.iter().copied().fold(f32::MAX, f32::min);
    let base = ground_tone(s, lat, coldest, warmest, mean_t);
    // Wetter = greener within a class; dry edges fade towards the steppe tone.
    let wet = ((annual_p - 400.0) / 1600.0).clamp(-1.0, 1.0);
    let mut c = if wet < 0.0 { palette::mix(base, [150, 136, 96], -wet * 0.35) } else { palette::mix(base, [36, 72, 34], wet * 0.25) };
    // Bare rock above the tree line on cold, high ground. It takes over within 1 km or so of climbing:
    // switched on at once, high ground in the tropics looked like grey paper cut-outs.
    let bare = ((12.0 - warmest) / 8.0).clamp(0.0, 1.0);
    c = palette::mix(c, [120, 112, 106], ((h - 2200.0) / 1200.0).clamp(0.0, 0.8) * bare * bare * (3.0 - 2.0 * bare));
    palette::mix(c, rg_scenery::SNOW, snow_share(s))
}

/// How much snow covers the ground on the satellite layer, where the year is cold enough: 0 to 1.
pub(crate) fn snow_share(s: &ClimateSample) -> f32 {
    let warmest = s.t.iter().copied().fold(f32::MIN, f32::max);
    let mean_t = s.t.iter().sum::<f32>() / 12.0;
    // Snow patches get half the fine noise the sea ice gets.
    let fine = 0.5 * s.ice_fine;
    ((-(mean_t + fine) - 7.0) / 9.0).clamp(0.0, 0.85).max(((-(warmest + fine) + 1.5) / 4.0).clamp(0.0, 1.0))
}

fn plates_color(world: &World, lat: f64, lon: f64, h: f32) -> Rgb {
    let d = dir(lat, lon);
    let t = &world.tectonics;
    let id = t.plate_id.nearest(d);
    let mut c = palette::plate(id);
    if t.crust.nearest(d) == 0 {
        c = palette::mix(c, [20, 30, 50], 0.35);
    }
    if h >= 0.0 {
        c = palette::mix(c, [255, 255, 255], 0.18);
    }
    match t.boundary.nearest(d) {
        1 => [214, 52, 52],  // convergent
        2 => [56, 120, 230], // divergent
        3 => [60, 190, 90],  // transform
        _ => c,
    }
}

/// Margin colours (R3): active coasts (trench + cordillera or arc) and passive ones (wide
/// shelf, sediment wedge).
/// Land and sea of layers that have nothing to say there.
pub const PLAIN_LAND: Rgb = [232, 229, 221];
pub const PLAIN_SEA: Rgb = [196, 210, 222];

/// Sea, and land nobody holds, in [`Layer::States`] and [`Layer::Cultures`].
pub const PEOPLE_SEA: Rgb = [38, 52, 68];
pub const NOBODYS_LAND: Rgb = [136, 132, 124];

/// Perfectly flat ground, and sea less than 2 m deep, in [`Layer::HeightBands`].
pub const BANDS_FLAT: Rgb = [255, 0, 255];
pub const BANDS_SHALLOW: Rgb = [255, 255, 0];

/// Land in colours that repeat every 200 m, so gentle slopes, steps, square patches and pits show
/// that natural colours hide. Normal scores missed what this view found: shelves 1 m deep all
/// over, and high ground that was rough everywhere.
fn height_bands(heights: &[f32], width: usize, x: usize, y: usize) -> Rgb {
    let h = heights[y * width + x];
    if h <= 0.0 {
        let grey = (120.0 + h / 50.0).clamp(10.0, 120.0) as u8;
        return if h > -2.0 { BANDS_SHALLOW } else { [grey; 3] };
    }
    let last = heights.len() / width - 1;
    let near = [(x + 2, y), (x + width - 2, y), (x, (y + 2).min(last)), (x, y.saturating_sub(2))];
    if near.iter().all(|&(x, y)| (heights[y * width + x % width] - h).abs() < 0.1) {
        return BANDS_FLAT;
    }
    // Low land darker, so the same colour on a plain and on a plateau can be told apart.
    palette::mix([0, 0, 0], palette::height_band(h), (0.7 + h / 5000.0).min(1.0))
}

pub const MARGIN_ACTIVE: Rgb = [222, 84, 52];
pub const MARGIN_PASSIVE: Rgb = [70, 170, 190];

/// Coast margins over a grey relief; plate boundaries drawn as in the plates layer. Worlds
/// saved before schema 5 have no margin field and show only the relief and boundaries.
fn margins_color(world: &World, lat: f64, lon: f64, h: f32) -> Rgb {
    let d = dir(lat, lon);
    let t = &world.tectonics;
    let g = if h >= 0.0 { 150.0 + 70.0 * (h / 4000.0).clamp(0.0, 1.0) } else { 40.0 + 50.0 * (1.0 + h / 6000.0).clamp(0.0, 1.0) };
    let base: Rgb = [g as u8, g as u8, g as u8];
    let c = match t.margin.as_ref().map(|m| m.nearest(d)) {
        Some(2) => palette::mix(base, MARGIN_ACTIVE, 0.6),
        Some(1) => palette::mix(base, MARGIN_PASSIVE, 0.6),
        _ => base,
    };
    match t.boundary.nearest(d) {
        1 => [150, 20, 20],
        2 => [30, 70, 170],
        _ => c,
    }
}

pub fn lat_of_row(y: u32, h: u32) -> f64 {
    PI / 2.0 - (y as f64 + 0.5) / h as f64 * PI
}

pub fn lon_of_col(x: u32, w: u32) -> f64 {
    -PI + (x as f64 + 0.5) / w as f64 * 2.0 * PI
}

pub fn dir(lat: f64, lon: f64) -> DVec3 {
    let (sl, cl) = lat.sin_cos_det();
    let (so, co) = lon.sin_cos_det();
    DVec3::new(cl * co, cl * so, sl)
}

/// Colour of the sea at `d`, for fjords, which are finer than the baked layer. None on layers that
/// don't show water.
pub fn sea_color(world: &World, layer: Layer, d: glam::DVec3) -> Option<Rgb> {
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    // Never the pale colour of a beach.
    let depth = (world.tectonics.height_m.sample_drained(d) as f32).min(-60.0);
    let sample = || ClimateSample::at_with_noise(world, lat, lon, depth, ragged(world.params.tectonics.seed, d));
    match layer {
        Layer::Satellite => Some(satellite(&sample(), depth, lat)),
        Layer::Elevation => Some(palette::elevation(depth)),
        Layer::Koppen => Some(if sample().sea_ice() { KOPPEN_SEA_ICE } else { KOPPEN_OCEAN }),
        Layer::GrowingSeason | Layer::PlantGrowth | Layer::Dryness | Layer::Food | Layer::Rocks | Layer::Plain => Some(PLAIN_SEA),
        _ if layer.is_people() => Some(PEOPLE_SEA),
        _ => None,
    }
}

pub fn lake_color(layer: Layer) -> Rgb {
    match layer {
        Layer::States | Layer::Cultures | Layer::Religions => [52, 74, 98],
        Layer::Satellite => [44, 92, 124],
        Layer::Snow(_) => palette::SEA_ICE[0].1,
        _ => [120, 170, 214],
    }
}

/// The tint the renderer gives rivers.
pub fn river_color(layer: Layer) -> Rgb {
    match layer {
        Layer::Satellite => [46, 96, 132],
        Layer::States | Layer::Cultures | Layer::Religions => [58, 82, 108],
        Layer::Rain(_) | Layer::GrowingSeason | Layer::PlantGrowth | Layer::Dryness | Layer::Food | Layer::Rocks | Layer::Plain => [44, 84, 124],
        _ => [60, 110, 200],
    }
}

/// River field range: `value/255 · RIVER_FIELD_SPAN − RIVER_FIELD_BIAS`
/// is the distance to the nearest river's centre line in texels, less that river's size
/// bonus. 255 = no river near. `planet.wgsl` (`albedo`) holds the same two numbers.
pub const RIVER_FIELD_SPAN: f64 = 8.0;
pub const RIVER_FIELD_BIAS: f64 = 2.0;

/// Does this layer show rivers?
pub fn layer_has_rivers(layer: Layer) -> bool {
    layer.is_people() || matches!(layer, Layer::Satellite | Layer::Elevation | Layer::Rain(_) | Layer::GrowingSeason | Layer::PlantGrowth | Layer::Dryness | Layer::Food | Layer::Rocks | Layer::Plain)
}

/// Bake the rivers into a one-byte-per-texel equirect image (`w` × `h`, row 0 = north,
/// column 0 = 180° W) as a **distance field** (see [`RIVER_FIELD_SPAN`]). The renderer
/// turns it into a line of constant width **on screen**, so rivers are neither fat when
/// zoomed in nor lost when zoomed out. It has its own, finer texture than the layer
/// (the app asks for 8192 wide), because a line can't be thinner than about a texel.
///
/// s08b (Matt: "too wide, too many, unnatural" on an imported continent). Before, this
/// baked coverage 0.5–2.6 texels wide (10–50 km on the ground), which the view magnified.
/// A thinner coverage (two widths tried) vanished at whole-world zoom: a texel-bound line
/// can't suit both. Also new:
/// - **stubs are hidden**: a headwater that joins a bigger river within two hops;
/// - **courses are curved**: a Catmull-Rom spline through the nodes (so the network stays
///   connected) plus a small sideways wander, keyed to the node's position so every bake
///   draws the same line;
/// - **bigger rivers are a little wider** (the size bonus, up to half a texel of a
///   2048-wide image), growing along each reach.
pub fn bake_rivers(w: u32, h: u32, rivers: &[rg_erosion::RiverSegment], windows: &[Window]) -> Vec<u8> {
    use crate::river_lines::{bonus_texels, Courses, STEPS};
    let mut img = RiverField::new(w, h);
    let to_px = |d: DVec3| -> (f64, f64) {
        let lat = d.z.clamp(-1.0, 1.0).asin_det();
        let lon = d.y.atan2_det(d.x);
        ((lon + PI) / (2.0 * PI) * w as f64, (PI / 2.0 - lat) / PI * h as f64)
    };
    let mut line = |a: DVec3, b: DVec3, bonus: f64| {
        let from = to_px(a);
        let mut to = to_px(b);
        if (to.0 - from.0).abs() > w as f64 / 2.0 {
            to.0 += if to.0 < from.0 { w as f64 } else { -(w as f64) };
        }
        img.line(from, to, bonus);
    };
    // The curves are shared with the near view's lines (`river_lines.rs`).
    let courses = Courses::new(rivers, windows);
    for i in courses.drawn() {
        let reach = courses.reach(i);
        let mut prev = reach.at(0.0);
        for k in 1..=STEPS {
            let t = k as f64 / STEPS as f64;
            let cur = reach.at(t);
            // The size in the middle of the piece.
            line(prev, cur, bonus_texels(reach.bonus(t - 0.5 / STEPS as f64), w));
            prev = cur;
        }
    }
    img.texels
}

/// A picture of the distance to the nearest river, one byte per texel (see [`RIVER_FIELD_SPAN`]).
/// Its left and right edges join.
struct RiverField {
    w: u32,
    h: u32,
    texels: Vec<u8>,
}

impl RiverField {
    fn new(w: u32, h: u32) -> Self {
        Self { w, h, texels: vec![255u8; (w * h) as usize] }
    }

    /// Draw a straight piece. Places are in texels, texel centres at half steps.
    fn line(&mut self, (x0, y0): (f64, f64), (x1, y1): (f64, f64), bonus: f64) {
        use crate::river_lines::FIELD_REACH as REACH;
        let (w, h) = (self.w, self.h);
        let (minx, maxx) = (x0.min(x1) - REACH - 1.0, x0.max(x1) + REACH + 1.0);
        let (miny, maxy) = (y0.min(y1) - REACH - 1.0, y0.max(y1) + REACH + 1.0);
        let (dx, dy) = (x1 - x0, y1 - y0);
        let len2 = (dx * dx + dy * dy).max(1e-9);
        for py in (miny.floor() as i64)..=(maxy.ceil() as i64) {
            if py < 0 || py >= h as i64 {
                continue;
            }
            for px in (minx.floor() as i64)..=(maxx.ceil() as i64) {
                let (cx, cy) = (px as f64 + 0.5, py as f64 + 0.5);
                let t = (((cx - x0) * dx + (cy - y0) * dy) / len2).clamp(0.0, 1.0);
                let (qx, qy) = (x0 + dx * t - cx, y0 + dy * t - cy);
                let field = (qx * qx + qy * qy).sqrt() - bonus;
                if field >= REACH {
                    continue;
                }
                let xi = px.rem_euclid(w as i64) as u32;
                let k = (py as u32 * w + xi) as usize;
                let a = ((field + RIVER_FIELD_BIAS) / RIVER_FIELD_SPAN * 255.0).round().clamp(0.0, 254.0);
                self.texels[k] = self.texels[k].min(a as u8);
            }
        }
    }
}

#[cfg(test)]
mod lake_tests {
    use super::visible_lakes;
    use rg_geo::{CubeFace, CubeField};

    #[test]
    fn small_lakes_are_hidden_and_big_ones_kept() {
        let mut f = CubeField::<f32>::from_fn(16, |_| 0.0);
        let face = CubeFace::ALL[0];
        let one = f.index(face, 2, 2);
        f.data[one] = 30.0;
        for j in 8..11 {
            for i in 8..11 {
                let k = f.index(face, i, j);
                f.data[k] = 50.0;
            }
        }
        let v = visible_lakes(&f, 4, &[]);
        assert!(v.data[one] < 0.0, "a one-node pit is hidden");
        assert_eq!(v.data[f.index(face, 9, 9)], 48.0, "a 9-node lake is kept");
        let v = visible_lakes(&f, 4, &[f.sample_dir(face, 2, 2)]);
        assert!(v.data[one] > 0.0, "but not where a river ends");
    }

    /// A lake across the cube's edge is one lake: shown on both sides or on neither.
    #[test]
    fn lakes_go_on_across_the_cubes_edges() {
        let corner = glam::DVec3::new(1.0, 1.0, 1.0).normalize();
        for at in [glam::DVec3::new(1.0, 0.999, 0.1).normalize(), corner] {
            let f = CubeField::<f32>::from_fn(16, |d| if d.angle_between(at) < 0.15 { 1.0 } else { 0.0 });
            let shown = |v: &CubeField<f32>| v.data.iter().filter(|&&d| d > 0.0).count();
            assert_eq!(shown(&visible_lakes(&f, 4, &[])), 0, "too shallow");
            assert_eq!(shown(&visible_lakes(&f, 1000, &[at])), f.data.iter().filter(|&&d| d > 0.0).count());
        }
    }
}

#[cfg(test)]
mod satellite_tests {
    use super::{satellite, ClimateSample};

    /// Bare rock comes gradually with the cold. It was switched on where the warmest month falls below
    /// 12 °C, and high ground in the tropics looked cut out of grey paper.
    #[test]
    fn bare_rock_has_no_hard_edge() {
        let at = |warmest: f32| {
            let mut t = [warmest - 4.0; 12];
            t[6] = warmest;
            satellite(&ClimateSample { t, p: [90.0; 12], ice_fine: 0.0 }, 3400.0, 15.0)
        };
        for k in 0..150 {
            let warmest = 1.5 + k as f32 * 0.1;
            let (a, b) = (at(warmest), at(warmest + 0.1));
            let step = (0..3).map(|c| a[c].abs_diff(b[c])).max().unwrap();
            assert!(step <= 6, "{a:?} to {b:?} at {warmest} °C");
        }
    }
}
