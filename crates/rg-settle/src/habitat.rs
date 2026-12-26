//! The ground on the society grid, and how good it is to live on.

use rg_geo::DetMath;
use crate::{SettleInput, SOCIETY_RES};
use glam::DVec3;
use rg_climate::water::{budyko_fu_runoff_mm, thornthwaite_pet_mm, FU_OMEGA};
use rg_climate::Koppen;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, smoothstep};

/// Standard lapse rate, °C per metre (the climate model's own value).
const LAPSE_C_PER_M: f64 = 4.9e-3;
/// Points per side sampled inside each cell to measure its land share and mean height.
const SUB: i32 = 4;

/// One society cell, reduced from the world's own resolution.
#[derive(Clone, Copy, Debug, Default)]
pub struct Cell {
    pub area_km2: f64,
    /// Shares of the cell that are dry land and lake; the rest is sea.
    pub land: f64,
    pub lake: f64,
    /// Mean height of its dry land, m (0 if none).
    pub height_m: f64,
    /// Steepest mean slope to a neighbouring cell (rise over run).
    pub slope: f64,
    /// Largest discharge of a river passing through, m³/s.
    pub discharge_m3s: f64,
    pub koppen: u8,
    /// 0..1, see [`habitability`].
    pub habitability: f64,
}

/// `SUB` × `SUB` points spread over the cell around `d`, on the sphere.
fn points_in_cell(d: DVec3, spacing_rad: f64) -> impl Iterator<Item = DVec3> {
    let east = DVec3::Z.cross(d).normalize_or(DVec3::X);
    let north = d.cross(east);
    (0..SUB * SUB).map(move |k| {
        let t = |k: i32| ((k as f64 + 0.5) / SUB as f64 - 0.5) * spacing_rad;
        (d + east * t(k % SUB) + north * t(k / SUB)).normalize()
    })
}

/// Measure every society cell. `discharge` is per society node (from the river pass).
pub fn cells(input: &SettleInput, grid: &Grid, discharge: &[f64]) -> Vec<Cell> {
    assert_eq!(grid.res, SOCIETY_RES);
    let sphere_km2 = 4.0 * std::f64::consts::PI * (input.radius_m / 1000.0).powi_det(2);
    let ground = par_map(grid.n, |a| {
        let (mut land, mut lake, mut height) = (0.0, 0.0, 0.0);
        for p in points_in_cell(grid.dir[a], grid.spacing_rad()) {
            let h = input.height_m.sample(p) as f64;
            if h <= 0.0 {
                continue;
            }
            // Half the points around a lake sample count as lake (bilinear > 0 would give all).
            if input.lake_depth_m.is_some_and(|l| l.nearest(p) > 0.0) {
                lake += 1.0;
            } else {
                land += 1.0;
                height += h;
            }
        }
        let n = (SUB * SUB) as f64;
        Cell {
            area_km2: grid.weight[a] as f64 * sphere_km2,
            land: land / n,
            lake: lake / n,
            height_m: if land > 0.0 { height / land } else { 0.0 },
            discharge_m3s: discharge[a],
            ..Cell::default()
        }
    });
    par_map(grid.n, |a| {
        let mut c = ground[a];
        if c.land == 0.0 {
            return c;
        }
        let mut water_next_door = 0.0f64;
        for &b in grid.neighbors(a) {
            let o = &ground[b as usize];
            let run = (grid.dir[a] - grid.dir[b as usize]).length() * input.radius_m;
            c.slope = c.slope.max((c.height_m - o.height_m).abs() / run);
            water_next_door = water_next_door.max(1.0 - o.land);
        }
        let climate = Climate::at(input, grid.dir[a], c.height_m);
        c.koppen = climate.koppen as u8;
        c.habitability = habitability(&c, &climate, water_next_door.max(1.0 - c.land));
        c
    })
}

/// Climate of one place, corrected to its real height.
pub struct Climate {
    pub koppen: Koppen,
    /// Growing degree-days above 5 °C, per year.
    pub gdd5: f64,
    /// Actual over potential evapotranspiration, 0..1: how much of the crops' thirst rain meets.
    pub moisture: f64,
}

impl Climate {
    pub fn at(input: &SettleInput, d: DVec3, height_m: f64) -> Climate {
        let c = input.climate;
        let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
        // Bilinear weights on the climate grid (cell-centred, longitude wraps).
        let (w, h) = (c.width as f64, c.height as f64);
        let fy = ((0.5 - lat / std::f64::consts::PI) * h - 0.5).clamp(0.0, h - 1.0);
        let fx = (lon / std::f64::consts::TAU + 0.5) * w - 0.5;
        let (x0, y0) = (fx.floor(), fy.floor());
        let (tx, ty) = (fx - x0, fy - y0);
        let col = |x: f64| x.rem_euclid(w) as u32 % c.width;
        let row = |y: f64| (y as u32).min(c.height - 1);
        let corners = [
            (c.index(col(x0), row(y0)), (1.0 - tx) * (1.0 - ty)),
            (c.index(col(x0 + 1.0), row(y0)), tx * (1.0 - ty)),
            (c.index(col(x0), row(y0 + 1.0)), (1.0 - tx) * ty),
            (c.index(col(x0 + 1.0), row(y0 + 1.0)), tx * ty),
        ];
        // The model already cooled its own (coarse) land by its height; correct the rest.
        let seen = input.climate_heights.map_or(height_m, |g| g.sample(lat, lon).max(0.0) as f64);
        let cooler = LAPSE_C_PER_M * (height_m - seen);
        let blend = |months: &[[f32; 12]], m: usize| corners.iter().map(|&(k, w)| months[k][m] as f64 * w).sum::<f64>();
        let temp: [f32; 12] = std::array::from_fn(|m| (blend(&c.temp_c, m) - cooler) as f32);
        let rain: [f32; 12] = std::array::from_fn(|m| blend(&c.precip_mm, m) as f32);
        Climate::of(&temp, &rain, lat, input.axial_tilt_deg)
    }

    /// From the months: mean temperature, °C, and rain, mm.
    pub fn of(temp: &[f32; 12], rain: &[f32; 12], lat: f64, axial_tilt_deg: f64) -> Climate {
        let year: f64 = rain.iter().map(|&p| p as f64).sum();
        let pet = thornthwaite_pet_mm(temp, lat, axial_tilt_deg);
        let used = year - budyko_fu_runoff_mm(year, pet, FU_OMEGA);
        Climate {
            koppen: Koppen::classify(temp, rain, lat >= 0.0),
            gdd5: temp.iter().map(|&t| (t as f64 - 5.0).max(0.0) * 365.0 / 12.0).sum(),
            moisture: if pet > 1.0 { (used / pet).clamp(0.0, 1.0) } else { 1.0 },
        }
    }

    /// Whether crops grow, 0..1: warm enough, and wet enough without watering. The cultivation index
    /// of Ramankutty et al. (2002, eqs 13–14), fitted to real croplands.
    pub fn crops(&self) -> (f64, f64) {
        (1.0 / (1.0 + (0.0052 * (1334.0 - self.gdd5)).exp_det()), 1.0 / (1.0 + (14.705 * (0.3295 - self.moisture)).exp_det()))
    }
}

/// How good a cell is to live on, 0..1, for people who farm. Independent of technology.
///
/// - **Climate:** the cultivation index of Ramankutty et al. (2002, eqs 13–14): one S-curve in
///   growing degree-days (cold limit), one in moisture (dry limit), fitted to real croplands.
/// - **Wet tropics** are marked down by Köppen class: the same paper finds croplands thin out
///   there because rain leaches the soils and the forest is hard to clear.
/// - **Rivers in dry land** water a strip of it (Nile, Indus).
/// - **Slope and thin air** mark it down; **fresh water and coast** mark it up.
///
/// The last three are our own numbers, not fits.
pub fn habitability(c: &Cell, climate: &Climate, water: f64) -> f64 {
    let (warm, rainfed) = climate.crops();
    let steep = 1.0 / (1.0 + (c.slope / 0.012).powi_det(2));

    // Each ~39 km stretch can lead about a hundredth of the river onto fields (the next stretch
    // needs water too), and fields need about a metre of water a year. A valley floor is at
    // most a third of a cell.
    let water_km2 = 0.01 * c.discharge_m3s * 3.156e7 / 1.0e6;
    let watered = (water_km2 / (c.area_km2 * c.land)).min(0.35);
    let wet = rainfed + (1.0 - rainfed) * watered;

    let tropical = match climate.koppen {
        Koppen::Af => 0.4,
        Koppen::Am => 0.5,
        Koppen::Aw => 0.7,
        Koppen::EF => 0.0,
        _ => 1.0,
    };
    // Lasting settlement thins out above ~3,500 m and ends near 5,000 m.
    let air = 1.0 - smoothstep(3500.0, 5200.0, c.height_m);
    let river = smoothstep(20.0, 500.0, c.discharge_m3s);
    let lake = (4.0 * c.lake).min(1.0);
    let bonus = 1.0 + 0.25 * river.max(lake) + 0.15 * water;
    // 0.8: ordinary good farmland. Only good land with water reaches 1.
    (0.8 * warm * wet * tropical * steep * air * bonus).min(1.0)
}
