//! The climate, from simplified physics: heat, wind, ocean currents and water, month by month.
//!
//! 1. **Heat** ([`Model::heat`]): what the sun gives a place, minus what it radiates, stored in
//!    the ground or the sea and carried around by wind, currents and storms. Land answers
//!    quickly and the sea slowly; from that come mild west coasts and harsh interiors.
//! 2. **Wind** ([`Model::wind`]): the three belts of a rotating planet, plus the air drawn
//!    toward warm ground and pushed out of cold ground, turned by the rotation. Monsoons.
//! 3. **Currents** ([`Model::currents`]): the gyres the wind drives in each ocean basin
//!    (Stommel 1948), and cold water welling up where it blows the surface off the coast.
//! 4. **Water** ([`Model::water`]): evaporated from sea and wet ground, carried by the wind,
//!    stopped by mountains, and raining out where the air is nearly full (Bretherton et al. 2004).
//!
//! Each depends on the others, so the four take turns a few times. The constants in [`Tune`]
//! were fitted on Earth's own relief against measured rain and temperature; see
//! `docs/design/climate-physics.md`.

use rg_geo::DetMath;
use crate::circulation::{Cells, band_wind, piecewise_cos};
use crate::ebm::{HEAT_CAPACITY_OCEAN, solve_zonal_ebm};
use crate::geography::{box_blur, land_mask};
use crate::grid::LatLonGrid;
use crate::insolation::{SOLAR_CONSTANT, daily_mean_insolation, daily_mean_sun_height, declination, month_mid_day};
use crate::koppen::Koppen;
use crate::sweep::{Balance, Stack};
use crate::types::{ClimateFields, ClimateInput, PlanetParams};
use std::f64::consts::PI;

/// Every constant that was fitted rather than known.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Tune {
    // Heat.
    /// Heat spread by storms, W/m²/K on a unit sphere.
    pub spread: f32,
    /// Heat carried by the wind: J/m²/K of air that takes part.
    pub air_heat: f32,
    /// Heat carried by currents, J/m²/K per (m/s of model current).
    pub sea_heat: f32,
    /// Water rising into the warm layer everywhere, which leaves it by sinking in cold seas, 1e-10/s.
    pub convey: f32,
    /// Heat the deep sea takes from warm latitudes and gives back at cold ones, W/m².
    pub sea_north: f32,
    /// Heat capacity of land with its air, and of the sea's top layer, J/m²/K.
    pub land_store: f32,
    pub sea_store: f32,
    /// Outgoing radiation at 0 °C and per °C, W/m².
    pub glow: f32,
    pub glow_per_k: f32,
    /// Share of sunlight reflected under a high sun, more where it stands low, more by snow and ice.
    pub shine: f32,
    pub shine_pole: f32,
    pub shine_ice: f32,
    /// More again on ice sheets: land whose warmest month stays below freezing, so its snow
    /// never melts.
    pub shine_sheet: f32,
    /// Extra share reflected by bare dry ground.
    pub shine_desert: f32,
    /// Extra share reflected by the low clouds over the sea where the sun stands low.
    pub shine_sea: f32,
    /// How much of the evaporation cools land, and shade per mm/day of rain, W/m².
    pub sweat: f32,
    /// Wet ground above 12 °C puts extra heat into evaporation, W/m² per °C.
    pub damp: f32,
    pub shade: f32,
    /// Land's head start in absorbing sunlight, W/m².
    pub land_warm: f32,
    /// Heat sinking air brings down to land, and rising air takes, W/m².
    pub sink_warm: f32,
    /// Cooling with height, °C/km, and how much less when it is freezing.
    pub lapse: f32,
    pub lapse_cold: f32,
    /// Extra cold of the air near frozen ground (it sinks and stays), per °C below -5.
    pub chill: f32,
    /// Cold water welling up at coasts.
    pub upwelling: f32,
    /// Cold water welling up on the equator, W/m²/K at the far end of a wide ocean.
    pub tongue: f32,
    // Wind.
    /// Share of the tilt the wind belts follow through the year.
    pub follow: f32,
    /// The same toward the warmest latitude of each longitude: how far of the way.
    pub follow_land: f32,
    /// Pressure per °C of warmth where it is hot and moist air rises high, hPa.
    pub warm_low: f32,
    /// How much of that is left where no rain falls: the heat lows of deserts are shallow.
    pub dry_low: f32,
    /// The same where it is freezing and the cold air is shallow.
    pub cold_high: f32,
    /// Pressure per mm/day of rain more than the rest of the latitude: rising air draws in more.
    pub rain_low: f32,
    /// How much of that wind is still there higher up, where the moisture travels.
    pub aloft: f32,
    /// The same for heat.
    pub aloft_heat: f32,
    /// Surface friction, 1e-5/s.
    pub drag: f32,
    /// Westerlies aloft against those at the ground, and trades.
    pub westerlies: f32,
    pub trades: f32,
    /// Strength of the belts' north-south flow.
    pub overturn: f32,
    // Water.
    /// Evaporation from a 27 °C sea in a 6 m/s wind into dry air, mm/day.
    pub sea_evap: f32,
    /// Evaporation from wet ground, share of the sun's energy.
    pub land_evap: f32,
    /// Days a full air column would take to rain out at the threshold, how sharply rain grows
    /// with filling, and the filling where that is.
    pub rain_days: f32,
    pub rain_sharp: f32,
    pub rain_full: f32,
    /// How much storms lower that threshold, and sun-heated land.
    pub storm_rain: f32,
    pub heat_rain: f32,
    /// The same for places warmer than the rest of their latitude, per 10 °C.
    pub warm_rain: f32,
    /// How much sinking air in the dry belts raises it.
    pub sink_dry: f32,
    /// The dry belts are highs over the eastern oceans: how much weaker they are at the far, eastern end of a continent.
    pub east_wet: f32,
    /// How much air rising over the land lowers it.
    pub uphill: f32,
    /// The same for air moving toward the pole, which must rise as it turns (Sverdrup balance).
    pub poleward: f32,
    /// Mixing of moist and dry air, m²/s times 1e6 on a planet of Earth's size: everywhere, and by storms.
    pub mix: f32,
    pub mix_storm: f32,
    /// Height that lets 1/e of the moisture over a mountain, km.
    pub barrier: f32,
    /// How much of the crests above a place's mean height counts.
    pub crests: f32,
    /// Share of the year's rain (not the month's) that wets the ground.
    pub soil: f32,
}

impl Default for Tune {
    fn default() -> Self {
        Self {
            spread: 0.0747,
            air_heat: 1.98e6,
            sea_heat: 2.34e9,
            convey: 15.0,
            sea_north: 16.2,
            land_store: 9.70e6,
            sea_store: 1.44e8,
            glow: 174.0,
            glow_per_k: 4.17,
            shine: 0.0577,
            shine_pole: 0.438,
            shine_ice: 0.0465,
            shine_sheet: 0.364,
            shine_desert: 0.242,
            shine_sea: 0.028,
            sweat: 0.29,
            damp: 3.21,
            shade: 7.89,
            land_warm: 7.86,
            sink_warm: 21.8,
            lapse: 5.33,
            lapse_cold: 0.137,
            chill: 0.486,
            upwelling: 0.966,
            tongue: 11.9,
            follow: 0.0491,
            follow_land: 0.419,
            warm_low: 1.8,
            dry_low: 0.6,
            cold_high: 0.0244,
            rain_low: 0.086,
            aloft: 3.5,
            aloft_heat: 2.2,
            drag: 45.6,
            westerlies: 0.515,
            trades: 0.105,
            overturn: 1.25,
            sea_evap: 8.74,
            land_evap: 0.126,
            rain_days: 9.5,
            rain_sharp: 6.81,
            rain_full: 0.226,
            storm_rain: 0.0582,
            heat_rain: 0.0171,
            warm_rain: 0.0818,
            sink_dry: 0.272,
            east_wet: 1.0,
            uphill: 0.0252,
            poleward: 0.267,
            mix: 3.06,
            mix_storm: 2.23,
            barrier: 4.26,
            crests: 0.294,
            soil: 0.911,
        }
    }
}

impl Tune {
    /// Every constant with its name, for the fitting tool.
    pub fn fields(&mut self) -> Vec<(&'static str, &mut f32)> {
        vec![
            ("spread", &mut self.spread),
            ("air_heat", &mut self.air_heat),
            ("sea_heat", &mut self.sea_heat),
            ("convey", &mut self.convey),
            ("sea_north", &mut self.sea_north),
            ("land_store", &mut self.land_store),
            ("sea_store", &mut self.sea_store),
            ("glow", &mut self.glow),
            ("glow_per_k", &mut self.glow_per_k),
            ("shine", &mut self.shine),
            ("shine_pole", &mut self.shine_pole),
            ("shine_ice", &mut self.shine_ice),
            ("shine_sheet", &mut self.shine_sheet),
            ("shine_desert", &mut self.shine_desert),
            ("shine_sea", &mut self.shine_sea),
            ("sweat", &mut self.sweat),
            ("damp", &mut self.damp),
            ("shade", &mut self.shade),
            ("land_warm", &mut self.land_warm),
            ("sink_warm", &mut self.sink_warm),
            ("lapse", &mut self.lapse),
            ("lapse_cold", &mut self.lapse_cold),
            ("chill", &mut self.chill),
            ("upwelling", &mut self.upwelling),
            ("tongue", &mut self.tongue),
            ("follow", &mut self.follow),
            ("follow_land", &mut self.follow_land),
            ("warm_low", &mut self.warm_low),
            ("dry_low", &mut self.dry_low),
            ("cold_high", &mut self.cold_high),
            ("rain_low", &mut self.rain_low),
            ("aloft", &mut self.aloft),
            ("aloft_heat", &mut self.aloft_heat),
            ("drag", &mut self.drag),
            ("westerlies", &mut self.westerlies),
            ("trades", &mut self.trades),
            ("overturn", &mut self.overturn),
            ("sea_evap", &mut self.sea_evap),
            ("land_evap", &mut self.land_evap),
            ("rain_days", &mut self.rain_days),
            ("rain_sharp", &mut self.rain_sharp),
            ("rain_full", &mut self.rain_full),
            ("storm_rain", &mut self.storm_rain),
            ("heat_rain", &mut self.heat_rain),
            ("warm_rain", &mut self.warm_rain),
            ("sink_dry", &mut self.sink_dry),
            ("east_wet", &mut self.east_wet),
            ("uphill", &mut self.uphill),
            ("poleward", &mut self.poleward),
            ("mix", &mut self.mix),
            ("mix_storm", &mut self.mix_storm),
            ("barrier", &mut self.barrier),
            ("crests", &mut self.crests),
            ("soil", &mut self.soil),
        ]
    }
}

/// How often heat, wind, currents and water take turns.
pub(crate) const ROUNDS: usize = 7;
/// Years the heat runs in the first round and in each of the others; steps a month.
const YEARS_FIRST: usize = 6;
const YEARS_MORE: usize = 2;
/// Rain is solved until the air's filling (0-1) changes by less than this from step to step,
/// or for this many steps.
pub(crate) const CLOSE: f32 = 1e-3;
const WATER_STEPS: usize = 80;
const STEPS: usize = 3;
/// The deepest the sea's top layer is moved by the wind in the current model, m.
const GYRE_DEPTH_M: f32 = 500.0;
/// Friction of the gyres, 1/s: makes western boundary currents ~200 km wide.
const GYRE_DRAG: f32 = 4.0e-6;
const DAY_S: f32 = 86_400.0;
/// Energy to evaporate a mm of water a day, W/m².
const EVAPORATE_W: f32 = 28.9;

/// The climate of a planet with this relief. The output grid is the input's.
pub fn climate(planet: &PlanetParams, input: &ClimateInput) -> ClimateFields {
    climate_with(planet, input, &Tune::default())
}

pub fn climate_with(planet: &PlanetParams, input: &ClimateInput, tune: &Tune) -> ClimateFields {
    climate_to(planet, input, tune, ROUNDS, CLOSE, None)
}

/// What an author adds to the physics (`by_hand`), for every cell.
pub struct Push {
    /// How much of the moisture is held back on the way, per m: it goes down as `exp(-wall * m)`.
    pub wall: Vec<f32>,
    /// Heat brought to the sea, W/m². It does nothing on land.
    pub heat: Vec<f32>,
}

pub(crate) fn climate_pushed(planet: &PlanetParams, input: &ClimateInput, push: Option<&Push>) -> ClimateFields {
    climate_to(planet, input, &Tune::default(), ROUNDS, CLOSE, push)
}

/// The same with another number of rounds, and rain solved until no cell's filling moves by
/// more than `close`: the tests check that more of either changes little.
pub(crate) fn climate_to(planet: &PlanetParams, input: &ClimateInput, tune: &Tune, rounds: usize, close: f32, push: Option<&Push>) -> ClimateFields {
    let m = Model { push, ..Model::new(planet, input, tune) };
    let warm = m.conveyor();
    let mut s = State::new(&m);
    for round in 0..rounds {
        m.heat(&mut s, if round == 0 { YEARS_FIRST } else { YEARS_MORE });
        let wind = by_month(|month| m.wind(month, &s.temp[month], &s.rain[month]));
        s.wind = wind;
        m.currents(&mut s, &warm);
        let water = by_month(|month| m.water(month, &s, close));
        // Rain draws in wind and wind brings rain. Taking each answer whole makes the two swing
        // between extremes for ever; half of the old one kept, they settle.
        let keep = if round == 0 { 0.0 } else { 0.5 };
        for (month, (rain, evap, air)) in water.into_iter().enumerate() {
            blend(&mut s.rain[month], &rain, keep);
            blend(&mut s.evap[month], &evap, keep);
            s.air[month] = air;
        }
        m.wet_ground(&mut s);
    }
    m.finish(planet, s)
}

/// Part old, part new.
fn blend(old: &mut [f32], new: &[f32], keep: f32) {
    for (a, b) in old.iter_mut().zip(new) {
        *a = keep * *a + (1.0 - keep) * b;
    }
}

impl ClimateInput {
    /// From heights on a grid `k` times as fine: a cell is land if most of it is, and then as
    /// high as its land; its crest is the highest point along every line through it, averaged.
    pub fn from_fine(fine: &LatLonGrid<f32>, k: usize) -> Self {
        let (w, h) = (fine.width as usize / k, fine.height as usize / k);
        let (mut height, mut crest) = (vec![0.0f32; w * h], vec![0.0f32; w * h]);
        for i in 0..w * h {
            let (x0, y0) = (i % w * k, i / w * k);
            let at = |a: usize, b: usize| fine.data[(y0 + b) * w * k + x0 + a];
            let (mut land, mut sea) = ((0.0f32, 0usize), (0.0f32, 0usize));
            for j in 0..k * k {
                let v = at(j % k, j / k);
                let side = if v >= 0.0 { &mut land } else { &mut sea };
                *side = (side.0 + v, side.1 + 1);
            }
            let (sum, count) = if land.1 >= sea.1 { land } else { sea };
            height[i] = sum / count as f32;
            let rows: f32 = (0..k).map(|b| (0..k).map(|a| at(a, b)).fold(0.0, f32::max)).sum();
            let columns: f32 = (0..k).map(|a| (0..k).map(|b| at(a, b)).fold(0.0, f32::max)).sum();
            crest[i] = (rows + columns) / (2 * k) as f32;
        }
        let grid = |data| LatLonGrid::from_vec(w as u32, h as u32, data);
        Self { height_m: grid(height), crest_m: Some(grid(crest)) }
    }
}

/// A field over the grid.
type Field = Vec<f32>;

/// `f` for the twelve months, on as many threads as there are.
fn by_month<T: Send>(f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    if cfg!(target_arch = "wasm32") {
        return (0..12).map(f).collect();
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut out: Vec<Option<T>> = (0..12).map(|_| None).collect();
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(12);
    std::thread::scope(|scope| {
        let work = || {
            let mut mine = Vec::new();
            loop {
                let m = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if m >= 12 {
                    return mine;
                }
                mine.push((m, f(m)));
            }
        };
        let all: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        for t in all {
            for (m, v) in t.join().expect("a climate thread failed") {
                out[m] = Some(v);
            }
        }
    });
    out.into_iter().map(|v| v.expect("every month")).collect()
}

/// Wind at the ground, m/s, and the part of it that carries heat and moisture.
#[derive(Clone, Default)]
struct Wind {
    u: Field,
    v: Field,
    carry_u: Field,
    carry_v: Field,
    heat_u: Field,
    heat_v: Field,
    /// Sinking air (above 0) keeps rain away, rising air (below 0) invites it: by how much the
    /// filling at which it rains goes up.
    sinks: Field,
}

struct State {
    /// Temperature brought down to sea level at the end of the year so far.
    now: Field,
    /// The same as monthly means.
    temp: Vec<Field>,
    wind: Vec<Wind>,
    /// Rain and evaporation, mm/day.
    rain: Vec<Field>,
    evap: Vec<Field>,
    /// Water in the air, mm; empty before the first round.
    air: Vec<Field>,
    /// How wet the ground is, 0-1.
    wet: Vec<Field>,
    /// Currents (m/s), and how strongly cold water wells up (W/m²/K).
    sea_u: Field,
    sea_v: Field,
    psi: Field,
    well: Field,
}

impl State {
    fn new(m: &Model) -> Self {
        let n = m.w * m.h;
        let zero = vec![0.0; n];
        let wind = by_month(|month| m.wind(month, &zero, &zero));
        Self {
            now: (0..n).map(|i| m.start[i / m.w]).collect(),
            // Warm, so that no ice sheet forms before the first round has run.
            temp: vec![vec![50.0; zero.len()]; 12],
            wind,
            rain: vec![vec![2.5; n]; 12],
            evap: vec![vec![1.5; n]; 12],
            air: vec![vec![]; 12],
            wet: vec![vec![0.5; n]; 12],
            sea_u: zero.clone(),
            sea_v: zero.clone(),
            psi: zero.clone(),
            well: zero,
        }
    }
}

struct Model<'a> {
    t: &'a Tune,
    push: Option<&'a Push>,
    w: usize,
    h: usize,
    cells: Cells,
    tilt: f64,
    land: Vec<bool>,
    /// Height of land, km, and how far its crests stand above it.
    high: Field,
    crest: Field,
    lat: Vec<f64>,
    /// 0 at a west coast to 1 at an east coast, and back to 0 across the sea.
    east: Field,
    /// How much land bars each row's way around the globe, 0-1: without any, no current can
    /// lean on a coast and the warm layer does not cross that latitude.
    barred: Vec<f32>,
    /// How cold the latitude would be without currents: 1 where sea water sinks.
    cold: Vec<f32>,
    /// Size of a cell, m; `cos` of the latitude at the row's middle and at its northern edge.
    dx: Vec<f32>,
    dy: f32,
    cos: Vec<f32>,
    cos_edge: Vec<f32>,
    /// Coriolis parameter, 1/s.
    spin: Vec<f32>,
    /// First guess of the temperature by row.
    start: Vec<f32>,
    /// Sunlight above the air per step of the year and row, W/m².
    sun: Vec<Vec<f32>>,
    /// How low the sun stands by row, over the year's light: 0 as on the equator at the
    /// equinox, 1 at the horizon.
    low_sun: Vec<f32>,
    /// How little sun a row gets in a year, as the sine squared of the latitude on Earth that
    /// gets as little: at a strong tilt the equator is the cold place.
    sunless: Vec<f32>,
    radius: f32,
}

impl<'a> Model<'a> {
    fn new(planet: &PlanetParams, input: &ClimateInput, t: &'a Tune) -> Self {
        let (w, h) = (input.height_m.width as usize, input.height_m.height as usize);
        assert!(w >= 8 && h >= 4, "climate grid too small");
        let land = land_mask(&input.height_m);
        let high: Field = input.height_m.data.iter().map(|&e| (e / 1000.0).max(0.0)).collect();
        let lat: Vec<f64> = (0..h).map(|y| PI / 2.0 - (y as f64 + 0.5) * PI / h as f64).collect();
        let radius = planet.radius_m as f32;
        let cos: Vec<f32> = lat.iter().map(|l| l.cos_det() as f32).collect();
        let omega = 2.0 * PI / (planet.rotation_hours.abs().max(0.5) * 3600.0);
        let tilt = planet.axial_tilt_deg.to_radians();
        let zonal = solve_zonal_ebm(planet, HEAT_CAPACITY_OCEAN);
        let mut east = vec![0.5f32; w * h];
        let mut barred = vec![0.0f32; h];
        for y in 0..h {
            // Go around once, stretch by stretch of land or sea.
            let is_land = |x: usize| land[y * w + x % w];
            let Some(coast) = (0..w).find(|&x| is_land(x) != is_land(x + w - 1)) else { continue };
            let mut from = coast;
            let mut widest = 0; // stretch of sea
            while from < coast + w {
                let to = (from..coast + w).find(|&x| is_land(x) != is_land(from)).unwrap_or(coast + w);
                if !is_land(from) {
                    widest = widest.max(to - from);
                }
                for x in from..to {
                    let part = (x - from) as f32 / (to - from).max(2) as f32;
                    east[y * w + x % w] = if is_land(from) { part } else { 1.0 - part };
                }
                from = to;
            }
            barred[y] = 1.0 - smooth(0.7, 0.95, widest as f32 / w as f32);
        }
        // Rows disagree where coasts are ragged.
        let reach = ((h as f64 / 180.0 * 3.0).round() as usize).max(1);
        let east = box_blur(&box_blur(&east, w, h, reach), w, h, reach);
        let by_step = |f: &dyn Fn(f64, f64) -> f64| -> Vec<Vec<f32>> {
            (0..12 * STEPS)
                .map(|s| {
                    let decl = declination((s as f64 + 0.5) * 365.0 / (12 * STEPS) as f64, tilt);
                    lat.iter().map(|&l| f(l, decl) as f32).collect()
                })
                .collect()
        };
        let sun = by_step(&|l, decl| daily_mean_insolation(l, decl, SOLAR_CONSTANT * planet.solar_constant_rel));
        let low = by_step(&|l, decl| 1.0 - (daily_mean_sun_height(l, decl) / (PI / 4.0)).min(1.0).powi_det(2));
        let year: Vec<f32> = (0..h).map(|y| sun.iter().map(|s| s[y]).sum::<f32>()).collect();
        let low_sun = (0..h).map(|y| sun.iter().zip(&low).map(|(s, l)| s[y] * l[y]).sum::<f32>() / year[y].max(1e-6)).collect();
        let all = year.iter().zip(&cos).map(|(s, c)| s * c).sum::<f32>() / cos.iter().sum::<f32>();
        // On Earth a year's sun falls with the second Legendre polynomial of the sine (North 1975).
        let sunless = year.iter().map(|s| (((1.0 - s / all) / 0.477 * 2.0 + 1.0) / 3.0).clamp(0.0, 1.0)).collect();
        Self {
            t,
            push: None,
            w,
            h,
            cells: Cells::new(planet),
            tilt,
            land,
            crest: match &input.crest_m {
                Some(c) => c.data.iter().zip(&high).map(|(&c, h)| (c / 1000.0 - h).max(0.0)).collect(),
                None => vec![0.0; w * h],
            },
            high,
            dx: cos.iter().map(|c| radius * c * (2.0 * PI / w as f64) as f32).collect(),
            dy: radius * (PI / h as f64) as f32,
            cos_edge: (0..=h).map(|y| ((PI / 2.0 - y as f64 * PI / h as f64).cos_det() as f32).max(0.0)).collect(),
            cos,
            spin: lat.iter().map(|l| (2.0 * omega * l.sin_det()) as f32).collect(),
            start: lat.iter().map(|&l| zonal.at(l, 11) as f32).collect(),
            cold: lat.iter().map(|&l| smooth(1.0, -7.0, (0..12).map(|m| zonal.at(l, m) as f32).sum::<f32>() / 12.0)).collect(),
            lat,
            sun,
            low_sun,
            sunless,
            east,
            barred,
            radius,
        }
    }

    /// Index of the cell to the west, east, north and south.
    fn around(&self, i: usize) -> [usize; 4] {
        let (x, y) = (i % self.w, i / self.w);
        let row = y * self.w;
        [
            row + (x + self.w - 1) % self.w,
            row + (x + 1) % self.w,
            if y > 0 { i - self.w } else { i },
            if y + 1 < self.h { i + self.w } else { i },
        ]
    }

    /// Couplings of plain mixing at `rate(row edge or row)` m²/s, in 1/s.
    fn mixing(&self, y: usize) -> [f32; 3] {
        let ew = 1.0 / (self.dx[y] * self.dx[y]);
        let ns = |edge: usize| self.cos_edge[edge] / (self.cos[y] * self.dy * self.dy);
        [ew, ns(y), ns(y + 1)]
    }

    // ---------------------------------------------------------------------------------- heat

    /// Runs on cells of ~2°: heat is spread too far for anything finer to matter.
    fn heat(&self, s: &mut State, years: usize) {
        let t = self.t;
        let c = Coarse::new(self.w, self.h);
        let (w, h) = (c.w, c.h);
        let (dx, dy) = (|y: usize| 2.0 * PI as f32 * self.radius * c.cos(y) / w as f32, PI as f32 * self.radius / h as f32);
        let share: Field = c.down(&self.land.iter().map(|&l| l as u8 as f32).collect::<Vec<_>>());
        let start = c.rows(&self.start);
        let sun: Vec<Vec<f32>> = self.sun.iter().map(|r| c.rows(r)).collect();
        let low_sun = c.rows(&self.low_sun);
        let sunless = c.rows(&self.sunless);
        let well = c.down(&s.well);
        let (sea_u, sea_v) = (c.down(&s.sea_u), c.down(&s.sea_v));
        let brought_by_hand: Option<Field> = self.push.map(|p| c.down(&(0..self.w * self.h).map(|i| if self.land[i] { 0.0 } else { p.heat[i] }).collect::<Vec<_>>()));
        let dt = 365.0 * DAY_S / (12 * STEPS) as f32;
        let mut now = c.down(&s.now);
        // What moves the heat, and what a month's rain does to it.
        let mut moved = by_month(|m| {
            let mut by_sea = [vec![0.0f32; w * h], vec![0.0f32; w * h]];
            let mut b = Balance::new(w, h);
            let (u, v) = (c.down(&s.wind[m].heat_u), c.down(&s.wind[m].heat_v));
            // Under sea ice warm currents run deep and keep most of their heat.
            let open: Field = c.down(&s.temp[m]).iter().map(|t| 1.0 - 0.8 * ((-t - 3.0) / 12.0).clamp(0.0, 1.0)).collect();
            for i in 0..w * h {
                let y = i / w;
                let k = t.spread * self.radius * self.radius;
                let (su, sv) = (t.sea_heat * open[i] * sea_u[i], t.sea_heat * open[i] * sea_v[i]);
                by_sea[0][i] = su / dx(y);
                by_sea[1][i] = sv / dy;
                let (u, v) = (t.air_heat * u[i] + su, t.air_heat * v[i] + sv);
                let ew = k / (dx(y) * dx(y));
                let ns = |edge: usize| k * c.cos_edge(edge) / (c.cos(y) * dy * dy);
                b.west[i] = ew + u.max(0.0) / dx(y);
                b.east[i] = ew + (-u).max(0.0) / dx(y);
                b.south[i] = if y + 1 < h { ns(y + 1) + v.max(0.0) / dy } else { 0.0 };
                b.north[i] = if y > 0 { ns(y) + (-v).max(0.0) / dy } else { 0.0 };
            }
            // Per unit of land: dry ground shines, evaporation cools. Everywhere: clouds shade.
            let dry: Field = (0..self.w * self.h).map(|i| if self.land[i] { 1.0 - s.wet[m][i] } else { 0.0 }).collect();
            let sweat: Field = (0..self.w * self.h).map(|i| if self.land[i] { s.evap[m][i] } else { 0.0 }).collect();
            let shade: Field = s.rain[m].iter().map(|r| r.min(12.0)).collect();
            let wet: Field = (0..self.w * self.h).map(|i| if self.land[i] { s.wet[m][i] } else { 0.0 }).collect();
            let sinks: Field = (0..self.w * self.h).map(|i| if self.land[i] { s.wind[m].sinks[i] / 0.1 } else { 0.0 }).collect();
            (b, c.down(&dry), c.down(&sweat), c.down(&shade), c.down(&wet), c.down(&sinks), by_sea)
        });
        let frozen = |temp: f32| ((-temp - 3.0) / 12.0).clamp(0.0, 1.0);
        // Ice sheets grow and shrink from year to year, by how warm the last one got.
        let on_land: Field = c.down(&self.high);
        let ground = |i: usize, sea_level: f32| sea_level - on_land[i] / share[i].max(1e-3) * t.lapse;
        let mut warmest = c.down(&(0..self.w * self.h).map(|i| s.temp.iter().map(|m| m[i]).fold(f32::MIN, f32::max)).collect::<Vec<_>>());
        let mut stack = Stack::new(w, h);
        let mut means = vec![vec![0.0f32; w * h]; 12];
        for year in 0..years {
            let sheet: Field = (0..w * h).map(|i| if share[i] > 0.0 { share[i] * (-ground(i, warmest[i]) / 6.0).clamp(0.0, 1.0) } else { 0.0 }).collect();
            warmest.fill(f32::MIN);
            for (step, sun) in sun.iter().enumerate() {
                let m = step / STEPS;
                let (b, dry, sweat, shade, wet, sinks, by_sea) = &mut moved[m];
                // Currents only move heat. What warm water brings to cold seas, the deep water that
                // rises for it takes from all the open sea.
                let (mut brought, mut room) = (0.0f64, 0.0f64);
                for i in 0..w * h {
                    let (y, x) = (i / w, i % w);
                    let here = now[i];
                    let (su, sv) = (by_sea[0][i], by_sea[1][i]);
                    let east_west = if b.west[i] > b.east[i] { now[y * w + (x + w - 1) % w] - here } else { here - now[y * w + (x + 1) % w] };
                    let north_south = match b.south[i] > b.north[i] {
                        true if y + 1 < h => now[i + w] - here,
                        false if y > 0 => here - now[i - w],
                        _ => 0.0,
                    };
                    brought += (c.cos(y) * (su * east_west + sv * north_south)) as f64;
                    room += (c.cos(y) * (1.0 - share[i]) * (1.0 - frozen(here))) as f64;
                }
                let rising = if room > 0.0 { (brought / room) as f32 } else { 0.0 };
                for i in 0..w * h {
                    let y = i / w;
                    let here = now[i];
                    let ice = frozen(here);
                    let sea = 1.0 - share[i];
                    let shine = t.shine + t.shine_pole * low_sun[y] + t.shine_ice * ice + t.shine_sheet * sheet[i] + t.shine_desert * dry[i] + t.shine_sea * sea * low_sun[y];
                    let damp = if here > 12.0 { t.damp * wet[i] } else { 0.0 };
                    // Ice keeps the sea's warmth in.
                    let sea_store = t.sea_store + (1.5 * t.land_store - t.sea_store) * ice;
                    let store = (share[i] * t.land_store + sea * sea_store) / dt;
                    let gain = sun[y] * (1.0 - shine) - t.glow - t.shade * shade[i] + share[i] * t.land_warm
                        - t.sweat * EVAPORATE_W * sweat[i]
                        + well[i] * (start[y] - 8.0)
                        + damp * 12.0
                        + t.sink_warm * sinks[i]
                        - rising * sea * (1.0 - ice)
                        + t.sea_north * sea * (1.0 - ice) * (1.0 - sunless[y]) * (17.5 * sunless[y] * sunless[y] - 1.5);
                    b.diag[i] = b.west[i] + b.east[i] + b.north[i] + b.south[i] + t.glow_per_k + well[i] + damp + store;
                    let gain = brought_by_hand.as_ref().map_or(gain, |h| gain + h[i]);
                    b.rhs[i] = gain + store * here;
                }
                b.solve(&mut now, &mut stack, 1);
                for (top, now) in warmest.iter_mut().zip(&now) {
                    *top = top.max(*now);
                }
                if year + 1 == years {
                    for (a, b) in means[m].iter_mut().zip(&now) {
                        *a += b / STEPS as f32;
                    }
                }
            }
        }
        s.now = c.up(&now);
        s.temp = means.iter().map(|f| c.up(f)).collect();
    }

    /// Temperature at the ground's own height.
    fn at_ground(&self, i: usize, sea_level: f32) -> f32 {
        let chill = if self.land[i] { self.t.chill * (-5.0 - sea_level).max(0.0) } else { 0.0 };
        sea_level - chill - self.high[i] * (self.t.lapse - self.t.lapse_cold * (-sea_level / 20.0).clamp(0.0, 1.0))
    }

    // ---------------------------------------------------------------------------------- wind

    /// How far north the wind belts sit at each longitude, degrees: they follow the sun a month
    /// late, and lean toward the warmest latitude.
    fn belts(&self, month: usize, temp: &[f32]) -> Vec<f64> {
        let (w, h) = (self.w, self.h);
        let sun = declination(month_mid_day(month) - 30.0, self.tilt).to_degrees();
        let reach = (self.tilt.to_degrees().abs() + 15.0).min(70.0);
        let rows: Vec<usize> = (0..h).filter(|&y| self.lat[y].to_degrees().abs() < reach).collect();
        let warmest: Vec<f64> = (0..w)
            .map(|x| {
                let top = rows.iter().map(|&y| temp[y * w + x]).fold(f32::MIN, f32::max);
                let (mut sum, mut all) = (0.0, 0.0);
                for &y in &rows {
                    let k = ((temp[y * w + x] - top) / 1.5).exp_det() as f64 * self.cos[y] as f64;
                    sum += k * self.lat[y].to_degrees();
                    all += k;
                }
                sum / all.max(1e-9)
            })
            .collect();
        // Over about 25 degrees of longitude.
        let r = (w / 28).max(1);
        (0..w)
            .map(|x| {
                let near = (0..=2 * r).map(|k| warmest[(x + w + k - r) % w]).sum::<f64>() / (2 * r + 1) as f64;
                self.t.follow as f64 * sun + self.t.follow_land as f64 * near
            })
            .collect()
    }

    fn wind(&self, month: usize, temp: &[f32], rain: &[f32]) -> Wind {
        let (w, h, t) = (self.w, self.h, self.t);
        let shift = self.belts(month, temp);
        // Warmer or wetter than the rest of its latitude: low pressure (hPa, upside down).
        let mut low = vec![0.0f32; w * h];
        for y in 0..h {
            let row = y * w..(y + 1) * w;
            let mean = |f: &[f32]| f[row.clone()].iter().sum::<f32>() / w as f32;
            let (mt, mr) = (mean(temp), mean(rain));
            let warm = smooth(0.0, 22.0, mt);
            for i in row {
                let deep = t.dry_low + (1.0 - t.dry_low) * smooth(0.0, 4.0, rain[i]);
                let per_deg = t.cold_high + (t.warm_low * if temp[i] > mt { deep } else { 1.0 } - t.cold_high) * warm;
                low[i] = per_deg * (temp[i] - mt) + t.rain_low * (rain[i] - mr).clamp(-8.0, 8.0);
            }
        }
        let reach = ((300_000.0 / self.dy).round() as usize).max(1);
        let low = box_blur(&box_blur(&low, w, h, reach), w, h, reach);
        // The westerlies are as strong as the contrast between warm and cold latitudes
        // (thermal wind): winter storms, quiet summers.
        let at = |lat: f64| {
            let y = (((90.0 - lat) / 180.0 * h as f64) as usize).min(h - 1);
            temp[y * w..(y + 1) * w].iter().sum::<f32>() / w as f32
        };
        let edge = self.cells.hadley_deg;
        let west = [1.0, -1.0].map(|side| ((at(side * 0.8 * edge) - at(side * (edge + 40.0).min(80.0))) / 28.0).clamp(0.3, 2.0));
        let drag = t.drag * 1e-5;
        let mut out = Wind { u: vec![0.0; w * h], v: vec![0.0; w * h], carry_u: vec![0.0; w * h], carry_v: vec![0.0; w * h], sinks: vec![0.0; w * h], heat_u: vec![0.0; w * h], heat_v: vec![0.0; w * h] };
        for i in 0..w * h {
            let y = i / w;
            let [we, ea, no, so] = self.around(i);
            let (u0, v0) = band_wind(self.lat[y].to_degrees(), shift[i % w], &self.cells);
            let (u0, v0) = (u0 as f32, v0 as f32 * t.overturn);
            let west = west[(self.lat[y] < 0.0) as usize];
            let u0 = if u0 > 0.0 { u0 * west } else { u0 };
            // Higher up, where heat and moisture travel, it blows from the west all the way from
            // the dry belt to the pole: the polar easterlies are a thin layer on the ground.
            let from_belt = (self.lat[y].to_degrees() - shift[i % w]).abs();
            let (h_edge, f_edge) = (self.cells.hadley_deg, self.cells.ferrel_deg);
            let high = piecewise_cos(from_belt, &[(0.75 * h_edge, 0.0), (0.5 * (h_edge + f_edge), 7.0), (90.0, 0.0)]) as f32 * west;
            let polar = smooth(f_edge as f32 - 8.0, f_edge as f32 + 4.0, from_belt as f32);
            let push = 100.0 / 1.2; // hPa to Pa, over the density of air
            let dx = self.dx[y].max(self.dy * 0.2);
            let gx = push * (low[ea] - low[we]) / (2.0 * dx);
            let gy = push * (low[no] - low[so]) / (2.0 * self.dy);
            let f = self.spin[y];
            let k = 1.0 / (drag * drag + f * f);
            let (mut u1, mut v1) = (k * (drag * gx + f * gy), k * (drag * gy - f * gx));
            let calm = 12.0 / (12.0 + u1.hypot_det(v1));
            u1 *= calm;
            v1 *= calm;
            out.u[i] = u0 + u1;
            out.v[i] = v0 + v1;
            out.carry_u[i] = t.westerlies * high + if from_belt < h_edge { t.trades * u0.min(0.0) } else { 0.0 } + t.aloft * u1;
            out.carry_v[i] = v0 * (1.0 - polar) + t.aloft * v1;
            out.heat_u[i] = out.carry_u[i] + (t.aloft_heat - t.aloft) * u1;
            out.heat_v[i] = out.carry_v[i] + (t.aloft_heat - t.aloft) * v1;
            let lat = self.lat[y].to_degrees();
            let ridge = (-(((lat - shift[i % w]).abs() - self.cells.hadley_deg * 0.85) / (0.4 * self.cells.hadley_deg)).powi_det(2)).exp_det() as f32;
            let away = out.v[i] * lat.signum() as f32;
            out.sinks[i] = t.sink_dry * ridge * (1.0 - t.east_wet.min(1.0) * self.east[i]) - t.poleward * away / (2.0 + away.abs()) * smooth(5.0, 20.0, lat.abs() as f32);
        }
        out
    }

    // ------------------------------------------------------------------------------ currents

    /// `drag * (curl of the flow) + beta * v = curl of the wind's pull`, with no flow through
    /// coasts: solved for the stream function `psi`.
    fn currents(&self, s: &mut State, (warm_u, warm_v): &(Field, Field)) {
        let (w, h) = (self.w, self.h);
        let n = w * h;
        let mean = |f: fn(&Wind) -> &Field, i: usize| s.wind.iter().map(|m| f(m)[i]).sum::<f32>() / 12.0;
        let (mut pull_x, mut pull_y) = (vec![0.0f32; n], vec![0.0f32; n]);
        for i in 0..n {
            let (u, v) = (mean(|m| &m.u, i), mean(|m| &m.v, i));
            let k = 1.2 * 1.3e-3 * (u.hypot_det(v) + 3.0);
            (pull_x[i], pull_y[i]) = (k * u, k * v);
        }
        let mut b = Balance::new(w, h);
        for i in 0..n {
            let y = i / w;
            if self.land[i] {
                b.diag[i] = 1e-14; // far more than the couplings: psi stays 0 here
                continue;
            }
            let [we, ea, no, so] = self.around(i);
            let beta = ((self.spin[y.saturating_sub(1)] - self.spin[(y + 1).min(h - 1)]) / (2.0 * self.dy)).max(0.0);
            let [ew, n, so_] = self.mixing(y);
            b.west[i] = GYRE_DRAG * ew;
            b.east[i] = GYRE_DRAG * ew + beta / self.dx[y];
            b.north[i] = if y > 0 { GYRE_DRAG * n } else { 0.0 };
            b.south[i] = if y + 1 < h { GYRE_DRAG * so_ } else { 0.0 };
            b.diag[i] = b.west[i] + b.east[i] + b.north[i] + b.south[i] + 1e-19;
            let curl = (pull_y[ea] - pull_y[we]) / (2.0 * self.dx[y]) - (pull_x[no] - pull_x[so]) / (2.0 * self.dy);
            b.rhs[i] = -curl / (1025.0 * GYRE_DEPTH_M);
        }
        b.solve(&mut s.psi, &mut Stack::new(w, h), 12);
        for i in 0..n {
            let y = i / w;
            let [we, ea, no, so] = self.around(i);
            (s.sea_u[i], s.sea_v[i], s.well[i]) = (0.0, 0.0, 0.0);
            if self.land[i] {
                continue;
            }
            s.sea_u[i] = -(s.psi[no] - s.psi[so]) / (2.0 * self.dy) + warm_u[i];
            s.sea_v[i] = (s.psi[ea] - s.psi[we]) / (2.0 * self.dx[y]) + warm_v[i];
            // Off the coast: the surface moves to the right of the wind (north of the equator).
            let f = self.spin[y];
            let f = f.signum() * f.abs().max(2.5e-5);
            let (mx, my) = (pull_y[i] / (1025.0 * f), -pull_x[i] / (1025.0 * f));
            let mut off = 0.0;
            for (j, m) in [(we, mx), (ea, -mx), (no, -my), (so, my)] {
                if self.land[j] {
                    off += m.max(0.0);
                }
            }
            s.well[i] = off;
        }
        // On the equator the trades part the surface water and cold water comes up, most at the
        // end the wind comes from: there the warm layer has been blown away.
        let mut tongue = vec![0.0f32; n];
        for y in (0..h).filter(|&y| self.lat[y].to_degrees().abs() < 9.0) {
            let row = y * w;
            let strength = self.t.tongue * (-(self.lat[y].to_degrees() / 3.5).powi_det(2)).exp_det() as f32;
            let Some(coast) = (0..w).find(|&x| self.land[row + x]) else { continue };
            // Go around once from a coast, basin by basin.
            let mut from = 1;
            while from < w {
                let to = (from..w).find(|&k| self.land[row + (coast + k) % w]).unwrap_or(w);
                let wide = ((to - from) as f32 * self.dx[y] / 1.2e7).min(1.0);
                let wind = (from..to).map(|k| s.wind.iter().map(|m| m.u[row + (coast + k) % w]).sum::<f32>() / 12.0).sum::<f32>() / (to - from).max(1) as f32;
                for k in from..to {
                    let east = (k - from) as f32 / (to - from) as f32;
                    let upwind = if wind < 0.0 { east } else { 1.0 - east };
                    tongue[row + (coast + k) % w] = strength * wide * upwind * (wind.abs() / 4.0).min(1.5);
                }
                from = to + 1;
            }
        }
        // Spread over ~200 km of sea; m²/s of water, a tenth of which comes up here, times its heat.
        let reach = ((120_000.0 / self.dy).round() as usize).max(1);
        let spread = box_blur(&box_blur(&s.well, w, h, reach), w, h, reach);
        for i in 0..n {
            s.well[i] = if self.land[i] { 0.0 } else { self.t.upwelling * spread[i] * 4.1e6 / self.dy + tongue[i] };
        }
    }

    /// The warm layer on top of the sea: fed from below everywhere, emptied where water gets
    /// cold enough to sink. Its thickness evens out, and that slope is the flow (m/s east and
    /// north) that takes warm water to cold seas.
    fn conveyor(&self) -> (Field, Field) {
        let (w, h) = (self.w, self.h);
        let n = w * h;
        // How far warm water gets under a cold sky, m.
        let lambda = 1.0 / (1.5e6f32 * 1.5e6);
        let rise = self.t.convey * 1e-10;
        let mut b = Balance::new(w, h);
        for i in 0..n {
            let y = i / w;
            if self.land[i] {
                b.diag[i] = 0.01 * lambda;
                continue;
            }
            let [we, ea, no, so] = self.around(i);
            let [ew, n, s] = self.mixing(y);
            // The tiny cells next to the poles would drown everything else in rounding errors.
            let ew = ew.min(25.0 / (self.dy * self.dy));
            let open = |j: usize| if self.land[j] { 0.0 } else { 1.0 };
            b.west[i] = ew * open(we);
            b.east[i] = ew * open(ea);
            b.north[i] = if y > 0 { n * open(no) * self.barred[y].min(self.barred[y - 1]) } else { 0.0 };
            b.south[i] = if y + 1 < h { s * open(so) * self.barred[y].min(self.barred[y + 1]) } else { 0.0 };
            // For the same reason never less than f32 can tell from zero.
            let links = b.west[i] + b.east[i] + b.north[i] + b.south[i];
            b.diag[i] = links + (lambda * (self.cold[y] + 0.01)).max(4e-6 * links);
            b.rhs[i] = rise;
        }
        let mut thick = vec![0.0f32; n];
        b.solve(&mut thick, &mut Stack::new(w, h), 25);
        let (mut u, mut v) = (vec![0.0f32; n], vec![0.0f32; n]);
        for i in (0..n).filter(|&i| !self.land[i]) {
            let y = i / w;
            let [we, ea, no, so] = self.around(i);
            u[i] = 0.5 * self.dx[y] * (b.west[i] * (thick[we] - thick[i]) + b.east[i] * (thick[i] - thick[ea]));
            v[i] = 0.5 * self.dy * (b.south[i] * (thick[so] - thick[i]) + b.north[i] * (thick[i] - thick[no]));
        }
        (u, v)
    }

    // --------------------------------------------------------------------------------- water

    /// Moisture the air can hold over a place, mm.
    fn room_for_water(temp: f32) -> f32 {
        // Saturation vapour pressure relative to 27 °C, where a column holds ~66 mm.
        let sat = |t: f32| (17.27 * t / (t + 237.3)).exp_det();
        66.0 * sat(temp.max(-60.0)) / sat(27.0)
    }

    /// Rain and evaporation in one month, mm/day.
    fn water(&self, month: usize, s: &State, close: f32) -> (Field, Field, Field) {
        let (w, h, t) = (self.w, self.h, self.t);
        let n = w * h;
        let (temp, wind) = (&s.temp[month], &s.wind[month]);
        // Mixing evens out moisture as it does heat (`spread`): as much per degree on any planet.
        let size = self.radius / 6_371_000.0;
        // They live on the contrast between warm and cold per degree, wherever that is sharp.
        let reach = ((250_000.0 / self.dy).round() as usize).max(1);
        let even = box_blur(temp, w, h, reach);
        let contrast: Field = (0..n)
            .map(|i| {
                let y = i / w;
                let [we, ea, no, so] = self.around(i);
                let gx = (even[ea] - even[we]) / (2.0 * self.dx[y].max(self.dy * 0.3));
                let gy = (even[no] - even[so]) / (2.0 * self.dy);
                (gx.hypot_det(gy) * 111_000.0 * size / 0.7).min(2.0) * smooth(12.0, 28.0, self.lat[y].to_degrees().abs() as f32)
            })
            .collect();
        let reach = ((500_000.0 / self.dy).round() as usize).max(1);
        let storm = box_blur(&box_blur(&contrast, w, h, reach), w, h, reach);
        let zonal: Vec<f32> = temp.chunks_exact(w).map(|r| r.iter().sum::<f32>() / w as f32).collect();
        let sun: Vec<f32> = (0..h).map(|y| (0..STEPS).map(|k| self.sun[month * STEPS + k][y]).sum::<f32>() / STEPS as f32).collect();

        let mut hold = vec![0.0f32; n];
        let mut full = vec![0.0f32; n];
        let mut evap = vec![0.0f32; n];
        let mut b = Balance::new(w, h);
        let mut out = vec![0.0f32; n]; // leaving with the wind, 1/s
        for i in 0..n {
            let y = i / w;
            let ground = self.at_ground(i, temp[i]);
            hold[i] = Self::room_for_water(ground);
            full[i] = t.rain_full - t.storm_rain * storm[i] + wind.sinks[i] - t.warm_rain * ((temp[i] - zonal[y]) / 10.0).clamp(-1.0, 1.0);
            if self.land[i] {
                // Sun on the ground makes the air rise by itself.
                full[i] -= t.heat_rain * smooth(8.0, 28.0, ground);
                let warm = (17.27 * ground.max(-40.0) / (ground.max(-40.0) + 237.3)).exp_det() * 25_000.0 / (ground.max(-40.0) + 237.3).powi_det(2) * 0.1;
                let share = warm / (warm + 0.066);
                evap[i] = s.wet[month][i] * t.land_evap * (0.75 * sun[y] - 40.0).max(0.0) * share / EVAPORATE_W;
            } else {
                let ice = ((-temp[i] - 2.0) / 6.0).clamp(0.0, 1.0);
                let speed = wind.u[i].hypot_det(wind.v[i]);
                evap[i] = t.sea_evap * (1.0 - ice) * hold[i] / 66.0 * (speed + 4.0) / 10.0;
            }
            {
                // Air pushed up a slope cools and rains, air coming down dries (km of rise a day).
                let [we, ea, no, so] = self.around(i);
                let gx = (self.high[ea] - self.high[we]) / (2.0 * self.dx[y].max(self.dy * 0.3));
                let gy = (self.high[no] - self.high[so]) / (2.0 * self.dy);
                let rise = (wind.carry_u[i] * gx + wind.carry_v[i] * gy) * DAY_S;
                full[i] -= t.uphill * rise / (0.5 + rise.abs());
            }
            // Flow through the eastern and the southern side, both ways.
            let [_, ea, _, so] = self.around(i);
            let mix = |j: usize| 1e6 * size * size * (t.mix + t.mix_storm * 0.5 * (storm[i] + storm[j]));
            // Only the air above the higher of the two, and above the crests, gets across.
            let over = |from: usize, to: usize| {
                let climb = (self.high[to] - self.high[from]).max(0.0) + 0.5 * t.crests * (self.crest[from] + self.crest[to]);
                let Some(push) = self.push else { return (-climb / t.barrier).exp_det() };
                let way = if from / w == to / w { self.dx[y] } else { self.dy };
                (-climb / t.barrier - 0.5 * (push.wall[from] + push.wall[to]) * way).exp_det()
            };
            let k = mix(ea) / (self.dx[y] * self.dx[y]);
            let u = 0.5 * (wind.carry_u[i] + wind.carry_u[ea]) / self.dx[y];
            let (go, back) = ((k + u.max(0.0)) * over(i, ea), (k + (-u).max(0.0)) * over(ea, i));
            out[i] += go;
            b.west[ea] += go;
            out[ea] += back;
            b.east[i] += back;
            if y + 1 < h {
                let edge = self.cos_edge[y + 1];
                let k = mix(so) / (self.dy * self.dy);
                let v = 0.5 * (wind.carry_v[i] + wind.carry_v[so]) / self.dy;
                let (go, back) = ((k + (-v).max(0.0)) * over(i, so), (k + v.max(0.0)) * over(so, i));
                out[i] += go * edge / self.cos[y];
                b.north[so] += go * edge / self.cos[y + 1];
                out[so] += back * edge / self.cos[y + 1];
                b.south[i] += back * edge / self.cos[y];
            }
        }
        // Rain grows steeply with how full the air is: Newton steps between the sweeps.
        // The first round starts from a guess, the others from the round before.
        let mut water = s.air[month].clone();
        if water.is_empty() {
            water = hold.iter().map(|h| 0.3 * h).collect();
        }
        let mut stack = Stack::new(w, h);
        let rain = |i: usize, v: f32| v / t.rain_days * (t.rain_sharp * (v / hold[i] - full[i])).min(5.0).exp_det();
        for _ in 0..WATER_STEPS {
            let before = water.clone();
            for i in 0..n {
                let v = water[i].clamp(1e-4 * hold[i], 1.3 * hold[i]);
                let r = rain(i, v);
                let slope = r * (1.0 / v + t.rain_sharp / hold[i]);
                let (dry, fill) = if self.land[i] { (evap[i], 0.0) } else { (1.25 * evap[i], evap[i] / hold[i]) };
                b.diag[i] = out[i] + (slope + fill) / DAY_S;
                b.rhs[i] = (dry - r + slope * v) / DAY_S;
            }
            b.solve(&mut water, &mut stack, 1);
            let change = (0..n).map(|i| (water[i] - before[i]).abs() / hold[i]).fold(0.0, f32::max);
            if change < close {
                break;
            }
        }
        let mut fall = vec![0.0f32; n];
        for i in 0..n {
            let v = water[i].clamp(1e-4 * hold[i], 1.3 * hold[i]);
            if !self.land[i] {
                evap[i] *= (1.25 - v / hold[i]).max(0.0);
            }
            fall[i] = rain(i, v);
        }
        (fall, evap, water)
    }

    /// How wet the ground is: rain against what the sun could dry (Budyko 1974).
    fn wet_ground(&self, s: &mut State) {
        let n = self.w * self.h;
        for i in (0..n).filter(|&i| self.land[i]) {
            let year = s.rain.iter().map(|m| m[i]).sum::<f32>() / 12.0;
            for m in 0..12 {
                let could = (s.evap[m][i] / s.wet[m][i].max(0.02)).max(0.05);
                let soil = self.t.soil.min(1.0);
                let rain = soil * year + (1.0 - soil) * 0.5 * (s.rain[m][i] + s.rain[(m + 11) % 12][i]);
                let x = rain / could;
                s.wet[m][i] = (x / (1.0 + x * x).sqrt()).max(0.02);
            }
        }
    }

    fn finish(&self, planet: &PlanetParams, s: State) -> ClimateFields {
        let (w, h) = (self.w, self.h);
        let n = w * h;
        let months = |f: &dyn Fn(usize, usize) -> f32| -> Vec<[f32; 12]> { (0..n).map(|i| std::array::from_fn(|m| f(i, m))).collect() };
        let temp_c = months(&|i, m| self.at_ground(i, s.temp[m][i]) + planet.global_temp_offset_c as f32);
        let precip_mm = months(&|i, m| s.rain[m][i] * 30.4 * planet.global_precip_mult as f32);
        let koppen = (0..n).map(|i| if self.land[i] { Koppen::classify(&temp_c[i], &precip_mm[i], self.lat[i / w] >= 0.0) as u8 } else { 0 }).collect();
        ClimateFields {
            width: w as u32,
            height: h as u32,
            koppen: LatLonGrid::from_vec(w as u32, h as u32, koppen),
            wind_u: months(&|i, m| s.wind[m].u[i]),
            wind_v: months(&|i, m| s.wind[m].v[i]),
            temp_c,
            precip_mm,
            current_u: s.sea_u,
            current_v: s.sea_v,
            before_paint: None,
        }
    }
}

/// The grid at half the size, if it is a fine one.
struct Coarse {
    by: usize,
    w: usize,
    h: usize,
}

impl Coarse {
    fn new(w: usize, h: usize) -> Self {
        let mut by = 1;
        while w / by > 180 && (w / by).is_multiple_of(2) && (h / by).is_multiple_of(2) {
            by *= 2;
        }
        Self { by, w: w / by, h: h / by }
    }

    fn cos(&self, y: usize) -> f32 {
        ((y as f64 + 0.5) * PI / self.h as f64).sin_det() as f32
    }

    fn cos_edge(&self, y: usize) -> f32 {
        ((y as f64 * PI / self.h as f64).sin_det() as f32).max(0.0)
    }

    fn rows(&self, fine: &[f32]) -> Vec<f32> {
        fine.chunks_exact(self.by).map(|c| c.iter().sum::<f32>() / self.by as f32).collect()
    }

    fn down(&self, fine: &[f32]) -> Field {
        let mut out = vec![0.0; self.w * self.h];
        for (i, v) in fine.iter().enumerate() {
            let (x, y) = (i % (self.w * self.by), i / (self.w * self.by));
            out[y / self.by * self.w + x / self.by] += v;
        }
        let k = 1.0 / (self.by * self.by) as f32;
        out.iter_mut().for_each(|v| *v *= k);
        out
    }

    fn up(&self, coarse: &[f32]) -> Field {
        if self.by == 1 {
            return coarse.to_vec();
        }
        let (fw, fh) = (self.w * self.by, self.h * self.by);
        (0..fw * fh)
            .map(|i| {
                let at = |k: usize| (k as f32 + 0.5) / self.by as f32 - 0.5;
                let (x, y) = (at(i % fw), at(i / fw).clamp(0.0, (self.h - 1) as f32));
                let (x0, y0) = (x.floor(), y.floor().min(self.h.saturating_sub(2) as f32));
                let (tx, ty) = (x - x0, y - y0);
                let get = |dx: i32, dy: usize| coarse[(y0 as usize + dy).min(self.h - 1) * self.w + (x0 as i32 + dx).rem_euclid(self.w as i32) as usize];
                (get(0, 0) * (1.0 - tx) + get(1, 0) * tx) * (1.0 - ty) + (get(0, 1) * (1.0 - tx) + get(1, 1) * tx) * ty
            })
            .collect()
    }
}

fn smooth(a: f32, b: f32, x: f32) -> f32 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sea from pole to pole and all around the globe, on tiny and huge planets, hot ones too:
    /// nothing flows, and nothing is divided by zero. Then with a continent in the way.
    #[test]
    fn the_warm_layer_is_finite_on_any_planet() {
        for bar in [false, true] {
            for k in 0..60 {
                let planet = PlanetParams { solar_constant_rel: 1.2, radius_m: 1.0e6 + 1.9e5 * k as f64, axial_tilt_deg: if k % 2 == 0 { 23.0 } else { 60.0 }, ..Default::default() };
                let height = LatLonGrid::from_vec(256, 128, (0..256 * 128).map(|i| if bar && i % 256 < 20 { 100.0 } else { -4000.0 }).collect());
                let t = Tune::default();
                let m = Model::new(&planet, &ClimateInput { height_m: height, crest_m: None }, &t);
                let (u, v) = m.conveyor();
                let fastest = u.iter().chain(&v).fold(0.0f32, |a, b| if b.is_finite() { a.max(b.abs()) } else { f32::INFINITY });
                assert!(fastest < 3.0, "{fastest} m/s at {} km", planet.radius_m / 1000.0);
                // At about Earth's size.
                assert!(!bar || k != 28 || fastest > 1e-4, "it flows: {fastest}");
            }
        }
    }

    #[test]
    fn a_grid_of_one_row_is_fine() {
        // 720 x 4 becomes 180 x 1.
        let c = Coarse::new(720, 4);
        assert_eq!((c.by, c.w, c.h), (4, 180, 1));
        assert!(c.up(&[7.0; 180]).iter().all(|&v| v == 7.0));
        // And between two rows it goes evenly from one to the other.
        let c = Coarse::new(720, 8);
        let up = c.up(&[vec![0.0; 180], vec![1.0; 180]].concat());
        assert_eq!((up[0], up[720 * 7]), (0.0, 1.0));
        assert!((0..7).all(|y| up[720 * y] <= up[720 * (y + 1)]));
    }
}
