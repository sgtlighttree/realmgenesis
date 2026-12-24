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

use crate::circulation::{Cells, band_wind};
use crate::ebm::{HEAT_CAPACITY_OCEAN, solve_zonal_ebm};
use crate::geography::{box_blur, land_mask};
use crate::grid::LatLonGrid;
use crate::insolation::{SOLAR_CONSTANT, daily_mean_insolation, declination, month_mid_day};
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
    /// Heat capacity of land with its air, and of the sea's top layer, J/m²/K.
    pub land_store: f32,
    pub sea_store: f32,
    /// Outgoing radiation at 0 °C and per °C, W/m².
    pub glow: f32,
    pub glow_per_k: f32,
    /// Share of sunlight reflected at the equator, more at the poles, more by snow and ice.
    pub shine: f32,
    pub shine_pole: f32,
    pub shine_ice: f32,
    /// Extra share reflected by bare dry ground.
    pub shine_desert: f32,
    /// How much of the evaporation cools land, and shade per mm/day of rain, W/m².
    pub sweat: f32,
    pub shade: f32,
    /// Land's head start in absorbing sunlight, W/m².
    pub land_warm: f32,
    /// Cooling with height, °C/km, and how much less when it is freezing.
    pub lapse: f32,
    pub lapse_cold: f32,
    /// Cold water welling up at coasts.
    pub upwelling: f32,
    // Wind.
    /// Share of the tilt the wind belts follow through the year.
    pub follow: f32,
    /// Pressure per °C of warmth, hPa.
    pub warm_low: f32,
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
    /// How much sinking air in the dry belts raises it.
    pub sink_dry: f32,
    /// Mixing of moist and dry air, m²/s times 1e6: everywhere, and by storms.
    pub mix: f32,
    pub mix_storm: f32,
    /// Height that lets 1/e of the moisture over a mountain, km.
    pub barrier: f32,
    /// Share of the year's rain (not the month's) that wets the ground.
    pub soil: f32,
}

impl Default for Tune {
    fn default() -> Self {
        Self {
            spread: 0.40,
            air_heat: 3.0e6,
            sea_heat: 1.0e8,
            land_store: 1.3e7,
            sea_store: 1.6e8,
            glow: 205.0,
            glow_per_k: 2.0,
            shine: 0.275,
            shine_pole: 0.10,
            shine_ice: 0.25,
            shine_desert: 0.04,
            sweat: 0.4,
            shade: 2.0,
            land_warm: 15.0,
            lapse: 5.5,
            lapse_cold: 1.5,
            upwelling: 1.0,
            follow: 0.30,
            warm_low: 0.7,
            drag: 2.5,
            westerlies: 1.4,
            trades: 1.0,
            overturn: 0.7,
            sea_evap: 9.0,
            land_evap: 0.6,
            rain_days: 9.0,
            rain_sharp: 8.0,
            rain_full: 0.68,
            storm_rain: 0.10,
            heat_rain: 0.10,
            sink_dry: 0.05,
            mix: 0.3,
            mix_storm: 1.2,
            barrier: 2.0,
            soil: 0.4,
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
            ("land_store", &mut self.land_store),
            ("sea_store", &mut self.sea_store),
            ("glow", &mut self.glow),
            ("glow_per_k", &mut self.glow_per_k),
            ("shine", &mut self.shine),
            ("shine_pole", &mut self.shine_pole),
            ("shine_ice", &mut self.shine_ice),
            ("shine_desert", &mut self.shine_desert),
            ("sweat", &mut self.sweat),
            ("shade", &mut self.shade),
            ("land_warm", &mut self.land_warm),
            ("lapse", &mut self.lapse),
            ("lapse_cold", &mut self.lapse_cold),
            ("upwelling", &mut self.upwelling),
            ("follow", &mut self.follow),
            ("warm_low", &mut self.warm_low),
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
            ("sink_dry", &mut self.sink_dry),
            ("mix", &mut self.mix),
            ("mix_storm", &mut self.mix_storm),
            ("barrier", &mut self.barrier),
            ("soil", &mut self.soil),
        ]
    }
}

/// How often heat, wind, currents and water take turns.
const ROUNDS: usize = 3;
/// Years the heat runs in the first round and in the others; steps a month.
const YEARS: [usize; ROUNDS] = [6, 3, 3];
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
    let m = Model::new(planet, input, tune);
    let mut s = State::new(&m);
    for (round, years) in YEARS.into_iter().enumerate() {
        m.heat(&mut s, years);
        let wind = by_month(|month| m.wind(month, &s.temp[month]));
        s.wind = wind;
        if round + 1 < ROUNDS {
            m.currents(&mut s);
        }
        let water = by_month(|month| m.water(month, &s));
        (s.rain, s.evap) = water.into_iter().unzip();
        m.wet_ground(&mut s);
    }
    m.finish(planet, s)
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
        let wind = by_month(|month| m.wind(month, &zero));
        Self {
            now: (0..n).map(|i| m.start[i / m.w]).collect(),
            temp: vec![zero.clone(); 12],
            wind,
            rain: vec![vec![2.5; n]; 12],
            evap: vec![vec![1.5; n]; 12],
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
    w: usize,
    h: usize,
    cells: Cells,
    tilt: f64,
    land: Vec<bool>,
    /// Height of land, km.
    high: Field,
    lat: Vec<f64>,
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
    radius: f32,
}

impl<'a> Model<'a> {
    fn new(planet: &PlanetParams, input: &ClimateInput, t: &'a Tune) -> Self {
        let (w, h) = (input.height_m.width as usize, input.height_m.height as usize);
        assert!(w >= 8 && h >= 4, "climate grid too small");
        let land = land_mask(&input.height_m);
        let high = input.height_m.data.iter().map(|&e| (e / 1000.0).max(0.0)).collect();
        let lat: Vec<f64> = (0..h).map(|y| PI / 2.0 - (y as f64 + 0.5) * PI / h as f64).collect();
        let radius = planet.radius_m as f32;
        let cos: Vec<f32> = lat.iter().map(|l| l.cos() as f32).collect();
        let omega = 2.0 * PI / (planet.rotation_hours.abs().max(0.5) * 3600.0);
        let tilt = planet.axial_tilt_deg.to_radians();
        let zonal = solve_zonal_ebm(planet, HEAT_CAPACITY_OCEAN);
        let sun = (0..12 * STEPS)
            .map(|s| {
                let decl = declination((s as f64 + 0.5) * 365.0 / (12 * STEPS) as f64, tilt);
                lat.iter().map(|&l| daily_mean_insolation(l, decl, SOLAR_CONSTANT * planet.solar_constant_rel) as f32).collect()
            })
            .collect();
        Self {
            t,
            w,
            h,
            cells: Cells::new(planet),
            tilt,
            land,
            high,
            dx: cos.iter().map(|c| radius * c * (2.0 * PI / w as f64) as f32).collect(),
            dy: radius * (PI / h as f64) as f32,
            cos_edge: (0..=h).map(|y| ((PI / 2.0 - y as f64 * PI / h as f64).cos() as f32).max(0.0)).collect(),
            cos,
            spin: lat.iter().map(|l| (2.0 * omega * l.sin()) as f32).collect(),
            start: lat.iter().map(|&l| zonal.at(l, 11) as f32).collect(),
            lat,
            sun,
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
        let sin2: Vec<f32> = (0..h).map(|y| 1.0 - c.cos(y).powi(2)).collect();
        let well = c.down(&s.well);
        let (sea_u, sea_v) = (c.down(&s.sea_u), c.down(&s.sea_v));
        let dt = 365.0 * DAY_S / (12 * STEPS) as f32;
        let mut now = c.down(&s.now);
        // What moves the heat, and what a month's rain does to it.
        let mut moved = by_month(|m| {
            let mut b = Balance::new(w, h);
            let (u, v) = (c.down(&s.wind[m].carry_u), c.down(&s.wind[m].carry_v));
            for i in 0..w * h {
                let y = i / w;
                let k = t.spread * self.radius * self.radius;
                let u = t.air_heat * u[i] + t.sea_heat * sea_u[i];
                let v = t.air_heat * v[i] + t.sea_heat * sea_v[i];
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
            (b, c.down(&dry), c.down(&sweat), c.down(&shade))
        });
        let mut stack = Stack::new(w, h);
        let mut means = vec![vec![0.0f32; w * h]; 12];
        for year in 0..years {
            for step in 0..12 * STEPS {
                let m = step / STEPS;
                let (b, dry, sweat, shade) = &mut moved[m];
                for i in 0..w * h {
                    let y = i / w;
                    let here = now[i];
                    let ice = ((-here - 3.0) / 12.0).clamp(0.0, 1.0);
                    let sea = 1.0 - share[i];
                    let shine = t.shine + t.shine_pole * sin2[y] + t.shine_ice * ice + t.shine_desert * dry[i];
                    // Ice keeps the sea's warmth in.
                    let sea_store = t.sea_store + (1.5 * t.land_store - t.sea_store) * ice;
                    let store = (share[i] * t.land_store + sea * sea_store) / dt;
                    let gain = sun[step][y] * (1.0 - shine) - t.glow - t.shade * shade[i] + share[i] * t.land_warm
                        - t.sweat * EVAPORATE_W * sweat[i]
                        + well[i] * (start[y] - 8.0);
                    b.diag[i] = b.west[i] + b.east[i] + b.north[i] + b.south[i] + t.glow_per_k + well[i] + store;
                    b.rhs[i] = gain + store * here;
                }
                b.solve(&mut now, &mut stack, 1);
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
        sea_level - self.high[i] * (self.t.lapse - self.t.lapse_cold * (-sea_level / 20.0).clamp(0.0, 1.0))
    }

    // ---------------------------------------------------------------------------------- wind

    fn wind(&self, month: usize, temp: &[f32]) -> Wind {
        let (w, h, t) = (self.w, self.h, self.t);
        // The belts follow the sun a month late.
        let shift = t.follow as f64 * declination(month_mid_day(month) - 30.0, self.tilt).to_degrees();
        // Warmer than the rest of its latitude: low pressure.
        let mut warm = temp.to_vec();
        for row in warm.chunks_exact_mut(w) {
            let mean = row.iter().sum::<f32>() / w as f32;
            row.iter_mut().for_each(|v| *v -= mean);
        }
        let reach = ((300_000.0 / self.dy).round() as usize).max(1);
        let warm = box_blur(&box_blur(&warm, w, h, reach), w, h, reach);
        let drag = t.drag * 1e-5;
        let mut out = Wind { u: vec![0.0; w * h], v: vec![0.0; w * h], carry_u: vec![0.0; w * h], carry_v: vec![0.0; w * h] };
        for i in 0..w * h {
            let y = i / w;
            let [we, ea, no, so] = self.around(i);
            let (u0, v0) = band_wind(self.lat[y].to_degrees(), shift, &self.cells);
            let (u0, v0) = (u0 as f32, v0 as f32 * t.overturn);
            let push = t.warm_low * 100.0 / 1.2; // Pa over the density of air
            let dx = self.dx[y].max(self.dy * 0.2);
            let gx = push * (warm[ea] - warm[we]) / (2.0 * dx);
            let gy = push * (warm[no] - warm[so]) / (2.0 * self.dy);
            let f = self.spin[y];
            let k = 1.0 / (drag * drag + f * f);
            let (mut u1, mut v1) = (k * (drag * gx + f * gy), k * (drag * gy - f * gx));
            let calm = 12.0 / (12.0 + u1.hypot(v1));
            u1 *= calm;
            v1 *= calm;
            out.u[i] = u0 + u1;
            out.v[i] = v0 + v1;
            out.carry_u[i] = u0 * if u0 > 0.0 { t.westerlies } else { t.trades } + u1;
            out.carry_v[i] = v0 + v1;
        }
        out
    }

    // ------------------------------------------------------------------------------ currents

    /// `drag * (curl of the flow) + beta * v = curl of the wind's pull`, with no flow through
    /// coasts: solved for the stream function `psi`.
    fn currents(&self, s: &mut State) {
        let (w, h) = (self.w, self.h);
        let n = w * h;
        let mean = |f: fn(&Wind) -> &Field, i: usize| s.wind.iter().map(|m| f(m)[i]).sum::<f32>() / 12.0;
        let (mut pull_x, mut pull_y) = (vec![0.0f32; n], vec![0.0f32; n]);
        for i in 0..n {
            let (u, v) = (mean(|m| &m.u, i), mean(|m| &m.v, i));
            let k = 1.2 * 1.3e-3 * (u.hypot(v) + 3.0);
            (pull_x[i], pull_y[i]) = (k * u, k * v);
        }
        let mut b = Balance::new(w, h);
        for i in 0..n {
            let y = i / w;
            if self.land[i] {
                b.diag[i] = 1.0;
                continue;
            }
            let [we, ea, no, so] = self.around(i);
            let beta = ((self.spin[y.saturating_sub(1)] - self.spin[(y + 1).min(h - 1)]) / (2.0 * self.dy)).max(0.0);
            let [ew, n, so_] = self.mixing(y);
            b.west[i] = GYRE_DRAG * ew;
            b.east[i] = GYRE_DRAG * ew + beta / self.dx[y];
            b.north[i] = if y > 0 { GYRE_DRAG * n } else { 0.0 };
            b.south[i] = if y + 1 < h { GYRE_DRAG * so_ } else { 0.0 };
            b.diag[i] = b.west[i] + b.east[i] + b.north[i] + b.south[i] + 1e-14;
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
            s.sea_u[i] = -(s.psi[no] - s.psi[so]) / (2.0 * self.dy);
            s.sea_v[i] = (s.psi[ea] - s.psi[we]) / (2.0 * self.dx[y]);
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
        // Spread over ~200 km of sea; m²/s of water, a tenth of which comes up here, times its heat.
        let reach = ((120_000.0 / self.dy).round() as usize).max(1);
        let spread = box_blur(&box_blur(&s.well, w, h, reach), w, h, reach);
        for i in 0..n {
            s.well[i] = if self.land[i] { 0.0 } else { self.t.upwelling * spread[i] * 4.1e6 / self.dy };
        }
    }

    // --------------------------------------------------------------------------------- water

    /// Moisture the air can hold over a place, mm.
    fn room_for_water(temp: f32) -> f32 {
        // Saturation vapour pressure relative to 27 °C, where a column holds ~66 mm.
        let sat = |t: f32| (17.27 * t / (t + 237.3)).exp();
        66.0 * sat(temp.max(-60.0)) / sat(27.0)
    }

    /// Rain and evaporation in one month, mm/day.
    fn water(&self, month: usize, s: &State) -> (Field, Field) {
        let (w, h, t) = (self.w, self.h, self.t);
        let n = w * h;
        let (temp, wind) = (&s.temp[month], &s.wind[month]);
        // Storms live on the contrast between warm and cold latitudes.
        let zonal: Vec<f32> = temp.chunks_exact(w).map(|r| r.iter().sum::<f32>() / w as f32).collect();
        let reach = (h / 36).max(1);
        let storm: Vec<f32> = (0..h)
            .map(|y| {
                let (a, b) = (y.saturating_sub(reach), (y + reach).min(h - 1));
                let per_deg = (zonal[a] - zonal[b]).abs() * h as f32 / 180.0 / (b - a) as f32;
                (per_deg / 0.7).min(1.6) * smooth(12.0, 28.0, self.lat[y].to_degrees().abs() as f32)
            })
            .collect();
        let shift = t.follow as f64 * declination(month_mid_day(month) - 30.0, self.tilt).to_degrees();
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
            let lat = self.lat[y].to_degrees();
            let sinking = (-(((lat - shift).abs() - self.cells.hadley_deg * 0.85) / (0.4 * self.cells.hadley_deg)).powi(2)).exp() as f32;
            full[i] = t.rain_full - t.storm_rain * storm[y] + t.sink_dry * sinking;
            if self.land[i] {
                // Sun on the ground makes the air rise by itself.
                full[i] -= t.heat_rain * smooth(8.0, 28.0, ground);
                let warm = (17.27 * ground.max(-40.0) / (ground.max(-40.0) + 237.3)).exp() * 25_000.0 / (ground.max(-40.0) + 237.3).powi(2) * 0.1;
                let share = warm / (warm + 0.066);
                evap[i] = s.wet[month][i] * t.land_evap * (0.75 * sun[y] - 40.0).max(0.0) * share / EVAPORATE_W;
            } else {
                let ice = ((-temp[i] - 2.0) / 6.0).clamp(0.0, 1.0);
                let speed = wind.u[i].hypot(wind.v[i]);
                evap[i] = t.sea_evap * (1.0 - ice) * hold[i] / 66.0 * (speed + 4.0) / 10.0;
            }
            // Flow through the eastern and the southern side, both ways.
            let [_, ea, _, so] = self.around(i);
            let mix = |y: usize| 1e6 * (t.mix + t.mix_storm * storm[y]);
            // Only the air above the higher of the two gets across.
            let over = |from: usize, to: usize| (-(self.high[to] - self.high[from]).max(0.0) / t.barrier).exp();
            let k = mix(y) / (self.dx[y] * self.dx[y]);
            let u = 0.5 * (wind.carry_u[i] + wind.carry_u[ea]) / self.dx[y];
            let (go, back) = ((k + u.max(0.0)) * over(i, ea), (k + (-u).max(0.0)) * over(ea, i));
            out[i] += go;
            b.west[ea] += go;
            out[ea] += back;
            b.east[i] += back;
            if y + 1 < h {
                let edge = self.cos_edge[y + 1];
                let k = 0.5 * (mix(y) + mix(y + 1)) / (self.dy * self.dy);
                let v = 0.5 * (wind.carry_v[i] + wind.carry_v[so]) / self.dy;
                let (go, back) = ((k + (-v).max(0.0)) * over(i, so), (k + v.max(0.0)) * over(so, i));
                out[i] += go * edge / self.cos[y];
                b.north[so] += go * edge / self.cos[y + 1];
                out[so] += back * edge / self.cos[y + 1];
                b.south[i] += back * edge / self.cos[y];
            }
        }
        // Rain grows steeply with how full the air is: Newton steps between the sweeps.
        let mut water: Field = hold.iter().map(|h| 0.6 * h).collect();
        let mut stack = Stack::new(w, h);
        let rain = |i: usize, v: f32| v / t.rain_days * (t.rain_sharp * (v / hold[i] - full[i])).min(5.0).exp();
        for _ in 0..10 {
            for i in 0..n {
                let v = water[i].clamp(1e-4 * hold[i], 1.3 * hold[i]);
                let r = rain(i, v);
                let slope = r * (1.0 / v + t.rain_sharp / hold[i]);
                let (dry, fill) = if self.land[i] { (evap[i], 0.0) } else { (1.25 * evap[i], evap[i] / hold[i]) };
                b.diag[i] = out[i] + (slope + fill) / DAY_S;
                b.rhs[i] = (dry - r + slope * v) / DAY_S;
            }
            b.solve(&mut water, &mut stack, 1);
        }
        for i in 0..n {
            let v = water[i].clamp(1e-4 * hold[i], 1.3 * hold[i]);
            if !self.land[i] {
                evap[i] *= (1.25 - v / hold[i]).max(0.0);
            }
            water[i] = rain(i, v);
        }
        (water, evap)
    }

    /// How wet the ground is: rain against what the sun could dry (Budyko 1974).
    fn wet_ground(&self, s: &mut State) {
        let n = self.w * self.h;
        for i in (0..n).filter(|&i| self.land[i]) {
            let year = s.rain.iter().map(|m| m[i]).sum::<f32>() / 12.0;
            for m in 0..12 {
                let could = (s.evap[m][i] / s.wet[m][i].max(0.02)).max(0.05);
                let rain = self.t.soil * year + (1.0 - self.t.soil) * 0.5 * (s.rain[m][i] + s.rain[(m + 11) % 12][i]);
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
        ((y as f64 + 0.5) * PI / self.h as f64).sin() as f32
    }

    fn cos_edge(&self, y: usize) -> f32 {
        ((y as f64 * PI / self.h as f64).sin() as f32).max(0.0)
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
                let (x0, y0) = (x.floor(), y.floor().min((self.h - 2) as f32));
                let (tx, ty) = (x - x0, y - y0);
                let get = |dx: i32, dy: usize| coarse[(y0 as usize + dy) * self.w + (x0 as i32 + dx).rem_euclid(self.w as i32) as usize];
                (get(0, 0) * (1.0 - tx) + get(1, 0) * tx) * (1.0 - ty) + (get(0, 1) * (1.0 - tx) + get(1, 1) * tx) * ty
            })
            .collect()
    }
}

fn smooth(a: f32, b: f32, x: f32) -> f32 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}
