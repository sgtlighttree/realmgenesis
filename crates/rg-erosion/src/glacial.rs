//! Glaciers: where ice forms, where it flows, and how it cuts.
//!
//! The core of `docs/design/peaks-and-glacial.md`: plain arrays in, plain arrays out, no grid and no
//! climate types. Cutting is meant for grids fine enough to hold a valley glacier (the 150–300 m
//! regional bakes, `rg_regional::ice`), not for the planet's 10–31 km cells.
//!
//! 1. **Snow line** ([`equilibrium_line_m`]). Glaciers gain and lose the same amount of ice where
//!    summer temperature `T` and yearly precipitation `P` satisfy `P = 957 + 264.1·T` (Ohmura &
//!    Boettcher 2018, 104 glaciers). Solving for the height where that happens gives the
//!    equilibrium line altitude, ELA.
//! 2. **Ice flow** ([`ice_flux`]). Above the ELA part of the rain becomes ice, below it melts
//!    (Hergarten 2021, eq. 23). The ice runs down the river tree we already have, and melts only
//!    where the glacier is, not over whole cells.
//! 3. **Trough** ([`IceShape`], [`widen`]). A glacier fills a wide trough, not a line: its width
//!    grows with ice flux to the power 0.3, and every cell under it is cut like its middle.
//! 4. **Cutting** ([`cut`]). `E = Kg·Aᵢᵐ·S + Km·(A − Aᵢ)ᵐ·S` (Hergarten 2021, eq. 25 with n = 1),
//!    the river law with ice flux `Aᵢ` and its own erodibility, plus meltwater under the ice. It
//!    is solved with the same implicit pass up the tree as rivers (Braun & Willett 2013).
//!
//! `S` is the slope of the **ice surface**, not of the ground. That one change is what makes
//! glacial land: the ground may be dug below the point downstream of it (lake basins), and below
//! the sea (fjords), as long as the ice above still slopes outwards.
//!
//! Fluxes are "catchment-size equivalents" in m²: the area whose whole rain would make that flux.
//! So `Aᵢ ≤ A` and the erodibilities of ice and rivers have the same unit.

use rg_geo::DetMath;
use rg_tectonics::util::par_map;
/// Height at which a glacier would neither grow nor shrink, m.
///
/// `ground_m` is the height the climate values belong to (a cell's mean height). `summer_c`: mean
/// of the three warmest months ([`warmest_quarter`]). `rain_mm`: yearly precipitation.
/// `lapse_c_per_km`: how fast it gets colder upwards. `cooling_c`: how much colder than today the
/// climate is meant to be (0 = now).
///
/// The relation was measured between about −2 and +8 °C; warmer than that it is held at +8 °C, so
/// extreme rain can't bring glaciers into the lowlands. Below −2 °C it is extended down to no rain
/// at all (−3.6 °C), which puts the line in deserts too low: on Earth such places have none.
pub fn equilibrium_line_m(ground_m: f64, summer_c: f64, rain_mm: f64, lapse_c_per_km: f64, cooling_c: f64) -> f64 {
    let at_line_c = ((rain_mm.max(0.0) - 957.0) / 264.1).min(8.0);
    ground_m + (summer_c - cooling_c - at_line_c) / lapse_c_per_km * 1000.0
}

/// Mean of the three warmest consecutive months (December and January are neighbours).
pub fn warmest_quarter(months: &[f32; 12]) -> f64 {
    (0..12).map(|i| (0..3).map(|k| months[(i + k) % 12] as f64).sum::<f64>() / 3.0).fold(f64::MIN, f64::max)
}

/// Share of the rain that becomes ice (Hergarten 2021, eq. 23): 0 at the ELA, 1 from `full_m`
/// above it, and negative below it, where ice melts. Not limited downwards: a warm valley can melt
/// far more ice in a year than it gets rain.
pub fn ice_share(surface_m: f64, ela_m: f64, full_m: f64) -> f64 {
    ((surface_m - ela_m) / full_m).min(1.0)
}

/// What [`ice_flux`] reads, per node.
pub struct Snowfall<'a> {
    pub receiver: &'a [u32],
    /// Outlets first, every node after its receiver (`Network::stack`); outlets are their own
    /// receivers.
    pub order: &'a [u32],
    /// Distance to the receiver, m.
    pub length_m: &'a [f64],
    pub cell_m2: &'a [f64],
    /// Rain relative to the mean, the same weights as in the rivers' drainage area.
    pub rain: &'a [f64],
    /// [`ice_share`] of the rain: what the cell gains or melts.
    pub share: &'a [f64],
    /// How much faster ice melts below the snow line than it gathers above it, for the same height
    /// difference (Prasicek et al. 2018 use 1.5).
    pub melt_ratio: f64,
}

/// Ice flux at every node, m², summed down the river tree.
///
/// Snow falls on the whole cell, but only the glacier itself melts: a strip as wide as the ice.
/// Melting the whole cell would end glaciers sooner on a coarse grid than on a fine one, because a
/// cell 11 km wide holds a glacier 1.5 km wide. With width ~ flux^p the loss along a link,
/// dF/dx = −melt·width(F), has an exact solution, so the length of the links doesn't matter either.
pub fn ice_flux(s: &Snowfall, shape: &IceShape) -> Vec<f64> {
    let mut flux = vec![0.0f64; s.receiver.len()];
    for &i in s.order.iter().rev() {
        let i = i as usize;
        if s.share[i] >= 0.0 {
            flux[i] += s.cell_m2[i] * s.rain[i] * s.share[i];
        } else if flux[i] > 0.0 {
            let q = 1.0 - shape.width_power;
            let melt = -s.share[i] * s.melt_ratio * s.rain[i];
            let left = flux[i].powf_det(q) - q * melt * s.length_m[i] * shape.width_m(1.0);
            flux[i] = left.max(0.0).powf_det(1.0 / q);
        }
        let r = s.receiver[i] as usize;
        if r != i {
            flux[r] += flux[i];
        }
    }
    flux
}

/// Size of a glacier with a given ice flux.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IceShape {
    /// Width, m, of a glacier with a flux of 1 km²; it grows with flux^`width_power`.
    pub width_1km2_m: f64,
    pub width_power: f64,
    /// Thickness as a share of the width.
    pub thickness: f64,
}

impl Default for IceShape {
    fn default() -> Self {
        // Hergarten 2021 draws w = Aᵢ^0.3 in units of 50 m cells (50 m · (10⁶/2500)^0.3 = 302 m) and
        // thickness 0.25·w. That gives a trough 1.2 km wide and 300 m deep for 100 km² of ice.
        Self { width_1km2_m: 302.0, width_power: 0.3, thickness: 0.25 }
    }
}

impl IceShape {
    pub fn width_m(&self, flux_m2: f64) -> f64 {
        self.width_1km2_m * (flux_m2 / 1.0e6).powf_det(self.width_power)
    }

    pub fn thickness_m(&self, flux_m2: f64) -> f64 {
        self.thickness * self.width_m(flux_m2)
    }
}

/// Glaciers over the whole width of their troughs, from [`widen`].
pub struct Troughs {
    pub flux_m2: Vec<f64>,
    pub thickness_m: Vec<f64>,
}

/// Give every cell under a glacier the flux of the glacier's middle line (Hergarten 2021, section
/// 3), so the whole trough floor is cut, not a line one cell wide.
///
/// From each node with ice, the nodes draining to it are visited for as long as they lie within half
/// a glacier's width; the largest flux that reaches a node wins. `donors(i)` lists the nodes whose
/// receiver is `i`; `apart_m(a, b)` is the distance between two nodes.
///
/// `own_share` keeps cells at the side a little slower than the middle, or parallel streams would
/// run down a flat floor: the result is `own^share · middle^(1 − share)`. Hergarten calls 0.25 safe.
///
/// The ice thins towards the sides like a parabola. Its surface is about level across, so the
/// ground under it becomes one: the U of real troughs.
pub fn widen<'a>(water_m2: &[f64], ice_m2: &[f64], shape: &IceShape, own_share: f64, donors: impl Fn(usize) -> &'a [u32], apart_m: impl Fn(usize, usize) -> f64) -> Troughs {
    let mut middle = ice_m2.to_vec();
    let mut thickness_m: Vec<f64> = ice_m2.iter().map(|&f| if f > 0.0 { shape.thickness_m(f) } else { 0.0 }).collect();
    let mut todo = Vec::new();
    for c in (0..ice_m2.len()).filter(|&c| ice_m2[c] > 0.0) {
        let (reach, thickest) = (shape.width_m(ice_m2[c]) / 2.0, shape.thickness_m(ice_m2[c]));
        todo.push(c);
        while let Some(i) = todo.pop() {
            for &d in donors(i) {
                let d = d as usize;
                let out = apart_m(c, d) / reach;
                if d != c && out <= 1.0 {
                    middle[d] = middle[d].max(ice_m2[c]);
                    thickness_m[d] = thickness_m[d].max(thickest * (1.0 - out * out));
                    todo.push(d);
                }
            }
        }
    }
    let flux_m2 = (0..ice_m2.len())
        .map(|i| if middle[i] > ice_m2[i] { water_m2[i].max(1.0).powf_det(own_share) * middle[i].powf_det(1.0 - own_share) } else { ice_m2[i] })
        .collect();
    Troughs { flux_m2, thickness_m }
}

/// How strongly ice and water cut.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CutLaw {
    /// Erodibility under ice relative to the rivers' K, and that of meltwater below the ice.
    pub ice: f64,
    pub melt: f64,
    /// Exponent of the flux, the same for ice and rivers. (With ice sliding and w ~ flux^0.3 theory
    /// gives 0.47 for ice; rivers have 0.45.)
    pub m: f64,
    /// Densities of ice and sea water: ice stops cutting where the sea lifts it off the ground.
    pub ice_density: f64,
    pub sea_density: f64,
}

impl Default for CutLaw {
    fn default() -> Self {
        Self { ice: 2.0, melt: 1.0, m: 0.45, ice_density: 917.0, sea_density: 1028.0 }
    }
}

/// The land and its rivers, as [`cut`] reads them.
pub struct Valleys<'a> {
    pub receiver: &'a [u32],
    /// Outlets first, every node after its receiver.
    pub order: &'a [u32],
    /// Distance to the receiver, m (anything at outlets).
    pub length_m: &'a [f64],
    /// Water flux and erodibility K of rivers, per node.
    pub water_m2: &'a [f64],
    pub k: &'a [f64],
    /// Rock uplift, m/yr.
    pub uplift: &'a [f64],
    /// Outlets that are sea: their surface is `sea_m`, whatever lies on the sea floor.
    pub sea: &'a [bool],
    pub sea_m: f64,
}

/// One implicit step of `dt_yr` years: rivers where there is no ice, ice and meltwater where there
/// is. Changes `bed_m` in place; outlets stay as they are. `ice_m2` is the flux that cuts (after
/// [`widen`]), `thickness_m` the ice standing on each node.
///
/// Never cuts where the ice surface doesn't fall towards the receiver, nor deeper than the depth at
/// which the ice would float, and never raises ground except by uplift.
pub fn cut(v: &Valleys, bed_m: &mut [f64], ice_m2: &[f64], thickness_m: &[f64], law: &CutLaw, dt_yr: f64) {
    cut_at(v, bed_m, &pace(v, ice_m2, law, dt_yr), thickness_m, law, dt_yr);
}

/// How strongly each node cuts in a step of `dt_yr` years (speed times time over length). It takes
/// most of the time of [`cut`] and stays the same for as long as the ice does.
pub fn pace(v: &Valleys, ice_m2: &[f64], law: &CutLaw, dt_yr: f64) -> Vec<f64> {
    par_map(ice_m2.len(), |i| {
        let ice = ice_m2[i].max(0.0);
        let speed = if ice > 0.0 {
            v.k[i] * (law.ice * ice.powf_det(law.m) + law.melt * (v.water_m2[i] - ice).max(0.0).powf_det(law.m))
        } else {
            v.k[i] * v.water_m2[i].powf_det(law.m)
        };
        speed * dt_yr / v.length_m[i]
    })
}

/// [`cut`] with what [`pace`] found.
pub fn cut_at(v: &Valleys, bed_m: &mut [f64], pace: &[f64], thickness_m: &[f64], law: &CutLaw, dt_yr: f64) {
    let float_share = law.ice_density / law.sea_density;
    for &i in v.order {
        let i = i as usize;
        let r = v.receiver[i] as usize;
        if r == i {
            continue;
        }
        let f = pace[i];
        // The receiver was solved first, so this uses its new height: stable at any time step.
        let below = if v.sea[r] { v.sea_m } else { bed_m[r] + thickness_m[r] };
        let risen = bed_m[i] + v.uplift[i] * dt_yr;
        let surface = risen + thickness_m[i];
        if surface <= below {
            bed_m[i] = risen;
            continue;
        }
        let mut new = (surface + f * below) / (1.0 + f) - thickness_m[i];
        if thickness_m[i] > 0.0 {
            // In the sea's reach the ice floats off before it can dig deeper.
            new = new.max((v.sea_m - float_share * thickness_m[i]).min(risen));
        }
        bed_m[i] = new;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A single valley of `n` cells with side slopes feeding every cell (Hack's law, A = x^(1/0.6)
    /// measured from the divide). Node 0 is the outlet.
    struct Line {
        receiver: Vec<u32>,
        order: Vec<u32>,
        length: Vec<f64>,
        own: Vec<f64>,
        water: Vec<f64>,
        flat: Vec<f64>,
        k: Vec<f64>,
        sea: Vec<bool>,
    }

    fn line(n: usize, dx: f64, k: f64) -> Line {
        let area = |i: usize| ((n - i) as f64 * dx).powf_det(1.0 / 0.6);
        let water: Vec<f64> = (0..n).map(area).collect();
        Line {
            receiver: (0..n as u32).map(|i| i.saturating_sub(1)).collect(),
            order: (0..n as u32).collect(),
            length: vec![dx; n],
            own: (0..n).map(|i| water[i] - water.get(i + 1).copied().unwrap_or(0.0)).collect(),
            water,
            flat: vec![0.0; n],
            k: vec![k; n],
            sea: (0..n).map(|i| i == 0).collect(),
        }
    }

    impl Line {
        fn valleys<'a>(&'a self, uplift: &'a [f64]) -> Valleys<'a> {
            Valleys { receiver: &self.receiver, order: &self.order, length_m: &self.length, water_m2: &self.water, k: &self.k, uplift, sea: &self.sea, sea_m: 0.0 }
        }

        /// Run to steady state with thin ice, following the ELA as the land changes.
        fn settle(&self, uplift: f64, ela: f64, full: f64, law: &CutLaw, steps: usize, dt: f64) -> (Vec<f64>, Vec<f64>) {
            let n = self.receiver.len();
            let u = vec![uplift; n];
            let v = self.valleys(&u);
            let mut bed = vec![0.0; n];
            let mut ice = vec![0.0; n];
            let rain = vec![1.0; n];
            for _ in 0..steps {
                let share: Vec<f64> = bed.iter().map(|&h| ice_share(h, ela, full)).collect();
                let s = Snowfall { receiver: &self.receiver, order: &self.order, length_m: &self.length, cell_m2: &self.own, rain: &rain, share: &share, melt_ratio: 1.5 };
                ice = ice_flux(&s, &IceShape::default());
                cut(&v, &mut bed, &ice, &self.flat, law, dt);
            }
            (bed, ice)
        }
    }

    const K: f64 = 1.0e-5;
    const U: f64 = 1.0e-3;

    #[test]
    fn snow_line_follows_ohmura() {
        // 957 + 264.1 T: at 2000 mm the line sits at +3.95 °C.
        let z = equilibrium_line_m(1000.0, 16.0, 2000.0, 6.5, 0.0);
        let t = 16.0 - (z - 1000.0) * 6.5e-3;
        assert!((957.0 + 264.1 * t - 2000.0).abs() < 1e-6);
        // 6.5 °C colder: 1000 m lower. Wetter: lower.
        assert!((z - equilibrium_line_m(1000.0, 16.0, 2000.0, 6.5, 6.5) - 1000.0).abs() < 1e-6);
        assert!(equilibrium_line_m(1000.0, 16.0, 3000.0, 6.5, 0.0) < z);
        let mut months = [0.0f32; 12];
        (months[11], months[0], months[1]) = (9.0, 12.0, 9.0);
        assert_eq!(warmest_quarter(&months), 10.0);
    }

    #[test]
    fn ice_adds_up_and_never_goes_negative() {
        // Two branches (3 → 1, 4 → 2) that meet at 0. Branch 2 is far too warm for its ice.
        let s = Snowfall { receiver: &[0, 0, 0, 1, 2], order: &[0, 1, 2, 3, 4], length_m: &[1.0e3; 5], cell_m2: &[1.0e6; 5], rain: &[1.0, 1.0, 1.0, 2.0, 1.0], share: &[0.0, 1.0, -9.0, 0.5, 1.0], melt_ratio: 1.5 };
        assert_eq!(ice_flux(&s, &IceShape::default()), [2.0e6, 2.0e6, 0.0, 1.0e6, 1.0e6]);
    }

    /// A glacier must end at the same place whether the valley has cells of 200 m or 10 km.
    #[test]
    fn a_glacier_is_as_long_on_any_grid() {
        let end_m = |dx: f64| {
            let n = (200_000.0 / dx) as usize;
            let receiver: Vec<u32> = (0..n as u32).map(|i| i.saturating_sub(1)).collect();
            let order: Vec<u32> = (0..n as u32).collect();
            // Snow on the last 40 km (cells 5 km wide side to side), melting below.
            let share: Vec<f64> = (0..n).map(|i| if i as f64 * dx >= 160_000.0 { 0.8 } else { -1.0 }).collect();
            let s = Snowfall { receiver: &receiver, order: &order, length_m: &vec![dx; n], cell_m2: &vec![dx * 5_000.0; n], rain: &vec![1.0; n], share: &share, melt_ratio: 1.5 };
            ice_flux(&s, &IceShape::default()).iter().position(|&f| f > 0.0).unwrap() as f64 * dx
        };
        let (fine, coarse) = (end_m(200.0), end_m(10_000.0));
        assert!((20_000.0..150_000.0).contains(&fine), "{fine}");
        assert!((fine - coarse).abs() <= 10_000.0, "{fine} m against {coarse} m from the sea");
    }

    /// All of the rain turns to ice, thin ice: the profile must be the analytic one,
    /// H = U/(K·ice) · χ with χ = Σ L/Aᵐ (Hergarten 2021, sections 3 and 4).
    #[test]
    fn full_ice_matches_the_analytic_profile() {
        let l = line(200, 500.0, K);
        let law = CutLaw::default();
        let (bed, ice) = l.settle(U, -1.0e6, 1.0, &law, 400, 1.0e6);
        let mut chi = 0.0;
        for i in 1..200 {
            assert!((ice[i] / l.water[i] - 1.0).abs() < 1e-9);
            chi += l.length[i] / l.water[i].powf_det(law.m);
            let exact = U / (K * law.ice) * chi;
            assert!((bed[i] / exact - 1.0).abs() < 1e-6, "node {i}: {} against {exact}", bed[i]);
        }
    }

    /// Hergarten 2021, figure 8, upper dashed lines: with ice twice as erosive as rivers and
    /// meltwater equal to rivers, the χ-profile has slope 1 (in units of U/K) in the ice-free
    /// valley, ½ under full ice, and is never above the river profile. (Mass balance: ELA at 8,
    /// all ice at 10 of a river profile 16 high.)
    #[test]
    fn valley_with_a_glacier_matches_hergarten() {
        let l = line(400, 250.0, K);
        let river_law = CutLaw::default();
        let (river, none) = l.settle(U, 1.0e6, 500.0, &river_law, 400, 1.0e6);
        assert!(none.iter().all(|&i| i == 0.0));
        let top = river[399];
        let (bed, ice) = l.settle(U, top * 8.0 / 16.0, top * 2.0 / 16.0, &river_law, 60_000, 2.0e3);
        assert!(ice[399] > 0.0 && ice[1] == 0.0, "a glacier that ends in the valley");
        assert!(bed[399] < river[399]);
        let slope = |i: usize| (bed[i] - bed[i - 1]) / (l.length[i] / l.water[i].powf_det(river_law.m)) / (U / K);
        for i in 1..400 {
            assert!(bed[i] <= river[i] * (1.0 + 1e-6), "above the river profile at {i}");
            if ice[i] == 0.0 {
                assert!((slope(i) - 1.0).abs() < 0.02, "ice-free slope {} at {i}", slope(i));
            }
        }
        // Near the top nearly all water is ice: Aᵢ/A within a few % of 1, so slope is ½ (the
        // little meltwater left only makes it lower).
        assert!(ice[399] / l.water[399] > 0.9, "{}", ice[399] / l.water[399]);
        assert!((0.38..0.53).contains(&slope(399)), "slope under ice {}", slope(399));
    }

    /// The buzzsaw: when uplift doubles, a river range doubles in height, but one with glaciers
    /// grows much less above its snow line (Prasicek et al. 2018).
    #[test]
    fn glaciers_hold_mountains_down() {
        let l = line(400, 250.0, K);
        let law = CutLaw { ice: 8.0, ..CutLaw::default() };
        let height = |u: f64, ela: f64| l.settle(u, ela, 500.0, &law, 30_000, 2.0e3).0[399];
        let rivers = height(2.0 * U, 1.0e6) / height(U, 1.0e6);
        assert!((rivers - 2.0).abs() < 0.01, "rivers alone: {rivers}");
        let (low, high) = (height(U, 1500.0), height(2.0 * U, 1500.0));
        assert!(high / low < 1.75, "with glaciers: {low} to {high}");
    }

    /// Thick ice that reaches the sea digs below it, deepest inland of the mouth, never deeper than
    /// it can float; and rivers alone never do.
    #[test]
    fn ice_digs_a_fjord_and_rivers_do_not() {
        let l = line(300, 250.0, 5.0e-6);
        let still = vec![0.0; 300];
        let v = l.valleys(&still);
        let shape = IceShape::default();
        let law = CutLaw::default();
        let start: Vec<f64> = (0..300).map(|i| i as f64 * 6.0).collect();
        let run = |ice: Vec<f64>| {
            let thick: Vec<f64> = ice.iter().map(|&a| if a > 0.0 { shape.thickness_m(a) } else { 0.0 }).collect();
            let mut bed = start.clone();
            for _ in 0..100 {
                cut(&v, &mut bed, &ice, &thick, &law, 1.0e4);
            }
            (bed, thick)
        };
        let (river, _) = run(vec![0.0; 300]);
        assert!(river.iter().all(|&h| h >= 0.0));
        let (bed, thick) = run(l.water.clone());
        let below = (1..300).filter(|&i| bed[i] < 0.0).count();
        assert!(below > 20, "{below} cells below the sea");
        for i in 1..300 {
            assert!(bed[i] >= -0.8921 * thick[i], "deeper than floating ice at {i}");
        }
    }

    /// Long and short time steps reach the same steady state, so a step is stable however long it is.
    #[test]
    fn time_steps_do_not_matter_at_steady_state() {
        let l = line(100, 1000.0, K);
        let law = CutLaw::default();
        let (a, _) = l.settle(U, -1.0e6, 1.0, &law, 60, 1.0e8);
        let (b, _) = l.settle(U, -1.0e6, 1.0, &law, 6000, 1.0e5);
        for i in 1..100 {
            assert!((a[i] / b[i] - 1.0).abs() < 1e-6);
        }
    }

    /// Cells beside the middle line of a glacier get nearly its flux; those outside its width keep
    /// their own.
    #[test]
    fn a_glacier_fills_its_width() {
        // A straight valley along x, cells of 100 m; each row drains sideways to y = 0.
        let (nx, ny) = (30usize, 21usize);
        let at = |x: usize, y: usize| x * ny + y;
        let mut receiver = vec![0u32; nx * ny];
        let mut donors: Vec<Vec<u32>> = vec![Vec::new(); nx * ny];
        for x in 0..nx {
            for y in 0..ny {
                let r = if y > 0 { at(x, y - 1) } else { at(x.saturating_sub(1), 0) };
                receiver[at(x, y)] = r as u32;
                if r != at(x, y) {
                    donors[r].push(at(x, y) as u32);
                }
            }
        }
        let mut order = vec![0u32];
        let mut k = 0;
        while k < order.len() {
            order.extend(&donors[order[k] as usize]);
            k += 1;
        }
        // Ice from far upstream enters at the head.
        let n = nx * ny;
        let mut cell = vec![1.0e4; n];
        cell[at(nx - 1, 0)] = 2.0e8;
        let ice = ice_flux(&Snowfall { receiver: &receiver, order: &order, length_m: &vec![100.0; n], cell_m2: &cell, rain: &vec![1.0; n], share: &vec![1.0; n], melt_ratio: 1.5 }, &IceShape::default());
        let shape = IceShape::default();
        let apart = |a: usize, b: usize| (((a / ny).abs_diff(b / ny).pow(2) + (a % ny).abs_diff(b % ny).pow(2)) as f64).sqrt() * 100.0;
        let troughs = widen(&ice, &ice, &shape, 0.25, |i| &donors[i][..], apart);
        let (wide, thick) = (troughs.flux_m2, troughs.thickness_m);
        let half = (shape.width_m(ice[at(10, 0)]) / 200.0) as usize;
        assert!(half > 3 && half + 2 < ny, "{half} cells");
        for y in 1..=half {
            assert!(wide[at(10, y)] > 20.0 * ice[at(10, y)], "cell {y} lies under the glacier");
        }
        assert_eq!(wide[at(10, half + 2)], ice[at(10, half + 2)]);
        // Thickest in the middle, thin at the sides.
        assert!((1..=half).all(|y| thick[at(10, y)] < thick[at(10, y - 1)]));
        assert!(thick[at(10, half / 2)] > 0.6 * thick[at(10, 0)] && thick[at(10, half)] < 0.5 * thick[at(10, 0)]);
        // The middle itself takes the slightly larger flux from half a width further down.
        assert!((wide[at(10, 0)] / ice[at(10, 0)] - 1.0).abs() < 0.02);
    }
}
