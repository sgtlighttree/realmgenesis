//! The land as an obstacle course: what each step over the realm grid costs, and where
//! natural borders lie.

use rg_geo::DetMath;
use crate::edits::nearest_on;
use crate::RealmsInput;
use glam::DVec3;
use rg_climate::Koppen;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm, par_map, smoothstep};
use std::collections::BTreeMap;

/// Points per side sampled in each cell for its land share and height.
const SUB: i32 = 4;
/// Discharge of the smallest river that can be a border, and of one that is a full one, m³/s.
const BORDER_RIVER: f64 = 150.0;
const GREAT_RIVER: f64 = 5000.0;
/// Extra hours for crossing a full-size river or a full mountain crest. A border settles on
/// such a line when the realms on either side reach it within this time of each other.
const CROSS_RIVER_H: f64 = 60.0;
const CROSS_CREST_H: f64 = 90.0;

/// Kinds of country, coarser than Köppen classes: what a people is used to.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Country {
    /// Rain forest and monsoon forest.
    Jungle,
    /// Savanna and steppe.
    Grass,
    Desert,
    #[default]
    Temperate,
    /// Boreal forest.
    Taiga,
    Tundra,
    Ice,
}

impl Country {
    pub const COUNT: usize = 7;

    fn of(koppen: u8) -> Country {
        use Koppen::*;
        match Koppen::from_u8(koppen) {
            Some(Af | Am) => Country::Jungle,
            Some(Aw | BSh | BSk) => Country::Grass,
            Some(BWh | BWk) => Country::Desert,
            Some(Dsc | Dsd | Dwc | Dwd | Dfc | Dfd | Csc | Cwc | Cfc) => Country::Taiga,
            Some(ET) => Country::Tundra,
            Some(EF) => Country::Ice,
            _ => Country::Temperate,
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Cell {
    /// Land for politics: at least a third land or lake, or a town stands there.
    pub is_land: bool,
    /// Mostly lake.
    pub is_lake: bool,
    pub land_km2: f64,
    /// Mean height of the land, m.
    pub height_m: f64,
    /// 0 = no border river, 1 = a great one.
    pub river: f64,
    /// 0 = no ridge, 1 = a full mountain crest.
    pub crest: f64,
    pub country: Country,
    pub people: f64,
    pub habitability: f64,
    /// Multiplies the travel cost here: smooth noise around 1, so that fronts don't show the
    /// grid's eight directions.
    pub wander: f64,
}

/// One step between neighbouring cells.
#[derive(Clone, Copy, Debug)]
pub struct Step {
    pub km: f32,
    /// Walking hours by slope alone (only meaningful between two land cells).
    pub walk_h: f32,
    /// Extra hours for the river or crest crossed.
    pub cross_h: f32,
    /// The river's part in `cross_h`.
    pub river_h: f32,
}

impl Step {
    /// Does it cross a river or crest that people would notice as a line?
    pub fn is_natural_border(&self) -> bool {
        self.cross_h >= 10.0
    }
}

pub struct Ground<'a> {
    pub grid: &'a Grid,
    pub cells: Vec<Cell>,
    /// Parallel to `grid.adj`, equal in both directions.
    pub steps: Vec<Step>,
    /// The border rivers in each cell that has any.
    river_lines: BTreeMap<u32, Vec<[DVec3; 2]>>,
    pub radius_km: f64,
    pub salt: u32,
}

impl<'a> Ground<'a> {
    pub fn new(input: &RealmsInput, grid: &'a Grid, seed: u64) -> Ground<'a> {
        assert_eq!(input.habitability.res, grid.res, "habitability must be on the grid of `people`");
        let salt = (seed ^ (seed >> 32)) as u32 ^ 0x4EA1_4500;
        let radius_km = input.radius_m / 1000.0;
        let sphere_km2 = 4.0 * std::f64::consts::PI * radius_km * radius_km;
        let (river, river_lines) = rivers(input, grid);
        let mut cells = par_map(grid.n, |a| {
            let d = grid.dir[a];
            let sample = grid.node_sample[a] as usize;
            let (mut land, mut lake, mut height) = (0.0, 0.0, 0.0);
            for p in points_in_cell(d, grid.spacing_rad()) {
                let h = input.height_m.sample(p) as f64;
                if h > 0.0 {
                    height += h;
                    if input.lake_depth_m.is_some_and(|l| l.nearest(p) > 0.0) { lake += 1.0 } else { land += 1.0 }
                }
            }
            let n = (SUB * SUB) as f64;
            Cell {
                is_land: (land + lake) / n > 0.35,
                is_lake: lake / n > 0.5,
                land_km2: grid.weight[a] as f64 * sphere_km2 * land / n,
                height_m: if land + lake > 0.0 { height / (land + lake) } else { 0.0 },
                river: river[a],
                country: Country::of(koppen_at(input, d)),
                people: input.people.data[sample] as f64,
                habitability: input.habitability.data[sample] as f64,
                wander: (2.2 * fbm(d, salt ^ 1, 14.0, 4, 0.6)).exp_det(),
                crest: 0.0,
            }
        });
        for t in input.towns {
            cells[grid.sample_node[t.id as usize] as usize].is_land = true;
        }
        let crest = par_map(grid.n, |a| if cells[a].is_land { crest(grid, &cells, a) } else { 0.0 });
        for (c, crest) in cells.iter_mut().zip(crest) {
            c.crest = crest;
        }
        let steps = par_map(grid.n, |a| grid.neighbors(a).iter().map(|&b| step(grid, &cells, a, b as usize, radius_km)).collect::<Vec<_>>());
        Ground { grid, cells, steps: steps.into_iter().flatten().collect(), river_lines, radius_km, salt }
    }

    /// `(neighbour, step to it)`.
    pub fn around(&self, a: usize) -> impl Iterator<Item = (usize, &Step)> {
        let range = self.grid.adj_start[a] as usize..self.grid.adj_start[a + 1] as usize;
        range.map(|e| (self.grid.adj[e] as usize, &self.steps[e]))
    }

    /// The step between two neighbours.
    pub fn step(&self, a: usize, b: usize) -> &Step {
        self.around(a).find(|s| s.0 == b).expect("neighbours").1
    }

    /// The closest point to `d` on a border river in or next to the cells `near`.
    pub fn river_near(&self, near: [usize; 2], d: DVec3) -> Option<DVec3> {
        // The two are neighbours, so each is in the other's list.
        let cells = near.iter().flat_map(|&a| self.grid.neighbors(a));
        let points = cells.filter_map(|a| self.river_lines.get(a)).flatten().map(|l| nearest_on(l[0], l[1], d));
        points.min_by(|p, q| p.distance(d).total_cmp(&q.distance(d)))
    }

    /// Luck tied to the place: about −2..2, and nearly the same one cell further on, so a town
    /// that shifts a little between terrain resolutions keeps its fortune.
    pub fn luck(&self, d: DVec3, stream: u32) -> f64 {
        (fbm(d, self.salt.wrapping_mul(31).wrapping_add(stream), 9.0, 2, 0.5) / 0.22).clamp(-2.0, 2.0)
    }

    /// Average with the neighbours `passes` times.
    pub fn smooth(&self, value: impl Fn(&Cell) -> f64, passes: usize) -> Vec<f64> {
        let mut v: Vec<f64> = self.cells.iter().map(value).collect();
        for _ in 0..passes {
            v = par_map(v.len(), |a| {
                let around = self.grid.neighbors(a);
                0.5 * v[a] + 0.5 * around.iter().map(|&b| v[b as usize]).sum::<f64>() / around.len() as f64
            });
        }
        v
    }
}

/// `SUB` × `SUB` points spread over the cell around `d`.
fn points_in_cell(d: DVec3, spacing_rad: f64) -> impl Iterator<Item = DVec3> {
    let (east, north) = tangents(d);
    (0..SUB * SUB).map(move |k| {
        let t = |k: i32| ((k as f64 + 0.5) / SUB as f64 - 0.5) * spacing_rad;
        (d + east * t(k % SUB) + north * t(k / SUB)).normalize()
    })
}

fn tangents(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::Z.cross(d).normalize_or(DVec3::X);
    (east, d.cross(east))
}

fn koppen_at(input: &RealmsInput, d: DVec3) -> u8 {
    let k = input.koppen;
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    let x = ((lon / std::f64::consts::TAU + 0.5) * k.width as f64) as u32 % k.width;
    let y = (((0.5 - lat / std::f64::consts::PI) * k.height as f64) as u32).min(k.height - 1);
    k.data[k.index(x, y)]
}

/// Border strength 0..1 of the largest river in each cell, and the stretches in each cell.
fn rivers(input: &RealmsInput, grid: &Grid) -> (Vec<f64>, BTreeMap<u32, Vec<[DVec3; 2]>>) {
    let mut strength = vec![0.0f64; grid.n];
    let mut lines = BTreeMap::<u32, Vec<[DVec3; 2]>>::new();
    for r in input.rivers.iter().filter(|r| r.discharge_m3s as f64 >= BORDER_RIVER) {
        let t = (r.discharge_m3s as f64 / BORDER_RIVER).ln_det() / (GREAT_RIVER / BORDER_RIVER).ln_det();
        // Small steps, so that a river leaves no gap in its chain of cells.
        let steps = (8.0 * r.from.distance(r.to) / grid.spacing_rad()).ceil().max(1.0) as usize;
        for k in 0..=steps {
            let a = grid.nearest_node(r.from.lerp(r.to, k as f64 / steps as f64).normalize());
            strength[a] = strength[a].max(0.35 + 0.65 * t.min(1.0));
            let here = lines.entry(a as u32).or_default();
            if here.last() != Some(&[r.from, r.to]) {
                here.push([r.from, r.to]);
            }
        }
    }
    (strength, lines)
}

/// How much cell `a` is a crest: the land falls away on two opposite sides.
fn crest(grid: &Grid, cells: &[Cell], a: usize) -> f64 {
    let d = grid.dir[a];
    let (east, north) = tangents(d);
    let mut best = 0.0f64;
    for k in 0..4 {
        let angle = k as f64 * std::f64::consts::FRAC_PI_4;
        let to = (east * angle.cos_det() + north * angle.sin_det()) * (2.5 * grid.spacing_rad());
        let drop = |p: DVec3| cells[a].height_m - cells[grid.nearest_node(p.normalize())].height_m;
        best = best.max(drop(d + to).min(drop(d - to)));
    }
    smoothstep(250.0, 1100.0, best)
}

fn step(grid: &Grid, cells: &[Cell], a: usize, b: usize, radius_km: f64) -> Step {
    // Lower node first, so both directions round to the same number.
    let (a, b) = (a.min(b), a.max(b));
    let (p, q) = (&cells[a], &cells[b]);
    let km = (grid.dir[a] - grid.dir[b]).length() * radius_km;
    // A diagonal step can slip between two cells of a line that also runs diagonally. Those
    // two are then exactly the common neighbours of `a` and `b`.
    let common: Vec<usize> = grid.neighbors(a).iter().filter(|x| grid.neighbors(b).contains(x)).map(|&x| x as usize).collect();
    let line = |v: &dyn Fn(&Cell) -> f64| {
        let onto = 0.5 * (v(p) - v(q)).abs();
        let across = if let [x, y] = common[..] { v(&cells[x]).min(v(&cells[y])) - v(p).max(v(q)) } else { 0.0 };
        onto.max(across)
    };
    let (river, crest) = (line(&|c| c.river), line(&|c| c.crest));
    // Walking by Tobler's hiking function (Tobler 1993), 6·exp(−3.5·|slope + 0.05|) km/h, mean
    // of both directions. As in `rg-settle`, the slope between cell means is trebled for the
    // ups and downs it hides.
    let slope = 3.0 * (p.height_m - q.height_m).abs() / (km * 1000.0);
    let hours = |s: f64| km / (6.0 * (-3.5 * (s + 0.05).abs()).exp_det());
    Step {
        km: km as f32,
        // Rowing over a lake or walking round it.
        walk_h: (0.5 * (hours(slope) + hours(-slope)) * if p.is_lake || q.is_lake { 1.6 } else { 1.0 }) as f32,
        cross_h: (river * CROSS_RIVER_H + crest * CROSS_CREST_H) as f32,
        river_h: (river * CROSS_RIVER_H) as f32,
    }
}
