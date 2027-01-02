//! Lifts landmasses off and sets them down elsewhere (`docs/design/move-land.md`), before the
//! shelves are made and before anything erodes.
//!
//! [`Steps::plan`] works out, for each node of a grid, where its ground comes from. The crust and the
//! rough heights here, and the uplift history in `rg_erosion::moved`, follow the same plan.

use crate::by_hand::ByHand;
use crate::by_hand::landmass::{Way, pieces};
use crate::crust::{Crust, edge_distance};
use crate::grid::Grid;
use crate::plates::{BoundaryNode, Kind, PlateModel};
use crate::relief::Composed;
use crate::util::{par_map, smoothstep};
use glam::DVec3;
use rg_geo::{CubeFace, CubeField};

/// Ground set down at a node: the nodes it is read from, and what each of them counts.
#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub node: u32,
    /// 1 = all of it comes from there; less where two landmasses overlap, and out at sea.
    pub share: f32,
    /// How much larger things became.
    pub grown: f32,
    pub from: [(u32, f32); 4],
}

impl Source {
    /// A value there, read from `old`.
    pub fn read(&self, old: &(impl Fn(usize) -> f64 + ?Sized)) -> f64 {
        self.from.iter().filter(|f| f.1 > 0.0).map(|&(a, part)| old(a as usize) * part as f64).sum()
    }

    /// The node most of it comes from.
    pub fn most(&self) -> usize {
        self.from.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or(0, |f| f.0 as usize)
    }
}

/// One move.
#[derive(Clone, Debug, Default)]
pub struct Step {
    /// Where moved land lies now. Only read from land that moved.
    pub land: Vec<Source>,
    /// The sea around it: its shelf and its trench come along.
    pub sea: Vec<Source>,
    /// Where it lay, and the sea around that: how much of the ground is sea floor made anew.
    pub bare: Vec<(u32, f32)>,
}

/// Every move on a world.
#[derive(Clone, Debug, Default)]
pub struct Steps {
    pub steps: Vec<Step>,
    /// Land after the last one.
    pub land: Vec<bool>,
    /// The moves that weren't made, by number.
    pub refused: Vec<(u32, Refused)>,
}

/// Why a move isn't in the world.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refused {
    /// There is no land (any more) where it takes it from.
    NoLand,
    /// The land comes from a map the author brought.
    FromMap,
    /// It would come down on such a map.
    OntoMap,
}

/// The shelf, slope and trench of a coast: this far out they come along whole, and further out they
/// fade into the sea floor that is there.
const COAST_M: [f64; 2] = [200e3, 500e3];
/// The same for the sea floor made anew. It reaches further out, because the foot of a continent does.
const BARE_M: [f64; 2] = [400e3, 900e3];

/// How much something counts that is `near` away, where something else is `other` away.
fn against(near: f64, other: f64) -> f64 {
    let (a, b) = (near.max(1.0), other.max(1.0));
    b * b / (a * a + b * b)
}

impl Steps {
    /// Without a move on this world: None. `land` as nature made it; `map`: how much each node belongs
    /// to an imported map.
    pub fn plan(grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, land: Vec<bool>, map: Option<&[f32]>) -> Option<Self> {
        by_hand.moves(seed).next()?;
        let mut out = Self { land, ..Self::default() };
        for (id, m) in by_hand.moves(seed) {
            let inside = m.land.open();
            // Whole landmasses only, so no coast is ever cut.
            let (piece, km2) = pieces(grid, &out.land, radius_m);
            let mut held = vec![0.0; km2.len()];
            let globe = 4.0 * std::f64::consts::PI * (radius_m / 1000.0) * (radius_m / 1000.0);
            for a in (0..grid.n).filter(|&a| out.land[a] && inside.holds(grid.dir[a])) {
                held[piece[a] as usize] += grid.weight[a] as f64 * globe;
            }
            let ours: Vec<bool> = (0..grid.n).map(|a| out.land[a] && held[piece[a] as usize] > 0.5 * km2[piece[a] as usize]).collect();
            match step(grid, radius_m, &Way::of(m), &out.land, &ours, map) {
                Ok(step) => {
                    (0..grid.n).filter(|&a| ours[a]).for_each(|a| out.land[a] = false);
                    step.land.iter().for_each(|s| out.land[s.node as usize] = true);
                    out.steps.push(step);
                }
                Err(why) => out.refused.push((id, why)),
            }
        }
        Some(out)
    }

    /// Nodes whose sea floor has to be made anew, most of it.
    fn bare(&self, n: usize) -> Vec<bool> {
        let mut out = vec![false; n];
        self.steps.iter().flat_map(|s| &s.bare).filter(|b| b.1 > 0.5).for_each(|b| out[b.0 as usize] = true);
        out
    }

    /// 1 on land that a move touched and in the sea near to it: it gets the climate of the new place.
    pub fn touched(&self, grid: &Grid, radius_m: f64) -> Vec<f32> {
        let (piece, km2) = pieces(grid, &self.land, radius_m);
        let mut new = vec![false; km2.len()];
        self.steps.iter().flat_map(|s| &s.land).for_each(|s| new[piece[s.node as usize] as usize] = true);
        new[0] = false;
        let land: Vec<u32> = (0..grid.n as u32).filter(|&a| self.land[a as usize]).collect();
        let near = grid.nearest_source(&land, std::f32::consts::PI);
        (0..grid.n).map(|a| if near.src[a] != u32::MAX && new[piece[near.src[a] as usize] as usize] { 1.0 } else { 0.0 }).collect()
    }
}

/// The nodes around a place and what each counts (bilinear).
fn corners(grid: &Grid, d: DVec3) -> [(u32, f32); 4] {
    let (face, u, v) = CubeFace::from_dir(d);
    let r = grid.res as f64;
    let (x, y) = (((u + 1.0) * 0.5 * r).clamp(0.0, r), ((v + 1.0) * 0.5 * r).clamp(0.0, r));
    let (i, j) = ((x.floor() as usize).min(grid.res as usize - 1), (y.floor() as usize).min(grid.res as usize - 1));
    let (fx, fy) = ((x - i as f64) as f32, (y - j as f64) as f32);
    let edge = grid.res as usize + 1;
    let node = |i: usize, j: usize| grid.sample_node[face as usize * edge * edge + j * edge + i];
    [(node(i, j), (1.0 - fx) * (1.0 - fy)), (node(i + 1, j), fx * (1.0 - fy)), (node(i, j + 1), (1.0 - fx) * fy), (node(i + 1, j + 1), fx * fy)]
}

fn step(grid: &Grid, radius_m: f64, way: &Way, land: &[bool], ours: &[bool], map: Option<&[f32]>) -> Result<Step, Refused> {
    if !ours.contains(&true) {
        return Err(Refused::NoLand);
    }
    let on_map = |a: usize| map.is_some_and(|m| m[a] > 0.0);
    if (0..grid.n).any(|a| ours[a] && on_map(a)) {
        return Err(Refused::FromMap);
    }
    let others: Vec<bool> = (0..grid.n).map(|a| land[a] && !ours[a]).collect();
    // Metres from the coast, positive inside.
    let to_us = edge_distance(grid, ours, radius_m);
    let to_others = edge_distance(grid, &others, radius_m);

    /// What a node becomes.
    #[derive(Clone)]
    enum Now {
        Land(Source),
        Sea(Source),
    }
    let now: Vec<Option<Now>> = par_map(grid.n, |a| {
        let d = grid.dir[a];
        let from = corners(grid, way.back(d));
        let grown = way.grown(d);
        let whole = Source { node: a as u32, share: 1.0, grown: grown as f32, from };
        let own = whole.read(&|a| to_us[a] as f64) * grown;
        let other = to_others[a] as f64;
        if own > 0.0 {
            // Only from land that moves: the sea beside it has no mountains and no history.
            let from = from.map(|(a, part)| (a, if ours[a as usize] { part } else { 0.0 }));
            let sum: f32 = from.iter().map(|f| f.1).sum();
            if sum > 0.0 {
                let share = if other > 0.0 { own * own / (own * own + other * other) } else { 1.0 };
                return Some(Now::Land(Source { share: share as f32, from: from.map(|(a, part)| (a, part / sum)), ..whole }));
            }
        }
        if other > 0.0 {
            return None;
        }
        // The sea there belonged to whichever land was nearer, and so does the sea here.
        let was_other = -whole.read(&|a| to_others[a] as f64) * grown;
        let share = (1.0 - smoothstep(COAST_M[0], COAST_M[1], -own)) * against(-own, -other) * against(-own, was_other);
        (share > 0.01).then_some(Now::Sea(Source { share: share as f32, ..whole }))
    });
    let bare = par_map(grid.n, |a| match (ours[a], others[a]) {
        (true, _) => 1.0,
        (_, true) => 0.0,
        _ => ((1.0 - smoothstep(BARE_M[0], BARE_M[1], -to_us[a] as f64)) * against(-to_us[a] as f64, -to_others[a] as f64)) as f32,
    });
    let mut out = Step { bare: bare.iter().enumerate().filter(|b| *b.1 > 0.01).map(|(a, &b)| (a as u32, b)).collect(), ..Step::default() };
    for now in now.into_iter().flatten() {
        match now {
            Now::Land(s) => out.land.push(s),
            Now::Sea(s) => out.sea.push(s),
        }
    }
    if out.land.iter().any(|s| on_map(s.node as usize)) {
        return Err(Refused::OntoMap);
    }
    Ok(out)
}

/// What the plates left on each node, for maps and rocks. (The plates themselves stay where they are,
/// and so does the `PlateModel`: erosion works out the crust's history from it, before the moves.)
pub(crate) struct Marks {
    pub plate_of: Vec<u16>,
    pub boundary: Vec<u8>,
    pub margin: Vec<u8>,
    pub convergence: Vec<f32>,
}

impl Marks {
    pub fn of(pm: &PlateModel) -> Self {
        Self { plate_of: pm.plate_of.clone(), boundary: pm.boundary.clone(), margin: pm.margin.clone(), convergence: pm.convergence.clone() }
    }
}

/// The fields `relief::finish` builds the surface from.
pub(crate) struct Ground<'a> {
    pub crust: &'a mut Crust,
    pub composed: &'a mut Composed,
    pub marks: &'a mut Marks,
    /// Heights over the sea level, m, before shelves and slopes.
    pub height_m: &'a mut Vec<f32>,
}

impl Steps {
    /// Moves the ground. `floor`: the sea floor with these pieces of crust gone (the crust, and the
    /// heights with the sea level taken off).
    pub(crate) fn apply(&self, grid: &Grid, radius_m: f64, floor: &(Composed, Vec<f32>), on: Ground) {
        let Ground { crust, composed, marks, height_m } = on;
        for step in &self.steps {
            // Everything is read from the ground as it was before this move.
            let blend = |old: Vec<f32>, bare: Option<&dyn Fn(usize) -> f32>| -> Vec<f32> {
                let mut new = old.clone();
                if let Some(bare) = bare {
                    step.bare.iter().for_each(|&(a, share)| new[a as usize] += (bare(a as usize) - old[a as usize]) * share);
                }
                for s in step.land.iter().chain(&step.sea) {
                    let to = &mut new[s.node as usize];
                    *to += (s.read(&|a| old[a] as f64) as f32 - *to) * s.share;
                }
                new
            };
            for k in 0..3 {
                let new = blend(composed.parts.iter().map(|p| p[k]).collect(), Some(&|a| floor.0.parts[a][k]));
                composed.parts.iter_mut().zip(new).for_each(|(p, v)| p[k] = v);
            }
            // The deep sea floor is that of the new place. Seas on the continent itself stay shallow.
            let basin = composed.basin.clone();
            step.bare.iter().for_each(|&(a, share)| {
                let a = a as usize;
                composed.basin[a] += (floor.0.basin[a] - composed.basin[a]) * share;
            });
            for s in step.land.iter().chain(&step.sea) {
                let to = &mut composed.basin[s.node as usize];
                let on_crust = s.read(&|a| crust.cont[a] as u8 as f64) as f32 * s.share;
                *to += (s.read(&|a| basin[a] as f64) as f32 - *to) * on_crust;
            }
            composed.margin_w = blend(std::mem::take(&mut composed.margin_w), None);
            crust.activity = blend(std::mem::take(&mut crust.activity), None);
            *height_m = blend(std::mem::take(height_m), Some(&|a| floor.1[a]));

            // What a place is, not how much: from the nearest node.
            let cont = crust.cont.clone();
            let Marks { plate_of, boundary, margin, convergence } = Marks { plate_of: marks.plate_of.clone(), boundary: marks.boundary.clone(), margin: marks.margin.clone(), convergence: marks.convergence.clone() };
            for &(a, _) in step.bare.iter().filter(|b| b.1 > 0.5) {
                let a = a as usize;
                crust.cont[a] = false;
                marks.margin[a] = 0;
                marks.convergence[a] = 0.0;
                if marks.boundary[a] == crate::boundary_class::CONVERGENT {
                    marks.boundary[a] = crate::boundary_class::NONE;
                }
            }
            for s in step.land.iter().chain(&step.sea).filter(|s| s.share > 0.5) {
                let (to, from) = (s.node as usize, s.most());
                crust.cont[to] = cont[from];
                (marks.plate_of[to], marks.boundary[to]) = (plate_of[from], boundary[from]);
                (marks.margin[to], marks.convergence[to]) = (margin[from], convergence[from]);
            }
        }
        for (h, &land) in height_m.iter_mut().zip(&self.land) {
            if land != (*h > 0.0) {
                *h = if land { 1.0 } else { -1.0 };
            }
        }
        crust.land.clone_from(&self.land);
        crust.edge_m = edge_distance(grid, &crust.cont, radius_m);
    }

    /// The crust with the moved land gone, and the plate borders that only its coasts had.
    pub(crate) fn floor_crust(&self, grid: &Grid, radius_m: f64, crust: &Crust, plates: &PlateModel) -> (Crust, Vec<BoundaryNode>) {
        let gone = self.bare(grid.n);
        let cont: Vec<bool> = (0..grid.n).map(|a| crust.cont[a] && !gone[a]).collect();
        let edge_m = edge_distance(grid, &cont, radius_m);
        let left = Crust { cont, edge_m, land: crust.land.clone(), inside_m: crust.inside_m.clone(), activity: crust.activity.clone(), coast_m: crust.coast_m.clone() };
        let of_land = |b: &BoundaryNode| match b.kind {
            Kind::Subduction => b.arc.is_none(),
            Kind::Collision | Kind::Rift => true,
            Kind::Ridge | Kind::Transform => false,
        };
        (left, plates.bnodes.iter().filter(|b| !(gone[b.node as usize] && of_land(b))).copied().collect())
    }
}

/// What erosion has to know of the world before the moves (`TectonicSnapshot::moved`).
#[derive(Clone, Debug)]
pub struct Moved {
    /// Heights and crust as nature made them.
    pub height_m: CubeField<f32>,
    pub crust: CubeField<u8>,
    pub steps: Steps,
    /// See [`Steps::touched`].
    pub touched: CubeField<f32>,
}
