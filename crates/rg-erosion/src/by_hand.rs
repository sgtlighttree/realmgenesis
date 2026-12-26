//! What the author drew, as physics (`docs/design/terrain-by-hand.md`): strokes become uplift with
//! an age, which rivers and glaciers then cut like any other.

use crate::solver::Network;
use crate::transient::{drain_along, History, Transient, LEAST_FALL_M};
use glam::DVec3;
use rg_geo::DetMath;
use rg_tectonics::by_hand::relief::{Shaped, Work};
use rg_noise::salt;
use rg_tectonics::by_hand::lake::{self, Bed, LakeCells};
use rg_tectonics::by_hand::river::{self, Ground};
use rg_tectonics::by_hand::{Age, ByHand, Lake, ReliefKind};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{lerp, par_map, smoothstep};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

/// Uplift of drawn mountains, plateaus and basins on one grid.
///
/// Nobody knows beforehand how much uplift ends up as how much height: valleys, rebound and old age
/// take their share. So each stroke has an amount per stretch of its length, corrected after each
/// round of the solver by what is missing ([`Raised::steer`]). Only that one number moves, so the
/// valleys are the solver's own.
pub struct Raised {
    strokes: Vec<Stroke>,
    /// Drawn rivers ([`Raised::lay_rivers`]).
    pub rivers: Vec<Vec<u32>>,
    pub lakes: Vec<LakeCells>,
}

/// Salt of the noise in the shores of drawn lakes.
pub const SHORES: u32 = 91;

/// Water of a drawn river's own at its source, as the runoff of this much average land, m². Rivers
/// show on the map from 20,000 km² on, and it needs strength to cut its valley.
pub const SPRING_M2: f64 = 30_000.0e6;

/// The author's rivers were there before the mountains, and cut as deep as it takes: this many times
/// faster than others of their size, and in plains they fall as little as one with this many times
/// the water. Otherwise a small river through a range has to climb it, and stands above the land
/// behind it like a dam.
pub const CUTS_FASTER: f64 = 12.0;
pub const LIKE_LARGER: f64 = 20.0;

/// Sends the water down the drawn `rivers` and stacks the network. Every other cell runs down to the
/// sea or into one of them, so nothing can go round in a circle, except where a river ends on land
/// that drains back into it: then that river keeps its natural course. `lake_at`: see [`lake_at`].
pub fn follow_drawn(grid: &Grid, net: &mut Network, rivers: &[Vec<u32>], lakes: &[LakeCells], lake_at: &[u16]) {
    let mut left: Vec<&Vec<u32>> = rivers.iter().filter(|r| !r.is_empty()).collect();
    let natural = if left.is_empty() { Vec::new() } else { net.receiver.clone() };
    loop {
        for step in left.iter().flat_map(|r| r.windows(2)) {
            net.receiver[step[0] as usize] = step[1];
        }
        for (k, l) in lakes.iter().enumerate() {
            let inside = |c: u32| lake_at[c as usize] == k as u16 + 1;
            let exit = left.iter().find_map(|r| r.windows(2).rev().find(|s| inside(s[0]) && !inside(s[1])));
            // All of a lake runs to where a drawn river leaves it. Without one it finds its way out
            // by itself: see `sink_lakes`.
            if let Some(exit) = exit {
                let mut todo = vec![exit[0]];
                let mut waits: BTreeSet<u32> = l.cells.iter().copied().filter(|&c| c != exit[0]).collect();
                let mut at = 0;
                while at < todo.len() {
                    for &j in grid.neighbors(todo[at] as usize) {
                        if waits.remove(&j) {
                            net.receiver[j as usize] = todo[at];
                            todo.push(j);
                        }
                    }
                    at += 1;
                }
            }
        }
        net.build_stack();
        if left.is_empty() || net.stack.len() == net.receiver.len() {
            return;
        }
        // What isn't stacked runs into a circle. The last river in it gives way.
        let mut stacked = vec![false; net.receiver.len()];
        net.stack.iter().for_each(|&i| stacked[i as usize] = true);
        let mut c = stacked.iter().position(|s| !s).unwrap_or(0);
        while !std::mem::replace(&mut stacked[c], true) {
            c = net.receiver[c] as usize;
        }
        let mut circle = BTreeSet::new();
        while circle.insert(c as u32) {
            c = net.receiver[c] as usize;
        }
        let gives_way = left.iter().rposition(|r| r.iter().any(|c| circle.contains(c))).unwrap_or(left.len() - 1);
        left.remove(gives_way);
        net.receiver.clone_from(&natural);
    }
}

/// Lowers `ground` under the lakes below everything around them, for the routing: once it is filled
/// up again, all of a lake's water leaves in one place, the lowest of its shore.
pub fn sink_lakes(grid: &Grid, lakes: &[LakeCells], ground: &mut [f64]) {
    for l in lakes {
        let shore = l.cells.iter().flat_map(|&c| grid.neighbors(c as usize)).map(|&j| ground[j as usize]);
        let low = shore.fold(l.level(ground), f64::min) - 1.0;
        l.cells.iter().for_each(|&c| ground[c as usize] = low);
    }
}

/// The height that most of each lake has.
pub fn levels(lakes: &[LakeCells], h: &dyn Fn(usize) -> f64) -> Vec<f64> {
    lakes
        .iter()
        .map(|l| {
            let mut all: Vec<f64> = l.cells.iter().map(|&c| h(c as usize)).collect();
            all.sort_by(f64::total_cmp);
            all.get(all.len() / 2).copied().unwrap_or(0.0)
        })
        .collect()
}

/// [`drain_along`], with the water of each lake at its level in `want`: all of it leaves downhill,
/// and no ground that drains into it lies lower. Without this, one low node on the shore pulled the
/// whole lake down.
#[allow(clippy::too_many_arguments)]
pub fn drain_with_lakes(net: &Network, ocean: &[bool], keep: &[bool], lakes: &[LakeCells], lake_at: &[u16], want: &[f64], h: &mut [f64]) {
    let mut least = vec![f64::NEG_INFINITY; if lakes.is_empty() { 0 } else { h.len() }];
    if !lakes.is_empty() {
        for &i in &net.stack {
            let (i, r) = (i as usize, net.receiver[i as usize] as usize);
            if ocean[i] || keep[i] {
                continue;
            }
            let below = if r != i && !ocean[r] && !keep[r] { least[r] } else { f64::NEG_INFINITY };
            least[i] = match lake_at[i] {
                0 => below + LEAST_FALL_M,
                l if lake_at[r] == l && r != i => below,
                l => want[l as usize - 1].max(below + LEAST_FALL_M),
            };
            h[i] = if lake_at[i] > 0 { least[i] } else { h[i].max(least[i]) };
        }
    }
    drain_along(&net.stack, &net.receiver, ocean, keep, h);
    for c in lakes.iter().flat_map(|l| &l.cells).map(|&c| c as usize).filter(|&c| !keep[c]) {
        h[c] = least[c];
    }
}

/// The number of the lake at each node, from 1; 0 = none.
pub fn lake_at(n: usize, lakes: &[LakeCells]) -> Vec<u16> {
    let mut at = vec![0; n];
    for (k, l) in lakes.iter().enumerate() {
        l.cells.iter().for_each(|&c| at[c as usize] = k as u16 + 1);
    }
    at
}

/// How fast the sinking of a touched basin fades beyond its divide, m per m.
const FADES: f64 = 0.005;

/// Where a touched basin sank (`before` against `t`), its neighbours were held and would stand over
/// it as a cliff. Lets the ground beyond the divide sink with it, less and less, as far as its own
/// rivers still run downhill. Nodes that are `fixed` stay.
pub fn soften_edges(grid: &Grid, radius_m: f64, free: &[bool], fixed: &[bool], before: &Transient, t: &mut Transient) {
    let mm = |m: f64| (m * 1.0e3) as u64; // a heap needs whole numbers
    let mut sinks = vec![0.0; grid.n];
    let mut heap = BinaryHeap::new();
    for i in (0..grid.n).filter(|&i| free[i] && !fixed[i]) {
        let by = before.height_m[i] - t.height_m[i];
        if by > 1.0 && grid.neighbors(i).iter().any(|&j| !free[j as usize]) {
            sinks[i] = by;
            heap.push((mm(by), i as u32));
        }
    }
    let mut changed = Vec::new();
    while let Some((by, i)) = heap.pop() {
        let i = i as usize;
        if by < mm(sinks[i]) {
            continue; // sinks further since
        }
        for &j in grid.neighbors(i) {
            let j = j as usize;
            let by = sinks[i] - FADES * radius_m * (grid.dir[i] - grid.dir[j]).length();
            if !free[j] && !fixed[j] && by > sinks[j] {
                if sinks[j] == 0.0 {
                    changed.push(j);
                }
                sinks[j] = by;
                heap.push((mm(by), j as u32));
            }
        }
    }
    // From the mouths up: every river keeps a quarter of its fall at least.
    changed.sort_by(|&a, &b| before.bed_m[a].total_cmp(&before.bed_m[b]).then(a.cmp(&b)));
    for i in changed {
        let r = before.receiver[i] as usize;
        let room = |h: &[f64]| 0.75 * (h[i] - h[r].max(0.0)).max(0.0);
        let by = sinks[i].min(sinks[r] + room(&before.height_m).min(room(&before.bed_m)));
        sinks[i] = by;
        t.height_m[i] -= by;
        t.bed_m[i] -= by;
        t.bare_m[i] -= by;
    }
}

/// Every cell of the rivers but the last: ground that stays open.
pub fn channels(rivers: &[Vec<u32>]) -> impl Iterator<Item = usize> {
    rivers.iter().filter(|r| !r.is_empty()).flat_map(|r| r[..r.len() - 1].iter().map(|&c| c as usize))
}

struct Stroke {
    id: u32,
    kind: ReliefKind,
    want_m: f64,
    at: Vec<Cell>,
    /// Uplift in all, m, at the middle of each stretch.
    amount_m: Vec<f64>,
    /// Share of it per year in each epoch.
    per_yr: Vec<f64>,
}

struct Cell {
    node: u32,
    pattern: f32,
    /// How much of the ground here is the stroke's (a later one takes it over).
    share: f32,
    /// Its height counts as the stroke's own.
    counts: bool,
    /// Place along the stroke, in stretches: 2.5 lies in the middle of the third.
    stretch: f32,
    /// Which cross-section it belongs to.
    slice: u32,
}

/// See [`Raised::reach`].
pub struct Reach {
    pub free: Vec<bool>,
    /// Inland ends that stay as they are and take in rivers that may change.
    pub sinks: Vec<bool>,
}

/// Where each node's water would go next on the lowest way to the ocean, over every divide.
fn overflow(grid: &Grid, ocean: &[bool], height_m: &[f64]) -> Vec<u32> {
    let mm = |i: usize| (height_m[i].max(0.0) * 1.0e3) as u64; // a heap needs whole numbers
    let mut next: Vec<u32> = (0..grid.n as u32).collect();
    let mut seen = ocean.to_vec();
    let mut heap: BinaryHeap<Reverse<(u64, u32)>> = (0..grid.n).filter(|&i| ocean[i]).map(|i| Reverse((0, i as u32))).collect();
    while let Some(Reverse((level, i))) = heap.pop() {
        for &j in grid.neighbors(i as usize) {
            if !std::mem::replace(&mut seen[j as usize], true) {
                next[j as usize] = i;
                heap.push(Reverse((level.max(mm(j as usize)), j)));
            }
        }
    }
    next
}

/// Length of a stretch, m.
const STRETCH_M: f64 = 90_000.0;
/// The most uplift or sinking, m. Up: 3 mm a year over 20 million years. Needed on narrow islands,
/// where the sea's rivers are short and quick.
const MOST_UP_M: f64 = 60_000.0;
const MOST_DOWN_M: f64 = -3_000.0;
/// Share of what is missing that each round adds to plateaus and basins.
const GAIN: f64 = 0.6;
/// Rivers hold a range at a height that goes with its uplift, so its amount is multiplied by what is
/// missing, by at most this much a round.
const MOST_AT_ONCE: f64 = 1.5;

/// When a stroke's ground moved: from, to (years ago), and the share of its amount in that time.
///
/// An old range still rises a little, as its crust gets lighter by what wears off (the Appalachians,
/// the Urals). It also makes it possible to steer: what rose only long ago answers many rounds
/// later, and by then the steering has asked for ten times too much.
fn when(age: Age) -> &'static [(f64, f64, f64)] {
    match age {
        Age::Young => &[(20.0e6, 0.0, 1.0)],
        Age::Old => &[(90.0e6, 40.0e6, 0.5), (40.0e6, 0.0, 0.5)],
    }
}

/// Everything a stroke covers, in the order of the edits.
fn strokes(grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, ocean: &[bool], import: Option<&[f64]>, on: &mut dyn FnMut(&Shaped, usize, &Work, f64)) -> Vec<Stroke> {
    let shaped: Vec<(u32, Shaped)> = by_hand.reliefs(seed).map(|(id, r)| (id, Shaped::new(r, id, seed, radius_m))).collect();
    let slice_m = std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64;
    // What later strokes leave of each place. They decide where they lie, and an import always.
    let mut left: Vec<f64> = (0..grid.n).map(|a| 1.0 - import.map_or(0.0, |i| i[a])).collect();
    let mut covered = Vec::new();
    for (_, s) in shaped.iter().rev() {
        let work = par_map(grid.n, |a| if ocean[a] { None } else { s.at(grid.dir[a]) });
        let work: Vec<(usize, Work, f64)> = work.into_iter().enumerate().filter_map(|(a, w)| w.map(|w| (a, w, left[a]))).collect();
        work.iter().for_each(|(a, w, _)| left[*a] *= 1.0 - w.profile);
        covered.push(work);
    }
    covered.reverse();
    let mut out = Vec::new();
    for ((id, s), covered) in shaped.iter().zip(covered) {
        let kind = s.relief.kind;
        let length = s.line.length_m();
        let stretches = (length / STRETCH_M).round().max(1.0);
        let mut at = Vec::new();
        for (a, w, free) in covered {
            let own = match kind {
                ReliefKind::Range => w.distance_m < 0.5 * s.half_m() && s.full_height(w.along_m),
                _ => w.profile > 0.9,
            };
            on(s, a, &w, free);
            at.push(Cell {
                node: a as u32,
                pattern: (w.pattern * free) as f32,
                share: (w.profile * free) as f32,
                counts: own && free > 0.8,
                stretch: (w.along_m / length.max(1.0) * stretches) as f32,
                slice: (w.along_m / slice_m) as u32,
            });
        }
        out.push(Stroke { id: *id, kind, want_m: s.relief.height_m, at, amount_m: vec![0.0; stretches as usize], per_yr: Vec::new() });
    }
    out
}

impl Raised {
    /// Marks the strokes' rock in `hist` too, and takes away the uplift nature had there: the stroke
    /// decides this ground. None without strokes on this world. `import`: see `Given::weight`.
    #[allow(clippy::too_many_arguments)]
    pub fn new(grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, ocean: &[bool], import: Option<&[f64]>, quiet_rock: f64, hist: &mut History) -> Option<Self> {
        let History { edges_yr, uplift, start_m, softness, grain } = hist;
        let mut strokes = strokes(grid, by_hand, seed, radius_m, ocean, import, &mut |s, a, w, free| {
            let share = w.profile * free;
            uplift.iter_mut().for_each(|u| u[a] *= 1.0 - share as f32);
            let mut rock = |share: f64, to: f64| softness[a] = (softness[a].ln_det() * (1.0 - share) + to.ln_det() * share).exp_det();
            let g = &mut grain[a];
            match (s.relief.kind, s.relief.age) {
                // The rock of a belt: rivers cut it faster, and finer presets fold it along the line.
                // What still stands of an old range is its hard core.
                (ReliefKind::Range, age) => {
                    let belt = smoothstep(0.05, 0.4, share);
                    rock(belt, if age == Age::Old { 0.12 } else { 1.0 });
                    let across = w.side_m as f32;
                    // `grain` holds one place across a belt, so the stronger belt decides it.
                    let at = if age == Age::Old { 2 } else { 0 };
                    let strong = belt as f32;
                    g[2 - at] *= 1.0 - strong;
                    if strong >= g[at] * (1.0 - strong) {
                        g[at + 1] = across;
                    }
                    g[at] = strong.max(g[at] * (1.0 - strong));
                }
                (ReliefKind::Plateau, _) => {
                    rock(share, quiet_rock);
                    (g[0], g[2]) = (g[0] * (1.0 - share as f32), g[2] * (1.0 - share as f32));
                }
                (ReliefKind::Basin, _) => (g[0], g[2]) = (g[0] * (1.0 - share as f32), g[2] * (1.0 - share as f32)),
            }
        });
        if strokes.is_empty() && by_hand.rivers(seed).next().is_none() && by_hand.lakes(seed).next().is_none() {
            return None;
        }
        for (s, (_, r)) in strokes.iter_mut().zip(by_hand.reliefs(seed)) {
            let in_epoch = |e: &[f64]| when(r.age).iter().map(|&(from, to, part)| part * (e[1].min(from) - e[0].max(to)).max(0.0) / (from - to)).sum::<f64>() / (e[1] - e[0]);
            s.per_yr = edges_yr.windows(2).map(in_epoch).collect();
            // First guess: a plateau keeps nearly all its uplift, a young range about half.
            let there = s.average(&|i| start_m[i]);
            for (amount, h) in s.amount_m.iter_mut().zip(there) {
                *amount = match (s.kind, r.age) {
                    (ReliefKind::Range, Age::Young) => 1.6 * s.want_m,
                    (ReliefKind::Range, Age::Old) => 3.0 * s.want_m,
                    _ => s.want_m - h.unwrap_or(0.0),
                }
                .clamp(MOST_DOWN_M, MOST_UP_M);
            }
        }
        Some(Self { strokes, rivers: Vec::new(), lakes: Vec::new() })
    }

    /// Lays the drawn rivers and lakes over the world as it is without the drawings. Returns their lines to
    /// where they end, for finer presets. The solver doesn't change closed plateaus and inland seas
    /// for a lake; the water is added to them at the end.
    #[allow(clippy::too_many_arguments)]
    pub fn lay_rivers(&mut self, grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, ocean: &[bool], held: &[bool], before: &Transient) -> Vec<Vec<DVec3>> {
        let mut lines: Vec<Vec<DVec3>> = by_hand.rivers(seed).map(|r| r.path.clone()).collect();
        let inland: Vec<bool> = (0..grid.n).map(|i| before.closed[i] || before.inland_sea_m[i].is_finite()).collect();
        let ground = Ground { ocean, inland: &inland, held, height_m: &before.height_m };
        let lakes: Vec<Lake> = by_hand.lakes(seed).cloned().collect();
        let sea: Vec<bool> = before.inland_sea_m.iter().map(|w| w.is_finite()).collect();
        self.lakes = lake::fill(grid, &lakes, radius_m, &Bed { ocean, sea: &sea, closed: &before.closed, held }, salt(seed, SHORES));
        self.rivers = river::lay(grid, &lines, &self.lakes, radius_m, &ground, salt(seed, 90));
        // The water of a lake isn't the height of the range it lies in.
        let lake_at = lake_at(grid.n, &self.lakes);
        self.strokes.iter_mut().for_each(|s| s.leave_out(&|i| lake_at[i] > 0));
        for (line, cells) in lines.iter_mut().zip(&self.rivers) {
            let (Some(&first), Some(&last)) = (cells.first(), cells.last()) else { line.clear(); continue };
            // From the source down.
            let far = |a: DVec3| (a - grid.dir[first as usize]).length();
            if far(line[0]) > far(line[line.len() - 1]) {
                line.reverse();
            }
            // Where it went on by itself: Normal's cells, from the one nearest to the line's end.
            let end = line[line.len() - 1];
            let to_end = |c: u32| (grid.dir[c as usize] - end).length();
            let k = (0..cells.len()).min_by(|&a, &b| to_end(cells[a]).total_cmp(&to_end(cells[b]))).unwrap_or(0);
            if !ocean[last as usize] || !ocean[grid.nearest_node(end)] {
                line.extend(cells[k..].iter().skip(1).map(|&c| grid.dir[c as usize]));
            }
        }
        lines
    }

    /// Adds the strokes' uplift (m/yr, times `share`) to `uplift[epoch][node]`.
    pub fn add_to(&self, uplift: &mut [Vec<f32>], share: f64) {
        self.add(uplift, share, &|_| true);
    }

    /// The plateaus' uplift alone. Only they can lose their way out to the sea; a range or a basin
    /// always has valleys that lead out ([`Raised::drains`]).
    pub fn add_plateaus_to(&self, uplift: &mut [Vec<f32>]) {
        self.add(uplift, 1.0, &|kind| kind == ReliefKind::Plateau);
    }

    fn add(&self, uplift: &mut [Vec<f32>], share: f64, which: &dyn Fn(ReliefKind) -> bool) {
        for s in self.strokes.iter().filter(|s| which(s.kind)) {
            for (u, &rate) in uplift.iter_mut().zip(&s.per_yr).filter(|(_, r)| **r > 0.0) {
                for c in &s.at {
                    u[c.node as usize] += (s.amount_at(c) * c.pattern as f64 * rate * share) as f32;
                }
            }
        }
    }

    /// Which part of the world the strokes may change, given the world without them.
    ///
    /// All of a river basin with something of a stroke in it. Where that basin ends inland, in a
    /// sea or on a closed plateau, this end itself stays and goes on taking the water in. Only if a
    /// stroke lies on it does it move too, with the basins it would overflow through: its water
    /// must be able to find a new way to the sea.
    pub fn reach(&self, grid: &Grid, ocean: &[bool], before: &Transient) -> Reach {
        let n = grid.n;
        let inland = |i: usize| before.closed[i] || before.inland_sea_m[i].is_finite();
        // Where each river ends; an inland end is many nodes, each an end of its own.
        let mut end: Vec<u32> = before.receiver.clone();
        loop {
            let further: Vec<u32> = par_map(n, |i| end[end[i] as usize]);
            if further == end {
                break;
            }
            end = further;
        }
        // Each inland sea or closed plateau as a whole, under its lowest number.
        let mut whole: Vec<u32> = (0..n as u32).collect();
        let mut seen = vec![false; n];
        for start in 0..n {
            if seen[start] || !inland(start) {
                continue;
            }
            seen[start] = true;
            let mut todo = vec![start];
            while let Some(i) = todo.pop() {
                whole[i] = start as u32;
                for &j in grid.neighbors(i) {
                    let j = j as usize;
                    if !seen[j] && inland(j) && before.closed[j] == before.closed[start] {
                        seen[j] = true;
                        todo.push(j);
                    }
                }
            }
        }
        // By end: its rivers may change. By whole: it may change itself, with all its rivers.
        let (mut touched, mut opened) = (vec![false; n], vec![false; n]);
        let mut todo = Vec::new();
        for c in self.strokes.iter().flat_map(|s| &s.at) {
            let i = c.node as usize;
            touched[end[i] as usize] = true;
            if inland(i) {
                todo.push(i);
            }
        }
        // A drawn river may change every basin it passes, and drains every sea it runs through.
        let mut passed = vec![false; n];
        for i in channels(&self.rivers) {
            touched[end[i] as usize] = true;
            if inland(i) {
                opened[whole[i] as usize] = true;
            }
        }
        self.lakes.iter().flat_map(|l| &l.cells).for_each(|&c| touched[end[c as usize] as usize] = true);
        // An opened end overflows along the lowest way to the ocean, through others if need be.
        let over = if todo.is_empty() { Vec::new() } else { overflow(grid, ocean, &before.height_m) };
        while let Some(mut i) = todo.pop() {
            while !ocean[i] && !std::mem::replace(&mut passed[i], true) {
                let e = end[i] as usize;
                touched[e] = true;
                if inland(e) {
                    opened[whole[e] as usize] = true;
                }
                i = over[i] as usize;
            }
        }
        let is_open = |i: usize| opened[whole[end[i] as usize] as usize];
        let free: Vec<bool> = par_map(n, |i| is_open(i) || (touched[end[i] as usize] && !inland(i)));
        let mut sinks = vec![false; n];
        let mouths = self.rivers.iter().filter_map(|r| r.last()).map(|&c| c as usize);
        for i in (0..n).filter(|&i| free[i]).chain(mouths) {
            let e = end[i] as usize;
            sinks[e] |= inland(e) && !free[e];
        }
        Reach { free, sinks }
    }

    /// Nodes of ranges and basins.
    pub fn drains(&self) -> impl Iterator<Item = usize> + '_ {
        self.strokes.iter().filter(|s| s.kind != ReliefKind::Plateau).flat_map(|s| s.at.iter().filter(|c| c.share > 0.25).map(|c| c.node as usize))
    }

    /// Corrects the amounts by what is missing in the heights `h`. `filled`: ground that sediment
    /// holds at its river's level, so sinking doesn't lower it. `basins`: whether they still move.
    /// (Which of them hold an inland sea is decided halfway, and must not chase a moving ground.)
    pub fn steer(&mut self, h: &[f64], filled: &[bool], basins: bool) {
        for s in self.strokes.iter_mut().filter(|s| basins || s.kind != ReliefKind::Basin) {
            let now = s.heights(h);
            let filled = s.average(&|i| filled[i] as u8 as f64);
            for ((amount, now), filled) in s.amount_m.iter_mut().zip(now).zip(filled) {
                let missing = now.map_or(0.0, |now| s.want_m - now);
                if missing < 0.0 && filled.is_some_and(|f| f > 0.5) {
                    continue;
                }
                *amount = match (s.kind, now) {
                    (ReliefKind::Range, Some(now)) => *amount * (s.want_m / now.max(1.0)).clamp(1.0 / MOST_AT_ONCE, MOST_AT_ONCE),
                    _ => *amount + GAIN * missing,
                }
                .clamp(MOST_DOWN_M, MOST_UP_M);
            }
            // No stretch stands alone.
            let old = s.amount_m.clone();
            for k in 0..old.len() {
                let (a, b) = (old[k.saturating_sub(1)], old[(k + 1).min(old.len() - 1)]);
                s.amount_m[k] = 0.8 * old[k] + 0.1 * (a + b);
            }
        }
    }
}

/// How high the drawn relief stands in the heights `h` of `grid`: each stroke's number and the
/// average over its length, m, measured as [`rg_tectonics::by_hand::Relief::height_m`] says. None
/// where nothing of it can be measured (all at sea, or under later strokes).
#[allow(clippy::too_many_arguments)]
pub fn reached(grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, ocean: &[bool], import: Option<&[f64]>, h: &[f64], lake: &[bool]) -> Vec<(u32, Option<f64>)> {
    let mut all = strokes(grid, by_hand, seed, radius_m, ocean, import, &mut |_, _, _, _| ());
    all.iter_mut().for_each(|s| s.leave_out(&|i| lake[i]));
    all.iter()
        .map(|s| {
            let v: Vec<f64> = s.heights(h).into_iter().flatten().collect();
            (s.id, (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64))
        })
        .collect()
}

impl Stroke {
    /// These cells no longer count when its height is measured.
    fn leave_out(&mut self, which: &dyn Fn(usize) -> bool) {
        self.at.iter_mut().filter(|c| which(c.node as usize)).for_each(|c| c.counts = false);
    }

    /// The amount at a cell, between the middles of the stretches.
    fn amount_at(&self, c: &Cell) -> f64 {
        let last = self.amount_m.len() - 1;
        let x = (c.stretch as f64 - 0.5).clamp(0.0, last as f64);
        let k = (x as usize).min(last);
        lerp(self.amount_m[k], self.amount_m[(k + 1).min(last)], x - k as f64)
    }

    fn stretch(&self, c: &Cell) -> usize {
        (c.stretch as usize).min(self.amount_m.len() - 1)
    }

    /// What its height is measured by, for each stretch.
    fn heights(&self, h: &[f64]) -> Vec<Option<f64>> {
        if self.kind != ReliefKind::Range {
            return self.average(&|i| h[i]);
        }
        // The highest cell of each cross-section.
        let mut top: BTreeMap<u32, (f64, usize)> = BTreeMap::new();
        for c in self.at.iter().filter(|c| c.counts) {
            let t = top.entry(c.slice).or_insert((f64::NEG_INFINITY, self.stretch(c)));
            t.0 = t.0.max(h[c.node as usize]);
        }
        self.mean_per_stretch(top.into_values())
    }

    fn average(&self, value: &dyn Fn(usize) -> f64) -> Vec<Option<f64>> {
        self.mean_per_stretch(self.at.iter().filter(|c| c.counts).map(|c| (value(c.node as usize), self.stretch(c))))
    }

    fn mean_per_stretch(&self, values: impl Iterator<Item = (f64, usize)>) -> Vec<Option<f64>> {
        let mut sum = vec![(0.0, 0.0); self.amount_m.len()];
        for (v, k) in values {
            sum[k] = (sum[k].0 + v, sum[k].1 + 1.0);
        }
        sum.into_iter().map(|(v, n)| (n > 0.0).then(|| v / n)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn land(height_m: Vec<f64>, receiver: Vec<u32>) -> Transient {
        let n = height_m.len();
        let zero = vec![0.0; n];
        Transient {
            bed_m: height_m.clone(),
            bare_m: height_m.clone(),
            height_m,
            receiver,
            response_myr: zero.clone(),
            area_m2: zero.clone(),
            plain: vec![false; n],
            change_m: Vec::new(),
            closed: vec![false; n],
            uplift: Vec::new(),
            inland_sea_m: vec![f64::NAN; n],
            late_yr: zero.clone(),
            ice_speed: zero,
        }
    }

    /// Half of a round mountain sinks by 600 m. The other half has no cliff there afterwards, and
    /// its water still runs down.
    #[test]
    fn no_cliff_beside_sunken_land() {
        let grid = Grid::new(64);
        let radius_m = 1.0e6;
        let nature: Vec<f64> = grid.dir.iter().map(|d| 3000.0 * d.z).collect();
        let lowest = |i: usize| grid.neighbors(i).iter().copied().chain([i as u32]).min_by(|&a, &b| nature[a as usize].total_cmp(&nature[b as usize])).unwrap();
        let receiver: Vec<u32> = (0..grid.n).map(lowest).collect();
        let free: Vec<bool> = grid.dir.iter().map(|d| d.x > 0.0).collect();
        let ocean: Vec<bool> = nature.iter().map(|&h| h <= 0.0).collect();
        let sunk = |i: usize| if free[i] && !ocean[i] { nature[i] - 600.0 * grid.dir[i].z } else { nature[i] };
        let before = land(nature.clone(), receiver.clone());
        let mut t = land((0..grid.n).map(sunk).collect(), receiver.clone());
        let cliff = |h: &[f64]| {
            let steps = (0..grid.n).filter(|&i| !free[i] && !ocean[i]).flat_map(|i| grid.neighbors(i).iter().map(move |&j| (i, j as usize)));
            steps.filter(|&(_, j)| free[j]).map(|(i, j)| h[i] - h[j]).fold(0.0, f64::max)
        };
        assert!(cliff(&t.height_m) > 550.0);
        soften_edges(&grid, radius_m, &free, &ocean, &before, &mut t);
        assert!(cliff(&t.height_m) < 350.0, "{} m", cliff(&t.height_m));
        for i in (0..grid.n).filter(|&i| !ocean[i] && !free[i] && nature[receiver[i] as usize] < nature[i]) {
            assert!(t.height_m[i] > t.height_m[receiver[i] as usize], "a pit");
            assert!(t.height_m[i] <= nature[i]);
        }
    }
}
