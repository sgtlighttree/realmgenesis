//! What the author drew, as physics (`docs/design/terrain-by-hand.md`): strokes become uplift with
//! an age, which rivers and glaciers then cut like any other.

use crate::transient::History;
use rg_geo::DetMath;
use rg_tectonics::by_hand::relief::{Shaped, Work};
use rg_tectonics::by_hand::{Age, ByHand, ReliefKind};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{lerp, par_map, smoothstep};
use std::collections::BTreeMap;

/// Uplift of drawn mountains, plateaus and basins on one grid.
///
/// Nobody knows beforehand how much uplift ends up as how much height: valleys, rebound and old age
/// take their share. So each stroke has an amount per stretch of its length, corrected after each
/// round of the solver by what is missing ([`Raised::steer`]). Only that one number moves, so the
/// valleys are the solver's own.
pub struct Raised {
    strokes: Vec<Stroke>,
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
    let work: Vec<Vec<Option<Work>>> = shaped.iter().map(|(_, s)| par_map(grid.n, |a| if ocean[a] { None } else { s.at(grid.dir[a]) })).collect();
    let slice_m = std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64;
    let mut out = Vec::new();
    for (k, (id, s)) in shaped.iter().enumerate() {
        let kind = s.relief.kind;
        let length = s.line.length_m();
        let stretches = (length / STRETCH_M).round().max(1.0);
        let mut at = Vec::new();
        for a in 0..grid.n {
            let Some(w) = work[k][a] else { continue };
            // A later stroke decides where it lies, and an imported heightmap always.
            let later: f64 = work[k + 1..].iter().filter_map(|l| l[a]).map(|l| 1.0 - l.profile).product();
            let free = later * (1.0 - import.map_or(0.0, |i| i[a]));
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
        if strokes.is_empty() {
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
        Some(Self { strokes })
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

    /// Every river basin that has something of a stroke in it. `receiver`: where each node's river
    /// goes in the world without the strokes.
    pub fn touched(&self, receiver: &[u32]) -> Vec<bool> {
        let mut end: Vec<u32> = receiver.to_vec();
        loop {
            let further: Vec<u32> = par_map(end.len(), |i| end[end[i] as usize]);
            if further == end {
                break;
            }
            end = further;
        }
        let mut basins = vec![false; end.len()];
        for c in self.strokes.iter().flat_map(|s| &s.at) {
            basins[end[c.node as usize] as usize] = true;
        }
        end.iter().map(|&e| basins[e as usize]).collect()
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
pub fn reached(grid: &Grid, by_hand: &ByHand, seed: u64, radius_m: f64, ocean: &[bool], import: Option<&[f64]>, h: &[f64]) -> Vec<(u32, Option<f64>)> {
    strokes(grid, by_hand, seed, radius_m, ocean, import, &mut |_, _, _, _| ())
        .iter()
        .map(|s| {
            let v: Vec<f64> = s.heights(h).into_iter().flatten().collect();
            (s.id, (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64))
        })
        .collect()
}

impl Stroke {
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
