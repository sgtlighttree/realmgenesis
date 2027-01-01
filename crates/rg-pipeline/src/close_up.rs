//! Close-ups (`docs/design/close-ups.md`): square windows of a world baked at 150-600 m, stored
//! with it. The bake is committed; what it was made from isn't kept.

use glam::DVec3;
use crate::fjords::FjordPoint;
use crate::layers::{self, Layer};
use crate::regional::{crust_history, erosion_params, ice_line, planet_input, CrustHistory};
use crate::alive::Alive;
use crate::meanders::{self, Course, Oxbow, Place, MOST_FREE};
use crate::{Progress, Stage, World};
use rg_geo::{CubeField, DetMath, Window};
use rg_noise::gradient3;
use rg_regional::{Bake, BakeParams, LandShape, Planet};
use rg_terrain::{Patch, TerrainSampler};
use rg_world::{Chunk, WorldFile};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Samples along each side: one layer of the renderer's textures.
pub const SAMPLES: usize = 1024;
/// The sizes on offer, km.
pub const SIZES_KM: [f64; 3] = [150.0, 300.0, 600.0];
/// As many as a world can have (the renderer's textures take 17 MB each).
pub const MOST: usize = 8;
/// Goes up when bakes change, so a file says which rules made it. 2: the planet's own coasts and
/// lake shores. 3: the planet's own fjords. 4: rivers that cut a corner outside keep their water.
/// 5 to 8: rock, crests and massifs. 9: valleys that compete for land (`rg_regional::evolve`).
/// 10: no pits from tiny glaciers. 11: fault fronts worn back.
/// 12: no straight creases along coasts. 13: no pits in the sea off steep coasts.
/// 14: large rivers have built land at their mouths.
const MADE_BY: u32 = 14;

/// What stands on a sample, apart from lakes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Water {
    None = 0,
    Sea = 1,
    /// An arm of the sea that glaciers have dug.
    Fjord = 2,
}

#[derive(Clone, Debug)]
pub struct CloseUp {
    pub id: u32,
    /// It belongs to the world: files and exports have it. The app also makes some only to look at.
    pub kept: bool,
    pub window: Window,
    /// Width of the edge in which it fades into the planet, m.
    pub band_m: f64,
    pub made_by: u32,
    /// What the author wanted more or less of then.
    pub shape: LandShape,
    /// Ground, m above sea level, beds of lakes and seas included. Land is above 0; of what is not,
    /// `water` says sea.
    pub height_m: Vec<f32>,
    pub water: Vec<Water>,
    /// Water level of lakes, m; NaN where there is none.
    pub lake_level_m: Vec<f32>,
    /// Upstream area, km²; 0 at sea.
    pub drainage_km2: Vec<f32>,
    /// The sample each one's water flows to (itself at the end of a river).
    pub receiver: Vec<u32>,
}

/// What a bake needs besides the world. Making it takes longer than a bake, so the app keeps it
/// between close-ups. It fits only the world it was made from.
pub struct Preparation {
    history: Arc<CrustHistory>,
    ice_line_m: Option<CubeField<f32>>,
}

/// None if stopped, or if the world has no crust history (see [`can_have`]).
pub fn prepare(world: &World, on: &dyn Fn(Progress) -> bool) -> Option<Preparation> {
    let history = match &world.history {
        Some(h) => Arc::clone(h),
        None => Arc::new(crust_history(world, on)?),
    };
    Some(Preparation { history, ice_line_m: ice_line(world) })
}

/// Whether close-ups of this world can be made: it needs rivers and land with ages.
pub fn can_have(world: &World) -> bool {
    world.hydrology.is_some() && world.params.erosion.land == rg_erosion::LandModel::Ages
}

/// The ones that belong to the world.
pub fn kept(world: &World) -> impl Iterator<Item = &Arc<CloseUp>> {
    world.close_ups.iter().filter(|c| c.kept)
}

/// The world as files and exports have it.
pub fn only_kept(world: Arc<World>) -> Arc<World> {
    if world.close_ups.iter().all(|c| c.kept) {
        return world;
    }
    Arc::new(World { close_ups: kept(&world).cloned().collect(), ..World::clone(&world) })
}

/// Whether a new one here would touch one that is kept.
pub fn overlaps(world: &World, w: &Window) -> bool {
    kept(world).any(|c| touch(&c.window, w))
}

/// Whether two take each other's room. They may overlap where they fade into the planet: there one
/// passes into the other ([`rg_geo::layered`]).
pub fn crowd(a: &Window, b: &Window) -> bool {
    let inner = |w: &Window| Window { size_m: 0.73 * w.size_m, ..*w };
    touch(&inner(a), &inner(b))
}

/// The rivers of all close-ups with the number of theirs, each where that close-up is what shows, and
/// the oxbow lakes beside them.
pub fn rivers(world: &World) -> Vec<(usize, Vec<RiverPoint>)> {
    /// The same river is at most this far aside in the next close-up, in samples, and at most this
    /// many times as big or small.
    const ASIDE: f64 = 24.0;
    const UNLIKE: f32 = 3.0;
    /// So many samples of a river may lie on the other one's side.
    const AWAY: f64 = 40.0;
    /// Shorter ones that end at the seam for good are left out, in samples.
    const SCRAP: f64 = 40.0;
    let all = &world.close_ups;
    let mut out: Vec<(usize, Vec<RiverPoint>)> = Vec::new();
    let mut lines: Vec<Vec<Vec<RiverPoint>>> = Vec::with_capacity(all.len());
    let mut oxbows = Vec::new();
    for c in all {
        let (rivers, lakes) = c.waters();
        lines.push(rivers);
        oxbows.push(lakes);
    }
    // The finest ones have the larger rivers of the one around them, bend for bend.
    let around: Vec<Option<usize>> = all.iter().map(|c| holder(all.iter().map(|o| &o.window), &c.window)).collect();
    for (k, of) in around.iter().enumerate().filter_map(|(k, o)| Some((k, (*o)?))) {
        lines[k] = up_to(std::mem::take(&mut lines[k]), &lines[of], &all[k].window, 1.5 * all[of].window.cell_m());
        oxbows[k].clear();
    }
    // Lines that were cut where another close-up takes over, at their upper and their lower end.
    let (mut begins, mut ends) = (Vec::new(), Vec::new());
    for (k, c) in all.iter().enumerate() {
        let alone = !all.iter().enumerate().any(|(j, o)| j != k && touch(&o.window, &c.window));
        let shows = |p: &RiverPoint| {
            rg_geo::layered(all.iter().map(|c| &c.window), p.dir).is_none_or(|l| l.main() == k || around[l.main()] == Some(k) && p.area_km2 >= HOLD_KM2)
        };
        out.extend(std::mem::take(&mut oxbows[k]).into_iter().filter(|l| l.iter().all(shows)).map(|l| (k, l)));
        for line in std::mem::take(&mut lines[k]) {
            if alone {
                out.push((k, line));
                continue;
            }
            // The first and the last point only give the direction there.
            let mut shown: Vec<bool> = line.iter().map(shows).collect();
            // One that is back after a short way was never gone: the other one's may run on this side.
            let far = lengths(&line, c.window.cell_m() / c.window.radius_m);
            let mut left = None;
            for i in 0..shown.len() {
                if shown[i] {
                    if let Some(l) = left.filter(|&l| far[i] - far[l] <= AWAY) {
                        shown[l..i].fill(true);
                    }
                    left = Some(i + 1);
                }
            }
            let mut i = 1;
            while i + 1 < line.len() {
                let run = shown[i..line.len() - 1].iter().take_while(|s| **s).count();
                if run >= 2 {
                    begins.extend((i > 1).then_some(out.len()));
                    ends.extend((i + run + 1 < line.len()).then_some(out.len()));
                    out.push((k, line[i - 1..=i + run].to_vec()));
                }
                i += run + 1;
            }
        }
    }
    let radius_m = world.params.tectonics.radius_m;
    // There they go on to the same river of the other one, or into a larger one that runs past.
    let mut scraps = Vec::new();
    for e in ends {
        let (k, line) = &out[e];
        let end = line[line.len() - 2];
        let same = |b: &&usize| {
            let (j, other) = &out[**b];
            // The coarser one of the two knows less well where it is.
            let reach = ASIDE * all[*k].window.cell_m().max(all[*j].window.cell_m()) / radius_m;
            let bigger = other[1].area_km2 / end.area_km2;
            j != k && other[1].dir.distance(end.dir) < reach && (1.0 / UNLIKE..UNLIKE).contains(&bigger)
        };
        let far = |b: &usize| out[*b].1[1].dir.distance_squared(end.dir);
        if let Some(&b) = begins.iter().filter(same).min_by(|a, b| far(a).total_cmp(&far(b))) {
            // Both bend a little on the way there, so that they meet halfway.
            let start = out[b].1[1].dir;
            let half = 0.5 * (start - end.dir);
            let line = &mut out[e].1;
            line.pop();
            line.reverse();
            pull(line, half);
            line.reverse();
            pull(&mut out[b].1[1..], -half);
            let next = [out[b].1[1], out[b].1[2]];
            out[e].1.extend(next);
        } else if let Some(next) = beside(&out, all, e, radius_m) {
            let line = &mut out[e].1;
            line.pop();
            line.extend(next);
        } else if lengths(line, all[*k].window.cell_m() / radius_m)[line.len() - 1] < SCRAP {
            scraps.push(e);
        }
    }
    // Nor the short bits of streams that the other one has elsewhere.
    let mut number = 0..;
    out.retain(|_| !scraps.contains(&number.next().unwrap_or(usize::MAX)));
    // Sand lies under the water: it comes first. A bigger river covers the ends of those that flow into it.
    out.sort_by(|a, b| a.1[a.1.len() - 1].area_km2.total_cmp(&b.1[b.1.len() - 1].area_km2));
    let mut all = rg_tectonics::util::par_map_heavy(out.len(), |i| sand_bars(world, &out[i].1).into_iter().map(|l| (out[i].0, l)).collect::<Vec<_>>()).concat();
    all.extend(rg_tectonics::util::par_map_heavy(out.len(), |i| (out[i].0, as_in_a_photo(world, &out[i].1))));
    all
}

/// How much a river bends at each point: 1 is a circle as wide around as the river. Above 0 to the left.
fn bends(line: &[RiverPoint], radius_m: f64) -> Vec<f64> {
    let mut bend = vec![0.0; line.len()];
    for i in 1..line.len() - 1 {
        let (a, b, c) = (line[i - 1].dir, line[i].dir, line[i + 1].dir);
        let (u, v) = (b - a, c - b);
        let (l, m) = (u.length(), v.length());
        if l > 0.0 && m > 0.0 {
            bend[i] = u.cross(v).dot(b) / (l * m) * 2.0 / (l + m) * line[i].width_m as f64 / radius_m;
        }
    }
    // Even over about the river's width, however close the points are.
    let along = lengths(line, 1.0 / radius_m);
    let mut sum = vec![0.0; line.len() + 1];
    let mut weight = vec![0.0; line.len() + 1];
    for i in 0..line.len() {
        let own = 0.5 * (along[(i + 1).min(line.len() - 1)] - along[i.saturating_sub(1)]) + 1e-6;
        (sum[i + 1], weight[i + 1]) = (sum[i] + own * bend[i], weight[i] + own);
    }
    let (mut from, mut to) = (0, 0);
    let mean = |i: usize| {
        let half = 0.8 * line[i].width_m as f64;
        while from < i && along[from] < along[i] - half {
            from += 1;
        }
        while from > 0 && along[from - 1] >= along[i] - half {
            from -= 1;
        }
        to = to.max(i);
        while to + 1 < line.len() && along[to + 1] <= along[i] + half {
            to += 1;
        }
        while to > i && along[to] > along[i] + half {
            to -= 1;
        }
        // At least the neighbours.
        let (a, b) = (from.min(i.saturating_sub(1)), to.max((i + 1).min(line.len() - 1)));
        (sum[b + 1] - sum[a]) / (weight[b + 1] - weight[a])
    };
    (0..line.len()).map(mean).collect()
}

/// Noise that changes over `widths` of a river's widths, also where the width itself changes: read
/// at a coordinate divided by the width it would jump from point to point there.
fn by_width(dir: DVec3, radius_m: f64, widths: f64, width_m: f64, salt: u32) -> f64 {
    let size = width_m.max(1.0).ln_det();
    let at = |k: f64| gradient3(dir * (radius_m / (widths * k.exp_det())), salt);
    let part = size - size.floor();
    at(size.floor()) * (1.0 - part) + at(size.floor() + 1.0) * part
}

/// Neighbouring rivers can differ, but one keeps its colour for so far, m.
const ALIKE_M: f64 = 500_000.0;
/// The water of rivers in a photo, sRGB.
const MUDDY: [f64; 3] = [130.0, 114.0, 84.0];

/// How little grows around: 1 in deserts, 0 where it rains a lot.
fn bare(world: &World, dir: DVec3, height_m: f32) -> f64 {
    let (lat, lon) = (dir.z.asin_det().to_degrees(), dir.y.atan2_det(dir.x).to_degrees());
    let rain: f32 = layers::ClimateSample::at(world, lat, lon, height_m).p.iter().sum();
    1.0 - rg_tectonics::util::smoothstep(250.0, 1_300.0, rain as f64)
}

/// Rivers on their way out of mountains and through dry land carry mud, those of old forests are dark
/// and clear. 0..1.
fn mud(world: &World, dir: DVec3, bare: f64, width_m: f64) -> f64 {
    let own = 1.3 * gradient3(dir * (world.params.tectonics.radius_m / ALIKE_M), 0x5117);
    (0.45 + own + 0.45 * bare).clamp(0.0, 1.0) * rg_tectonics::util::smoothstep(8.0, 160.0, width_m)
}

impl CloseUp {
    /// How much mud the river at a sample carries.
    pub(crate) fn mud_at(&self, world: &World, i: usize) -> f64 {
        let d = self.window.dir((i % self.window.n) as f64, (i / self.window.n) as f64);
        mud(world, d, bare(world, d, self.height_m[i]), RiverPoint::new(d, 0.0, self.drainage_km2[i]).width_m as f64)
    }
}

/// The colours of water in a photo. No river is as wide everywhere.
fn as_in_a_photo(world: &World, line: &[RiverPoint]) -> Vec<RiverPoint> {
    const CLEAR: [f64; 3] = [38.0, 66.0, 74.0];
    let radius_m = world.params.tectonics.radius_m;
    // Two readings of the climate do for the whole line.
    let (up, down) = (line[0], line[line.len() - 1]);
    let (dry_up, dry_down) = (bare(world, up.dir, up.height_m), bare(world, down.dir, down.height_m));
    let bend = bends(line, radius_m);
    (0..line.len())
        .map(|i| {
            let p = line[i];
            let t = i as f64 / (line.len() - 1) as f64;
            let wide = p.width_m as f64;
            // In an oxbow lake the mud has settled.
            let much = if p.kind == Kind::Oxbow { 0.12 } else { 1.0 } * mud(world, p.dir, dry_up + (dry_down - dry_up) * t, wide);
            let rgb = std::array::from_fn(|k| (CLEAR[k] + (MUDDY[k] - CLEAR[k]) * much).round() as u8);
            let wider = 1.0 + 0.35 * by_width(p.dir, radius_m, 6.0, wide, 0x5118) + 0.35 * bend[i].abs().min(0.6);
            RiverPoint { rgb, width_m: (wide * wider) as f32, ..p }
        })
        .collect()
}

/// Sand gathers on the inside of bends, where the water is slow.
fn sand_bars(world: &World, line: &[RiverPoint]) -> Vec<Vec<RiverPoint>> {
    /// From how sharp a bend on there is some, and from how wide a river, m.
    const BENDS: f64 = 0.10;
    const LEAST_M: f32 = 25.0;
    if line.iter().all(|p| p.width_m < LEAST_M) || line[0].kind == Kind::Oxbow {
        return Vec::new();
    }
    let radius_m = world.params.tectonics.radius_m;
    let bend = bends(line, radius_m);
    // The river's direction is read over about half its width to both sides.
    let along_m = lengths(line, 1.0 / radius_m);
    let near = |i: usize, m: f64| line[along_m.partition_point(|&a| a < along_m[i] + m).min(line.len() - 1)].dir;
    let whole_m = along_m[line.len() - 1];
    let mut out = Vec::new();
    let mut bar: Vec<RiverPoint> = Vec::new();
    for i in 1..line.len() {
        let p = line[i];
        let sandy = (0.55 + 0.9 * by_width(p.dir, radius_m, 20.0, p.width_m as f64, 0x5119)).clamp(0.0, 1.0);
        let much = (0.9 * sandy * rg_tectonics::util::smoothstep(BENDS, 0.45, bend[i].abs())) as f32;
        // Not in the mouth.
        let goes_on = along_m[i] + 6.0 * (p.width_m as f64) < whole_m && much > 0.04 && p.width_m >= LEAST_M && bar.last().is_none_or(|_| bend[i] * bend[i - 1] > 0.0);
        if goes_on {
            let half = 0.5 * p.width_m as f64;
            let along = (near(i, half) - near(i, -half)).normalize_or_zero();
            let left = p.dir.cross(along) * bend[i].signum();
            // It reaches from under the water to `much` widths beside it.
            let width_m = p.width_m * (0.3 + much);
            let by = 0.5 * (p.width_m as f64 + 2.0 * (much * p.width_m) as f64 - width_m as f64) / radius_m;
            bar.push(RiverPoint { dir: (p.dir + left * by).normalize(), width_m, seen_m: 1.2 * p.width_m, rgb: crate::beaches::SAND, kind: Kind::Sand, ..p });
        } else if !bar.is_empty() {
            let bar = std::mem::take(&mut bar);
            if bar.len() > 3 {
                out.push([&bar[..1], &bar, &bar[bar.len() - 1..]].concat());
            }
        }
    }
    out
}

/// Moves the first point by `by`, those after it less and less.
fn pull(line: &mut [RiverPoint], by: DVec3) {
    /// Over so many times that way.
    const EASED: f64 = 5.0;
    let far = lengths(line, EASED * by.length().max(1e-12));
    for (p, far) in line.iter_mut().zip(far) {
        p.dir = (p.dir + by * rg_tectonics::util::smoothstep(1.0, 0.0, far)).normalize();
    }
}

/// How far along the line each point is, in units of `unit` radians.
fn lengths(line: &[RiverPoint], unit: f64) -> Vec<f64> {
    let mut far = 0.0;
    (0..line.len())
        .map(|i| {
            far += if i > 0 { line[i].dir.distance(line[i - 1].dir) / unit } else { 0.0 };
            far
        })
        .collect()
}

/// Rivers with at least so much land above them are the same in the finest close-ups as in the one
/// around them.
const HOLD_KM2: f32 = rg_regional::closer::HOLD_KM2 as f32;

/// `own` rivers of the window `w` down to where they meet one of the `larger` ones, which take the
/// place of the largest of its own. Those are at most `aside_m` beside them.
fn up_to(own: Vec<Vec<RiverPoint>>, larger: &[Vec<RiverPoint>], w: &Window, aside_m: f64) -> Vec<Vec<RiverPoint>> {
    let side = aside_m / w.cell_m();
    let mut there = Pieces::new(side);
    for pair in larger.iter().flat_map(|l| l[1..l.len() - 1].windows(2)).filter(|p| p[0].area_km2 >= HOLD_KM2) {
        let (Some(from), Some(to)) = (w.place(pair[0].dir), w.place(pair[1].dir)) else { continue };
        if w.contains(from) || w.contains(to) {
            there.add(Piece { from, to, area_km2: pair[0].area_km2, width: pair[0].width_m as f64 / w.cell_m(), down: Some(pair[1]) });
        }
    }
    let mut out = Vec::new();
    for mut line in own {
        let last = line.len() - 2;
        // The first point that is in the water of a larger one, or beside it and as large itself, or
        // whose way on crosses it.
        let end = (1..=last).find_map(|k| {
            let p = w.place(line[k].dir)?;
            let gap = |of: &Piece| of.nearest(p).0 - BANK * of.width;
            let joins = line[k].area_km2 >= 0.8 * HOLD_KM2 || k == last;
            let reach = if joins { side } else { 0.0 };
            if let Some(of) = there.near(p, p, reach).filter(|of| gap(of) <= reach).min_by(|a, b| gap(a).total_cmp(&gap(b))) {
                let (far, on) = of.nearest(p);
                let t = (gap(of) / far.max(1e-9)).clamp(0.0, 1.0);
                return Some((k, (p.0 + (on.0 - p.0) * t, p.1 + (on.1 - p.1) * t), of.down));
            }
            let q = if k < last { w.place(line[k + 1].dir)? } else { return None };
            there.near(p, q, 0.0).find_map(|of| Some((k, meanders::crossing(p, q, of.from, of.to)?, of.down)))
        });
        if let Some((k, at, down)) = end {
            line.truncate(k + 1);
            line.push(RiverPoint { dir: w.dir(at.0, at.1), ..line[k] });
            line.extend(down);
        }
        if line.len() > 5 {
            out.push(line);
        }
    }
    out
}

/// Where a stream cut off at the seam flows into a larger river of another close-up: two points, the
/// second only for the direction.
fn beside(lines: &[(usize, Vec<RiverPoint>)], all: &[Arc<CloseUp>], e: usize, radius_m: f64) -> Option<[RiverPoint; 2]> {
    /// In samples of the coarser one. Nearer than for the same river: it is a guess.
    const REACH: f64 = 8.0;
    let (k, line) = &lines[e];
    let end = line[line.len() - 2];
    let mut found: Option<(f64, usize, usize)> = None;
    for (l, (j, other)) in lines.iter().enumerate().filter(|(_, (j, _))| j != k) {
        let reach = REACH * all[*k].window.cell_m().max(all[*j].window.cell_m()) / radius_m;
        for (i, p) in other[1..other.len() - 2].iter().enumerate().filter(|(_, p)| p.area_km2 > end.area_km2) {
            let far = p.dir.distance(end.dir);
            if far < reach && found.is_none_or(|f| far < f.0) {
                found = Some((far, l, i + 1));
            }
        }
    }
    let (far, l, i) = found?;
    let river = &lines[l].1;
    // Not straight across, but down the river, about as far as it is away.
    let on = (i..river.len() - 2).find(|&m| river[m].dir.distance(river[i].dir) >= far).unwrap_or(river.len() - 3);
    Some([river[on], river[on + 1]])
}

/// Straight lines on one window are straight on the other, so two squares are apart exactly when
/// one side of either of them has the other square wholly beyond it.
pub fn touch(a: &Window, b: &Window) -> bool {
    if a.centre.dot(b.centre) < 0.5 {
        return false;
    }
    let beyond = |a: &Window, b: &Window| {
        let last = |w: &Window| (w.n - 1) as f64;
        let corners = [(0.0, 0.0), (last(b), 0.0), (0.0, last(b)), (last(b), last(b))].map(|(x, y)| a.place(b.dir(x, y)));
        let Some(c) = corners.into_iter().collect::<Option<Vec<_>>>() else { return true };
        let all = |f: &dyn Fn((f64, f64)) -> bool| c.iter().all(|&p| f(p));
        all(&|p| p.0 < 0.0) || all(&|p| p.1 < 0.0) || all(&|p| p.0 > last(a)) || all(&|p| p.1 > last(a))
    };
    !(beyond(a, b) || beyond(b, a))
}

/// Bake one. The world doesn't change; push the result to `World::close_ups`. None if stopped.
pub fn make(world: &World, prepared: &Preparation, window: Window, on: &dyn Fn(Progress) -> bool) -> Option<CloseUp> {
    make_with_first(world, prepared, window, on, None)
}

/// [`make`], which also hands over a rough version when about a third of the time has passed: the same
/// valleys, without the small ones. The finest close-ups come without one.
pub fn make_with_first(world: &World, prepared: &Preparation, window: Window, on: &dyn Fn(Progress) -> bool, first: Option<&dyn Fn(CloseUp)>) -> Option<CloseUp> {
    assert!(window.n == SAMPLES && window.radius_m == world.params.tectonics.radius_m, "not a window for a close-up of this world");
    bake(world, prepared, window, world.params.shape, parent(world, &window), on, first)
}

/// One to try a shape of the land out on: with any number of samples, never a part of the world.
pub fn preview(world: &World, prepared: &Preparation, window: Window, shape: LandShape, on: &dyn Fn(Progress) -> bool) -> Option<CloseUp> {
    bake(world, prepared, window, shape, None, on, None)
}

/// The size of the finest ones, km. They need one of the others around them ([`parent`]).
pub const FINEST_KM: f64 = 50.0;

/// The close-up that a finer one takes its land from: the finest that has all of it, with all its
/// own detail.
fn parent<'a>(world: &'a World, w: &Window) -> Option<&'a CloseUp> {
    holder(world.close_ups.iter().map(|c| &c.window), w).map(|k| &*world.close_ups[k])
}

/// Which of several windows that is.
pub fn holder<'a>(all: impl Iterator<Item = &'a Window>, w: &Window) -> Option<usize> {
    all.enumerate().filter(|(_, of)| can_hold(of, w)).min_by(|a, b| a.1.size_m.total_cmp(&b.1.size_m)).map(|x| x.0)
}

/// Whether a window of the finest size, as far as it shows its own detail, lies where this one shows
/// all of its own.
pub fn can_hold(of: &Window, w: &Window) -> bool {
    let last = (of.n - 1) as f64;
    let clear = |(x, y): (f64, f64)| x.min(y).min(last - x).min(last - y) > rg_geo::window::FADES * last;
    let (from, to) = (0.1 * (w.n - 1) as f64, 0.9 * (w.n - 1) as f64);
    let corners = [(from, from), (to, from), (from, to), (to, to)];
    is_finest(w) && !is_finest(of) && corners.iter().all(|&(x, y)| of.place(w.dir(x, y)).is_some_and(clear))
}

pub fn is_finest(w: &Window) -> bool {
    w.size_m <= FINEST_KM * 1000.0
}

/// A finer one inside `of`: the same land, with what was too small to be in it.
fn inside(planet: &Planet, of: &CloseUp, window: Window, on: &dyn Fn(u32, u32) -> bool) -> Option<Bake> {
    let river = |p: &RiverPoint| (p.dir, p.height_m as f64, p.area_km2 as f64);
    let coarse = rg_regional::Coarse {
        window: of.window,
        height_m: &of.height_m,
        lake_level_m: &of.lake_level_m,
        sea: of.water.iter().map(|w| *w != Water::None).collect(),
        fjord: of.water.iter().map(|w| *w == Water::Fjord).collect(),
        drainage_km2: &of.drainage_km2,
        receiver: &of.receiver,
        rivers: of.rivers().iter().map(|l| l[1..l.len() - 1].iter().map(river).collect()).collect(),
        least_km2: of.least_river_km2() as f64,
        shape: of.shape,
    };
    rg_regional::closer(planet, &coarse, &window, on)
}

/// [`make`] at any number of samples. `of`: the one around it, if it is a finest one. It has the shape
/// of that.
fn bake(world: &World, prepared: &Preparation, window: Window, shape: LandShape, of: Option<&CloseUp>, on: &dyn Fn(Progress) -> bool, first: Option<&dyn Fn(CloseUp)>) -> Option<CloseUp> {
    let hydrology = world.hydrology.as_ref()?;
    let erosion = erosion_params(&world.params);
    let planet = Planet::new(planet_input(world, hydrology, &prepared.history, prepared.ice_line_m.as_ref(), &erosion));
    let on = |step, steps| on(Progress { stage: Stage::CloseUp, step, steps });
    let id = world.close_ups.iter().map(|c| c.id + 1).max().unwrap_or(0);
    if let Some(of) = of {
        return Some(CloseUp { shape: of.shape, ..CloseUp::new(id, inside(&planet, of, window, &on)?) });
    }
    // (The finest ones have deltas and bends from the one around them.)
    let whole = |b| {
        let mut c = CloseUp { shape, ..CloseUp::new(id, b) };
        c.build_deltas(world.params.tectonics.seed);
        c.round();
        c
    };
    let hand_over = |b| {
        if let Some(first) = first {
            first(whole(b));
        }
    };
    let first = first.is_some().then_some(&hand_over as &dyn Fn(rg_regional::Bake));
    Some(whole(rg_regional::bake_with_first(&planet, &window, &BakeParams { shape, ..Default::default() }, &on, first)?))
}

/// The surface as the app shows it: the planet with its close-ups in place.
/// ([`crate::terrain_sampler`] is the planet alone.)
pub fn display_sampler(world: &World) -> TerrainSampler {
    let patch = |c: &Arc<CloseUp>| Patch::new(c.window, (0..c.height_m.len()).map(|i| c.top_m(i)).collect());
    TerrainSampler { patches: Arc::new(world.close_ups.iter().map(patch).collect()), ..crate::terrain_sampler(world) }
}

pub fn windows(world: &World) -> Vec<Window> {
    world.close_ups.iter().map(|c| c.window).collect()
}

/// The planet's fjords as `fjords::fjord_lines` gives them, less what a close-up shows with its own.
pub fn without_own_fjords(world: &World, lines: Vec<(DVec3, Vec<FjordPoint>)>) -> Vec<(DVec3, Vec<FjordPoint>)> {
    if world.close_ups.is_empty() {
        return lines;
    }
    let mut out = Vec::new();
    for (mouth, line) in lines {
        // At its very edge a close-up fades into the globe: there both are drawn.
        let stays = |p: &FjordPoint| !world.close_ups.iter().any(|c| c.has_own_fjords(p) && !c.at_edge(p.dir));
        let line = with_ends(line, &stays);
        // The first and last point are guides.
        let mut k = 1;
        while k + 1 < line.len() {
            let run = line[k..line.len() - 1].iter().take_while(|p| stays(p)).count();
            if run >= 2 {
                out.push((mouth, line[k - 1..=k + run].to_vec()));
            }
            k += run + 1;
        }
    }
    out
}

/// `line` with a point more on both sides of every place where `stays` changes.
fn with_ends(line: Vec<FjordPoint>, stays: &dyn Fn(&FjordPoint) -> bool) -> Vec<FjordPoint> {
    let mut out = vec![line[0]];
    for pair in line.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let at = |t: f64| {
            let mix = |p: f64, q: f64| p + (q - p) * t;
            FjordPoint { dir: a.dir.lerp(b.dir, t).normalize(), height_m: mix(a.height_m, b.height_m), half_m: mix(a.half_m, b.half_m), depth_m: mix(a.depth_m, b.depth_m), fades: false }
        };
        if stays(&a) != stays(&b) {
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..8 {
                let mid = 0.5 * (lo + hi);
                if stays(&at(mid)) == stays(&a) { lo = mid } else { hi = mid }
            }
            out.extend([at(lo), at(hi)]);
        }
        out.push(b);
    }
    out
}

/// How far apart the bends of a river on a plain are, and how far they reach to each side, in samples.
const BEND_SAMPLES: f64 = 16.0;
const WANDER_SAMPLES: f64 = 7.0;
/// The same in a shallow valley, where it only winds a little.
const VALLEY_BEND_SAMPLES: f64 = 10.0;
const VALLEY_WANDER_SAMPLES: f64 = 2.2;
/// How often its line is smoothed, and how high above the water the ground below it may be, m.
const SMOOTHINGS: u32 = 40;
/// The last ones, which only round corners.
const ROUNDING: u32 = 4;
const FLOOR_M: f32 = 35.0;

/// Averages over squares of `2 r + 1` samples a side, cut off at the edge.
pub(crate) fn box_mean(n: usize, v: &[f64], r: usize) -> Vec<f64> {
    // Along rows, turned around, twice.
    let turn = |v: &[f64]| {
        let rows = rg_tectonics::util::par_map_heavy(n, |y| {
            let row = &v[y * n..(y + 1) * n];
            let mut upto = vec![0.0; n + 1];
            (0..n).for_each(|x| upto[x + 1] = upto[x] + row[x]);
            (0..n).map(|x| (x.saturating_sub(r), (x + r + 1).min(n))).map(|(a, b)| (upto[b] - upto[a]) / (b - a) as f64).collect::<Vec<_>>()
        });
        (0..n * n).map(|i| rows[i % n][i / n]).collect::<Vec<_>>()
    };
    turn(&turn(v))
}

/// One point of a close-up's river, for drawing.
#[derive(Clone, Copy, Debug)]
pub struct RiverPoint {
    pub dir: DVec3,
    pub height_m: f32,
    pub area_km2: f32,
    /// How wide the water is there.
    pub width_m: f32,
    /// It shows where a pixel covers fewer metres than this: rivers further apart are seen from
    /// further off.
    pub seen_m: f32,
    /// What it looks like in a photo, sRGB (from [`rivers`] only).
    pub rgb: [u8; 3],
    pub kind: Kind,
}

/// What a line of [`RiverPoint`]s is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    River,
    /// The last point of a river, in the open sea: there the water of both is mixed.
    Mouth,
    /// A loop that the river has left behind.
    Oxbow,
    /// Sand on the inside of a bend (from [`rivers`] only).
    Sand,
}

/// How wide a river with so much land behind it is.
pub(crate) fn river_width_m(area_km2: f32) -> f32 {
    1.5 * area_km2.sqrt()
}

impl RiverPoint {
    pub(crate) fn new(dir: DVec3, height_m: f32, area_km2: f32) -> Self {
        // Widths of real rivers: about 50 m with 1,000 km² of land, 1.5 km with a million. Rivers with
        // an area A lie about its root apart; 25 pixels between them look right.
        let root_km = area_km2.sqrt();
        Self { dir, height_m, area_km2, width_m: river_width_m(area_km2), seen_m: 1000.0 / 25.0 * root_km, rgb: [0; 3], kind: Kind::River }
    }
}

/// Where the rivers are drawn, in samples.
struct Drawn {
    /// Each sample.
    at: Vec<Place>,
    /// The bends on the way to the next sample, for the larger rivers.
    between: BTreeMap<u32, Vec<Place>>,
    /// With the sample of the river that they lie beside.
    oxbows: Vec<(u32, Oxbow)>,
}

/// A point of a river, `at` in samples.
#[derive(Clone, Copy)]
struct Spot {
    at: Place,
    height_m: f32,
    area_km2: f32,
    /// So many times as wide as usual.
    wider: f32,
    /// Of an arm in a delta.
    arm: bool,
}

/// Points much closer together than the river is wide make its banks ragged: it gets a smooth line
/// there, with fewer. Both ends stay. `wide`: in samples.
fn even_out(line: &mut Vec<Spot>, wide: &dyn Fn(&Spot) -> f64) {
    /// Points are at least so many widths apart.
    const APART: f64 = 0.4;
    let apart = |a: &Spot, b: &Spot| (a.at.0 - b.at.0).hypot_det(a.at.1 - b.at.1);
    let last = line.len() - 1;
    let close: Vec<f64> = (0..=last).map(|k| if k == 0 || k == last { 0.0 } else { wide(&line[k]) / (0.5 * (apart(&line[k - 1], &line[k]) + apart(&line[k], &line[k + 1]))).max(0.05) }).collect();
    let most = close.iter().copied().fold(0.0, f64::max);
    if most < 1.0 / APART {
        return;
    }
    for pass in 0..(0.35 * most * most).min(80.0) as usize {
        let old = line.clone();
        for k in (1..last).filter(|&k| close[k] > 1.0 / APART && 0.35 * close[k] * close[k] > pass as f64) {
            let (a, b, c) = (old[k - 1].at, old[k].at, old[k + 1].at);
            line[k].at = (0.25 * a.0 + 0.5 * b.0 + 0.25 * c.0, 0.25 * a.1 + 0.5 * b.1 + 0.25 * c.1);
        }
    }
    let mut kept = line[0];
    let end = line[last];
    let mut k = 0;
    line.retain(|s| {
        k += 1;
        let keep = k == 1 || k == last + 1 || (apart(&kept, s) >= APART * wide(s) && apart(s, &end) >= APART * wide(s));
        if keep {
            kept = *s;
        }
        keep
    });
}

/// Corners of wide rivers with few points show at their banks: they are cut, twice.
fn round_corners(line: &mut Vec<Spot>, wide: &dyn Fn(&Spot) -> f64) {
    for _ in 0..2 {
        let old = std::mem::take(line);
        for (k, s) in old.iter().enumerate() {
            let far = |o: &Spot| (o.at.0 - s.at.0).hypot_det(o.at.1 - s.at.1) > 0.3 * wide(s);
            if k == 0 || k + 1 == old.len() || wide(s) < 1.0 || !far(&old[k - 1]) || !far(&old[k + 1]) {
                line.push(*s);
                continue;
            }
            line.extend([&old[k - 1], &old[k + 1]].map(|o| Spot { at: (0.75 * s.at.0 + 0.25 * o.at.0, 0.75 * s.at.1 + 0.25 * o.at.1), ..*s }));
        }
    }
}

/// Pieces of rivers, looked up by place.
struct Pieces {
    /// Side of the squares, in samples.
    side: f64,
    squares: BTreeMap<(i32, i32), Vec<Piece>>,
}

#[derive(Clone, Copy)]
struct Piece {
    from: Place,
    to: Place,
    area_km2: f32,
    /// In samples.
    width: f64,
    /// Its lower end.
    down: Option<RiverPoint>,
}

/// Smaller rivers end so far inside a bigger one, as a share of its width from the middle: just
/// behind its bank.
const BANK: f64 = 0.4;

impl Pieces {
    fn new(side: f64) -> Self {
        Self { side, squares: BTreeMap::new() }
    }

    /// The squares between two places and `more` around them.
    fn over(&self, a: Place, b: Place, more: f64) -> impl Iterator<Item = (i32, i32)> + use<> {
        let side = self.side;
        let of = move |v: f64| (v / side).floor() as i32;
        let (x, y) = ((of(a.0.min(b.0) - more), of(a.0.max(b.0) + more)), (of(a.1.min(b.1) - more), of(a.1.max(b.1) + more)));
        (y.0..=y.1).flat_map(move |v| (x.0..=x.1).map(move |u| (v, u)))
    }

    fn add(&mut self, p: Piece) {
        self.over(p.from, p.to, BANK * p.width).for_each(|q| self.squares.entry(q).or_default().push(p));
    }

    fn near(&self, a: Place, b: Place, more: f64) -> impl Iterator<Item = &Piece> {
        self.over(a, b, more).filter_map(|q| self.squares.get(&q)).flatten()
    }

    /// Whether a place is in the water of a river bigger than this.
    fn in_water(&self, at: Place, area_km2: f32) -> bool {
        self.near(at, at, 0.0).any(|p| p.area_km2 > area_km2 && p.nearest(at).0 < BANK * p.width)
    }
}

impl Piece {
    /// How far away it is, and the place on it that is nearest.
    fn nearest(&self, at: Place) -> (f64, Place) {
        let (dx, dy) = (self.to.0 - self.from.0, self.to.1 - self.from.1);
        let t = (((at.0 - self.from.0) * dx + (at.1 - self.from.1) * dy) / (dx * dx + dy * dy).max(1e-12)).clamp(0.0, 1.0);
        let on = (self.from.0 + dx * t, self.from.1 + dy * t);
        ((on.0 - at.0).hypot_det(on.1 - at.1), on)
    }
}

/// Where the bends of a bigger river have come across a smaller one, that ends there. Also gives all
/// that is left, to look up.
fn end_at_bigger(mut lines: Vec<Vec<Spot>>, cell_m: f64) -> (Vec<Vec<Spot>>, Pieces) {
    let mut order: Vec<usize> = (0..lines.len()).collect();
    let size = |l: &[Spot]| l[l.len() - 1].area_km2;
    order.sort_by(|&a, &b| size(&lines[b]).total_cmp(&size(&lines[a])).then(a.cmp(&b)));
    let mut there = Pieces::new(4.0);
    for l in order {
        let line = &mut lines[l];
        // The arm of a delta starts in the water of its river: from its bank on.
        let out = line.iter().position(|s| !there.in_water(s.at, s.area_km2)).unwrap_or(line.len());
        line.drain(..out.saturating_sub(1));
        let cut = ((out > 0) as usize..line.len() - 1).find_map(|k| {
            let (a, b) = (line[k], line[k + 1]);
            if there.in_water(b.at, a.area_km2) {
                return Some((k, b));
            }
            there.near(a.at, b.at, 0.0).filter(|p| p.area_km2 > a.area_km2).find_map(|p| meanders::crossing(a.at, b.at, p.from, p.to)).map(|at| (k, Spot { at, ..a }))
        });
        if let Some((k, end)) = cut {
            line.truncate(k + 1);
            line.push(end);
        }
        if out > 0 && line.len() < 3 {
            line.clear();
        }
        for pair in line.windows(2) {
            let width = RiverPoint::new(DVec3::X, 0.0, pair[0].area_km2).width_m as f64 / cell_m;
            there.add(Piece { from: pair[0].at, to: pair[1].at, area_km2: pair[0].area_km2, width, down: None });
        }
    }
    lines.retain(|l| l.len() > 1);
    (lines, there)
}

/// Oxbow lakes show where a pixel covers fewer metres than so many widths of their river.
const OXBOW_SEEN: f32 = 1.5;

/// Rivers with less land than this many samples aren't drawn at any zoom.
const RIVER_SAMPLES: f64 = 300.0;
/// Nor those with less land than this: on wet plains the finest squares were full of creeks side by side.
const LEAST_RIVER_KM2: f64 = 4.0;
/// Nor are streams with fewer samples than this that flow into another.
const SHORTEST: usize = 12;

impl CloseUp {
    /// Values are rounded to the file's steps here, so a world is the same before and after saving.
    fn new(id: u32, b: Bake) -> Self {
        let water = |i: usize| match b.height_m[i] <= 0.0 && !b.lake_level_m[i].is_finite() {
            true if b.fjord[i] => Water::Fjord,
            true => Water::Sea,
            false => Water::None,
        };
        let mut c = Self {
            water: (0..b.height_m.len()).map(water).collect(),
            id,
            kept: true,
            window: b.window,
            band_m: b.band_m,
            made_by: MADE_BY,
            shape: LandShape::default(),
            height_m: b.height_m,
            lake_level_m: b.lake_level_m,
            drainage_km2: b.drainage_km2,
            receiver: b.receiver,
        };
        c.round();
        c
    }

    fn round(&mut self) {
        let c = self;
        let steps = Steps::of(c);
        c.height_m.iter_mut().for_each(|h| *h = steps.metres(steps.code(*h)));
        c.lake_level_m.iter_mut().filter(|l| l.is_finite()).for_each(|l| *l = steps.metres(steps.code(*l)));
        c.drainage_km2.iter_mut().for_each(|a| *a = area(area_code(*a)));
    }

    /// What stands there: the ground, or the water of a lake. At sea the sea floor.
    pub fn top_m(&self, i: usize) -> f32 {
        // (`max` takes the number where the other is NaN.)
        self.height_m[i].max(self.lake_level_m[i])
    }

    pub fn is_lake(&self, i: usize) -> bool {
        self.lake_level_m[i] > self.height_m[i]
    }

    pub fn is_fjord(&self, i: usize) -> bool {
        self.water[i] == Water::Fjord
    }

    pub fn is_sea(&self, i: usize) -> bool {
        self.water[i] != Water::None
    }

    /// A layer's colours, RGBA8, `n × n`. `people`: from [`crate::alive::as_drawn`], for the layers
    /// that show whose land it is.
    pub fn paint(&self, world: &World, layer: Layer, people: Option<&Alive>) -> Vec<u8> {
        let lakes: Vec<bool> = (0..self.height_m.len()).map(|i| self.is_lake(i)).collect();
        if layer != Layer::Satellite {
            return layers::paint_window(world, layer, people, &self.window, &self.height_m, &lakes);
        }
        self.sandy(world)
    }

    /// The Satellite layer without its beaches.
    pub(crate) fn satellite(&self, world: &World) -> Vec<u8> {
        let lakes: Vec<bool> = (0..self.height_m.len()).map(|i| self.is_lake(i)).collect();
        // Fjords are deep, but they look like the coastal water they open into, as the planet's do.
        let of = |i: usize| if self.water[i] == Water::Fjord { self.height_m[i].max(-60.0) } else { self.height_m[i] };
        let heights: Vec<f32> = (0..self.height_m.len()).map(of).collect();
        let mut rgba = layers::paint_window(world, Layer::Satellite, None, &self.window, &heights, &lakes);
        self.vary(&mut rgba);
        rgba
    }

    /// The climate gives wide country a single colour. From the air it has patches: denser and thinner
    /// growth, darker where it is damp, paler on dry rises. In the
    /// same places on every close-up; none where the window fades into the planet.
    fn vary(&self, rgba: &mut [u8]) {
        /// Patches from so wide to so narrow, m, and how much each kind changes the brightness.
        const WIDEST_M: f64 = 14_000.0;
        const NARROWEST_M: f64 = 220.0;
        const PATCHES: f64 = 0.20;
        const RISES: f64 = 0.07;
        /// Ground this far around counts for what is a rise and what a hollow, m.
        const AROUND_M: f64 = 1_200.0;
        let (n, cell_m) = (self.window.n, self.window.cell_m());
        let heights: Vec<f64> = (0..n * n).map(|i| self.top_m(i) as f64).collect();
        let around = (AROUND_M / cell_m).max(1.0) as usize;
        let mean = box_mean(n, &heights, around);
        let rise: Vec<f64> = heights.iter().zip(&mean).map(|(h, m)| h - m).collect();
        let rough = box_mean(n, &rise.iter().map(|r| r.abs()).collect::<Vec<_>>(), around);
        let varied = rg_tectonics::util::par_map(n * n, |i| {
            let old = [rgba[4 * i], rgba[4 * i + 1], rgba[4 * i + 2]];
            if self.is_sea(i) || self.is_lake(i) {
                return old;
            }
            let d = self.window.dir((i % n) as f64, (i / n) as f64) * self.window.radius_m;
            let (mut sum, mut norm, mut wave, mut much, mut octave) = (0.0, 0.0, WIDEST_M, 1.0, 0);
            while wave >= NARROWEST_M.max(2.5 * cell_m) {
                sum += much * gradient3(d / wave, 0x6E33 + octave);
                norm += much;
                (wave, much, octave) = (0.5 * wave, 0.8 * much, octave + 1);
            }
            let patch = (2.4 * sum / norm).clamp(-1.0, 1.0);
            // On plains a few metres count as much as a hundred in the mountains.
            let up = (rise[i] / (2.0 * rough[i] + 3.0)).clamp(-1.0, 1.0);
            // Snow and pale desert show little of it.
            let colour = old.map(|c| c as f64);
            let bright = (colour[0] + colour[1] + colour[2]) / 765.0;
            let edge = (self.window.from_edge(i) as f64 / (0.12 * n as f64)).min(1.0);
            let share = edge * (1.0 - bright).powi_det(2);
            let dry = share * (PATCHES * patch + RISES * up);
            // Drier is brighter, and more yellow than green.
            [(colour[0], 1.6), (colour[1], 1.0), (colour[2], 0.8)].map(|(c, k)| (c * (1.0 + k * dry)).round().clamp(0.0, 255.0) as u8)
        });
        varied.iter().enumerate().for_each(|(i, c)| rgba[4 * i..4 * i + 3].copy_from_slice(c));
    }

    fn at_edge(&self, dir: DVec3) -> bool {
        let last = (self.window.n - 1) as f64;
        self.window.place(dir).is_none_or(|(x, y)| x.min(y).min(last - x).min(last - y) < 0.015 * last)
    }

    /// Whether its own fjords take the place of the planet's there. They bend away from the coarse
    /// lines (not at the edge of the window), and end earlier.
    fn has_own_fjords(&self, p: &FjordPoint) -> bool {
        let last = (self.window.n - 1) as f64;
        let inside = |(x, y): (f64, f64)| x.min(y).min(last - x).min(last - y) / last;
        let bends = self.made_by >= 9 && self.window.place(p.dir).is_some_and(|at| inside(at) > 0.06);
        bends || self.has_fjord_near(p.dir, p.half_m)
    }

    fn has_fjord_near(&self, dir: DVec3, reach_m: f64) -> bool {
        let Some((x, y)) = self.window.place(dir).filter(|&at| self.window.contains(at)) else { return false };
        let n = self.window.n;
        // At least a few samples: its fjord needn't be in quite the same place.
        let r = (reach_m / self.window.cell_m()).max(3.0);
        let range = |v: f64| ((v - r).max(0.0) as usize)..=((v + r) as usize).min(n - 1);
        range(y).any(|j| range(x).any(|i| self.water[j * n + i] == Water::Fjord))
    }

    /// What the renderer lights: slope towards the window's east and north (m per m), height (m),
    /// and 1 on water, 0 on land. On land and lakes the slope of what stands there, at sea that of
    /// the floor.
    pub fn relief(&self) -> Vec<[f32; 4]> {
        let n = self.window.n;
        let cell = self.window.cell_m() as f32;
        rg_tectonics::util::par_map(n * n, |i| {
            let sea = self.is_sea(i);
            let at = |x: usize, y: usize| {
                let k = y * n + x;
                if sea { self.height_m[k].min(0.0) } else { self.top_m(k).max(0.0) }
            };
            let (x, y) = (i % n, i / n);
            let (l, r, t, b) = (x.saturating_sub(1), (x + 1).min(n - 1), y.saturating_sub(1), (y + 1).min(n - 1));
            [(at(r, y) - at(l, y)) / ((r - l) as f32 * cell), (at(x, t) - at(x, b)) / ((b - t) as f32 * cell), self.top_m(i), (sea || self.is_lake(i)) as u8 as f32]
        })
    }

    /// The rivers as lines from their springs down to a bigger river, a lake, the sea or the edge.
    /// As with the planet's (`river_lines`) the first and last point of each only give the direction
    /// there.
    pub fn rivers(&self) -> Vec<Vec<RiverPoint>> {
        self.waters().0
    }

    /// Its rivers and the oxbow lakes beside them.
    pub fn waters(&self) -> (Vec<Vec<RiverPoint>>, Vec<Vec<RiverPoint>>) {
        let n = self.window.n;
        let river = |i: usize| self.is_river(i);
        let donor = self.donors(&river);
        let drawn = self.curves(&donor, &river);
        let spot = |i: usize, size_of: usize| Spot { at: drawn.at[i], height_m: self.top_m(i).max(0.0), area_km2: self.drainage_km2[size_of], wider: 1.0, arm: false };
        // Water that leaves the window runs along its edge. A river that has both ends there is only that.
        let edge = |i: usize| (i % n).min(i / n).min(n - 1 - i % n).min(n - 1 - i / n);
        let near = |a: usize, b: usize| (a % n).abs_diff(b % n).max((a / n).abs_diff(b / n)) < 12;
        let only_edge = |a: usize, b: usize| edge(a) < 4 && edge(b) < 4 && near(a, b);
        let mut lines = Vec::new();
        for spring in (0..n * n).filter(|&i| river(i) && donor[i] == u32::MAX) {
            let mut line = vec![spot(spring, spring)];
            let (mut i, mut samples) = (spring, 1);
            let early = self.joins_early(spring, &donor, &river);
            loop {
                if let Some((_, there)) = early.filter(|e| e.0 == i) {
                    line.push(spot(there, i));
                    break;
                }
                let next = self.receiver[i] as usize;
                let here = spot(i, i);
                line.extend(drawn.between.get(&(i as u32)).into_iter().flatten().map(|&at| Spot { at, ..here }));
                // Where it joins a bigger one it still has its own size.
                line.push(spot(next, i));
                samples += 1;
                if !river(next) || donor[next] != i as u32 {
                    break;
                }
                i = next;
            }
            // Short stubs along every stream would look like thorns.
            let stub = samples + 2 < SHORTEST && river(self.receiver[i] as usize);
            if !stub && !only_edge(spring, i) {
                lines.push(line);
            }
        }
        let point = |s: &Spot| {
            let p = RiverPoint::new(self.window.dir(s.at.0, s.at.1), s.height_m, s.area_km2);
            RiverPoint { width_m: s.wider * p.width_m, ..p }
        };
        let ends = |line: Vec<RiverPoint>| [&line[..1], &line, &line[line.len() - 1..]].concat();
        let lines = self.split(lines);
        let (mut lines, there) = end_at_bigger(lines, self.window.cell_m());
        self.drop_loose_arms(&mut lines);
        let river = |l: &Vec<Spot>| {
            let mut line: Vec<RiverPoint> = l.iter().map(point).collect();
            let last = line.len() - 1;
            if self.in_open_sea(l[last].at) {
                line[last].kind = Kind::Mouth;
            }
            ends(line)
        };
        let rivers = lines.iter().map(river).collect();
        let oxbow = |(i, o): &(u32, Oxbow)| {
            let river = spot(*i as usize, *i as usize);
            let line = o.line.iter().map(|&at| point(&Spot { at, ..river }));
            // They fill up from the banks.
            ends(line.map(|p| RiverPoint { width_m: p.width_m * (0.85 - 0.5 * o.age) as f32, seen_m: OXBOW_SEEN * p.width_m, kind: Kind::Oxbow, ..p }).collect())
        };
        let dry = |o: &&(u32, Oxbow)| !o.1.line.iter().any(|&p| there.in_water(p, 0.0));
        (rivers, drawn.oxbows.iter().filter(dry).map(oxbow).collect())
    }

    fn in_open_sea(&self, at: Place) -> bool {
        let n = self.window.n;
        self.water[(at.1.round() as usize).min(n - 1) * n + (at.0.round() as usize).min(n - 1)] == Water::Sea
    }

    /// An arm of a delta may have ended in another one that was cut short: it goes, and so on.
    fn drop_loose_arms(&self, lines: &mut Vec<Vec<Spot>>) {
        let cell_m = self.window.cell_m();
        loop {
            let loose = (0..lines.len()).find(|&l| {
                let end = lines[l][lines[l].len() - 1];
                // (To the nearest point of another line, which can be a while from the next one.)
                let meets = |o: &Vec<Spot>| o.windows(2).any(|p| {
                    let ((ax, ay), (bx, by)) = (p[0].at, p[1].at);
                    let long = ((bx - ax) * (bx - ax) + (by - ay) * (by - ay)).max(1e-12);
                    let t = (((end.at.0 - ax) * (bx - ax) + (end.at.1 - ay) * (by - ay)) / long).clamp(0.0, 1.0);
                    let far = (ax + t * (bx - ax) - end.at.0).hypot_det(ay + t * (by - ay) - end.at.1);
                    far < 0.5 + 0.6 * RiverPoint::new(DVec3::X, 0.0, p[0].area_km2).width_m as f64 / cell_m
                });
                end.arm && !self.in_open_sea(end.at) && !(0..lines.len()).any(|o| o != l && meets(&lines[o]))
            });
            let Some(l) = loose else { return };
            lines.remove(l);
        }
    }

    /// Large rivers in arms before the sea, and all of them wider where they meet it.
    fn split(&self, mut lines: Vec<Vec<Spot>>) -> Vec<Vec<Spot>> {
        /// Most of them open like a funnel, over so many of their widths and to so many times that.
        const FUNNEL: (f64, f32) = (7.0, 0.8);
        const FADE: f64 = 1.2;
        let cell_m = self.window.cell_m();
        let wide = |s: &Spot| RiverPoint::new(DVec3::X, 0.0, s.area_km2).width_m as f64 / cell_m;
        let mut arms: Vec<Vec<Spot>> = Vec::new();
        for l in 0..lines.len() {
            let line = &lines[l];
            let end = line[line.len() - 1];
            if !self.in_open_sea(end.at) {
                continue;
            }
            // An arm ends where it meets another large river, or its own again. Creeks end at the arm.
            let taken = |p: Place| lines.iter().any(|o| o.iter().any(|s| s.area_km2 > 0.1 * end.area_km2 && (s.at.0 - p.0).hypot_det(s.at.1 - p.1) < 0.5 + 0.5 * wide(s)));
            let mut new = self.arms(&line.iter().map(|s| s.at).collect::<Vec<_>>(), end.area_km2, 2.0 + 1.5 * wide(&end), &taken);
            new.sort_by_key(|a| a.0);
            let mut own = line.clone();
            // What the river keeps is 1, and no arm has more.
            let mut left = 1.0 + new.iter().map(|a| a.2).sum::<f32>();
            let whole = end.area_km2 / left;
            for (from, arm, share) in new {
                let there = Spot { area_km2: whole * share, arm: true, ..line[from] };
                arms.push(arm.iter().map(|&at| Spot { at, ..there }).collect());
                left -= share;
                own[from + 1..].iter_mut().for_each(|s| s.area_km2 = whole * left);
            }
            lines[l] = own;
        }
        lines.extend(arms);
        lines.iter_mut().for_each(|l| even_out(l, &wide));
        lines.iter_mut().for_each(|l| round_corners(l, &wide));
        for line in &mut lines {
            let end = line[line.len() - 1].at;
            if self.in_open_sea(end) {
                let over = (FUNNEL.0 * wide(&line[line.len() - 1])).max(3.0);
                for s in line.iter_mut() {
                    let far = (s.at.0 - end.0).hypot_det(s.at.1 - end.1);
                    s.wider = 1.0 + FUNNEL.1 * rg_tectonics::util::smoothstep(over, 0.0, far) as f32;
                }
                // The last piece fades out: about as long as the river is wide.
                let fade = FADE * wide(&line[line.len() - 1]);
                line.retain(|s| s.at == end || (s.at.0 - end.0).hypot_det(s.at.1 - end.1) > fade);
            }
        }
        lines
    }

    /// On a grid a stream can run right beside the bigger river for a while before they meet. From
    /// which sample it goes straight over to which one of the bigger river instead.
    fn joins_early(&self, spring: usize, donor: &[u32], river: &dyn Fn(usize) -> bool) -> Option<(usize, usize)> {
        /// So close for at most so far, in samples, and at least so many metres of both.
        const BESIDE: (usize, f64) = (2, 260.0);
        const LONG: (usize, f64) = (60, 6_000.0);
        let (n, cell_m) = (self.window.n, self.window.cell_m());
        let samples = |(least, m): (usize, f64)| least.max((m / cell_m) as usize);
        let (beside, long) = (samples(BESIDE), samples(LONG));
        let mut own = vec![spring];
        let meet = loop {
            let i = own[own.len() - 1];
            let next = self.receiver[i] as usize;
            if !river(next) {
                return None;
            }
            if donor[next] != i as u32 {
                break next;
            }
            own.push(next);
        };
        // The bigger river, upwards from where they meet.
        let up = |&i: &usize| (donor[i] != u32::MAX).then_some(donor[i] as usize);
        let bigger: Vec<usize> = std::iter::successors(Some(meet), up).take(long).collect();
        let apart = |a: usize, b: usize| (a % n).abs_diff(b % n).max((a / n).abs_diff(b / n));
        // Upwards from there as long as it is beside it, if that is longer than a stream that comes
        // straight takes. Some of it always stays.
        let least = own.len().saturating_sub(long).max(own.len() / 3);
        let straight = own.len().saturating_sub(beside + 1);
        let mut found = None;
        for k in (least..own.len()).rev() {
            match (0..bigger.len()).map(|b| (apart(own[k], bigger[b]), b)).min().filter(|b| b.0 <= beside) {
                // Not straight across: streams meet at a sharp angle, pointing down the river.
                Some((far, b)) if k < straight => found = Some((own[k], bigger[b.saturating_sub(2 * far)])),
                Some(_) => (),
                None => break,
            }
        }
        found
    }

    fn least_river_km2(&self) -> f32 {
        (RIVER_SAMPLES * (self.window.cell_m() * 1e-3).powi_det(2)).max(LEAST_RIVER_KM2) as f32
    }

    fn is_river(&self, i: usize) -> bool {
        let n = self.window.n;
        // On the outermost samples all the water that leaves runs along the edge to the lowest place.
        let on_edge = [i % n, i / n].iter().any(|&v| v == 0 || v == n - 1);
        self.drainage_km2[i] >= self.least_river_km2() && !self.is_sea(i) && !self.is_lake(i) && self.receiver[i] as usize != i && !on_edge
    }

    /// The biggest river that flows into each sample; `u32::MAX`: none.
    fn donors(&self, river: &dyn Fn(usize) -> bool) -> Vec<u32> {
        let mut donor = vec![u32::MAX; self.receiver.len()];
        for i in (0..donor.len()).filter(|&i| river(i)) {
            let d = &mut donor[self.receiver[i] as usize];
            if *d == u32::MAX || self.drainage_km2[*d as usize] < self.drainage_km2[i] {
                *d = i as u32;
            }
        }
        donor
    }

    /// Where each sample is drawn. From sample to sample a river has only eight directions. The mean
    /// with its neighbours up and down the stream, a few times, makes curves of them. On level ground,
    /// where the water found its way straight across, a river wanders to both sides.
    fn curves(&self, donor: &[u32], river: &(dyn Fn(usize) -> bool + Sync)) -> Drawn {
        let n = self.window.n;
        let mut at: Vec<(f64, f64)> = (0..n * n).map(|i| ((i % n) as f64, (i / n) as f64)).collect();
        for i in (0..n * n).filter(|&i| river(i)) {
            let [level, _] = self.levelness(i);
            if level > 0.0 {
                // One smooth shift of the whole country, so that side rivers still meet the bigger one.
                let d = self.window.dir(at[i].0, at[i].1);
                let turns = |samples: f64| d * (self.window.radius_m / (samples * self.window.cell_m()));
                let wide = turns(BEND_SAMPLES);
                let shift = |salt| WANDER_SAMPLES * level * (gradient3(wide, salt) + 0.5 * gradient3(2.0 * wide, salt + 7));
                at[i] = (at[i].0 + shift(0xBE4D), at[i].1 + shift(0xBE4E));
            }
        }
        let ground = |p: (f64, f64)| self.top_m((p.1.round() as usize).min(n - 1) * n + (p.0.round() as usize).min(n - 1));
        let rivers: Vec<usize> = (0..n * n).filter(|&i| river(i)).collect();
        for pass in 0..SMOOTHINGS {
            // Small bends come last, or they would be smoothed away.
            if pass + ROUNDING == SMOOTHINGS {
                for i in (0..n * n).filter(|&i| river(i)) {
                    let much = VALLEY_WANDER_SAMPLES * self.levelness(i)[1];
                    if much > 0.0 {
                        let d = self.window.dir((i % n) as f64, (i / n) as f64) * (self.window.radius_m / (VALLEY_BEND_SAMPLES * self.window.cell_m()));
                        at[i] = (at[i].0 + much * gradient3(d, 0xBE5B), at[i].1 + much * gradient3(d, 0xBE5C));
                    }
                }
            }
            let of = |i: usize| {
                if donor[i] == u32::MAX || !river(i) {
                    return at[i];
                }
                let (a, b, c) = (at[donor[i] as usize], at[i], at[self.receiver[i] as usize]);
                let new = (0.25 * a.0 + 0.5 * b.0 + 0.25 * c.0, 0.25 * a.1 + 0.5 * b.1 + 0.25 * c.1);
                // It stays on the floor of its valley. The last times go everywhere: they only round
                // the corners where it was held back.
                if pass + ROUNDING >= SMOOTHINGS || ground(new) <= self.top_m(i) + FLOOR_M || ground(new) <= ground(b) { new } else { b }
            };
            let new: Vec<(f64, f64)> = rivers.iter().map(|&i| of(i)).collect();
            rivers.iter().zip(new).for_each(|(&i, p)| at[i] = p);
        }
        self.wound(at, donor, river)
    }

    /// The larger rivers wind over their plains (`crate::meanders`), and those that flow into them follow.
    fn wound(&self, at: Vec<Place>, donor: &[u32], river: &(dyn Fn(usize) -> bool + Sync)) -> Drawn {
        /// Rivers at least so wide, in samples.
        const LEAST_WIDE: f64 = 0.12;
        /// They wind freely below the first slope, hardly above the second.
        const SLOPES: (f64, f64) = (0.0006, 0.005);
        /// It is measured over so many samples to both sides.
        const OVER: usize = 10;
        /// Banks up to so high give way, m; from the second height on it is the side of the valley. For a
        /// river `MIGHTY_M` wide twice as high.
        const BANKS_M: (f64, f64) = (5.0, 14.0);
        const MIGHTY_M: f64 = 500.0;
        /// The largest rivers wind less: half as freely when so wide, m.
        const SEDATE_M: f64 = 900.0;
        /// Bends are smaller towards the edge of the window, over this share of it.
        const CALM: f64 = 0.07;
        /// Some reaches wind more than others: places this far apart differ, m.
        const DIFFER_M: f64 = 70_000.0;
        let (n, cell_m) = (self.window.n, self.window.cell_m());
        let wide = |i: usize| RiverPoint::new(DVec3::X, 0.0, self.drainage_km2[i]).width_m as f64 / cell_m;
        // From each spring to where it joins a bigger one, that sample included.
        let mut ways: Vec<Vec<usize>> = Vec::new();
        for spring in (0..n * n).filter(|&i| river(i) && donor[i] == u32::MAX) {
            let mut way = vec![spring];
            loop {
                let i = way[way.len() - 1];
                let next = self.receiver[i] as usize;
                way.push(next);
                if !river(next) || donor[next] != i as u32 {
                    break;
                }
            }
            ways.push(way);
        }
        // The biggest first: the ones that flow into them have to know where they are.
        let size = |w: &[usize]| self.drainage_km2[w[w.len() - 2]];
        ways.sort_by(|a, b| size(b).total_cmp(&size(a)).then(a[0].cmp(&b[0])));
        let mut rank_of = vec![0u32; n * n];
        let mut ranks: Vec<Vec<usize>> = Vec::new();
        for (k, way) in ways.iter().enumerate() {
            let end = way[way.len() - 1];
            let rank = if river(end) { rank_of[end] + 1 } else { 0 };
            way[..way.len() - 1].iter().for_each(|&i| rank_of[i] = rank);
            ranks.resize_with(ranks.len().max(rank as usize + 1), Vec::new);
            ranks[rank as usize].push(k);
        }
        let ground = |p: Place| {
            let low = |v: f64| (v.max(0.0) as usize).min(n - 2);
            let (x, y) = (low(p.0), low(p.1));
            let (u, v) = ((p.0 - x as f64).clamp(0.0, 1.0), (p.1 - y as f64).clamp(0.0, 1.0));
            let of = |j: usize| if self.is_sea(j) || self.is_lake(j) { f64::INFINITY } else { self.height_m[j] as f64 };
            let i = y * n + x;
            (of(i) * (1.0 - u) + of(i + 1) * u) * (1.0 - v) + (of(i + n) * (1.0 - u) + of(i + n + 1) * u) * v
        };
        let mut drawn = Drawn { at: at.clone(), between: BTreeMap::new(), oxbows: Vec::new() };
        for rank in ranks {
            let new = rg_tectonics::util::par_map_heavy(rank.len(), |k| {
                let way = &ways[rank[k]];
                let mut line: Vec<Place> = way.iter().map(|&i| at[i]).collect();
                // To where the bigger one runs now.
                let last = way.len() - 1;
                let to = drawn.at[way[last]];
                let by = (to.0 - line[last].0, to.1 - line[last].1);
                let far = f64::max(3.0 * by.0.hypot_det(by.1), 4.0);
                for (j, p) in line.iter_mut().enumerate() {
                    let share = rg_tectonics::util::smoothstep(0.0, 1.0, 1.0 - (last - j) as f64 / far);
                    *p = (p.0 + by.0 * share, p.1 + by.1 * share);
                }
                let from = way.iter().position(|&i| wide(i) >= LEAST_WIDE).unwrap_or(last);
                if last - from < 12 {
                    return (line, Vec::new(), Vec::new());
                }
                let level = |j: usize| self.top_m(way[j.min(last)]).max(0.0) as f64;
                let free: Vec<f64> = (from..=last)
                    .map(|j| {
                        let (a, b) = (j.saturating_sub(OVER), (j + OVER).min(last));
                        let slope = (level(a) - level(b)) / ((b - a) as f64 * 1.15 * cell_m);
                        let d = self.window.dir(line[j].0, line[j].1) * (self.window.radius_m / DIFFER_M);
                        let differ = (0.5 + 1.1 * gradient3(d, 0x3EA2) + 0.8 * gradient3(d * 4.3, 0x3EA5)).clamp(0.12, MOST_FREE);
                        // Loops of the smallest are only a few samples wide: many of them look like scribbles.
                        let small = 0.3 + 0.7 * rg_tectonics::util::smoothstep(LEAST_WIDE, 5.0 * LEAST_WIDE, wide(way[j.min(last - 1)]));
                        let sedate = 1.0 / (1.0 + (wide(way[j.min(last - 1)]) * cell_m / SEDATE_M).powi_det(2));
                        (1.0 - rg_tectonics::util::smoothstep(SLOPES.0, SLOPES.1, slope)) * differ * small * sedate
                    })
                    .collect();
                if free.iter().all(|f| *f == 0.0) {
                    return (line, Vec::new(), Vec::new());
                }
                let width: Vec<f64> = (from..=last).map(|j| wide(way[j.min(last - 1)])).collect();
                let room = |s: f64, p: Place| {
                    let inside = p.0.min(p.1).min((n - 1) as f64 - p.0).min((n - 1) as f64 - p.1);
                    let (j, t) = (from + s as usize, s.fract());
                    let bank = ground(p) - (level(j) * (1.0 - t) + level(j + 1) * t);
                    ((inside - 4.0) / (CALM * n as f64)).clamp(0.0, 1.0) * (1.0 - rg_tectonics::util::smoothstep(BANKS_M.0, BANKS_M.1, bank / (1.0 + wide(way[j.min(last - 1)]) * cell_m / MIGHTY_M)))
                };
                // Something has to be uneven for bends to grow from.
                let mut bent = line[from..].to_vec();
                for j in 1..bent.len() - 1 {
                    let d = self.window.dir(bent[j].0, bent[j].1) * (self.window.radius_m / cell_m / (9.0 * width[j]).max(3.0));
                    let aside = (width[j] * gradient3(d, 0x3EA3), width[j] * gradient3(d, 0x3EA4));
                    // Not up the walls of a gorge.
                    let much = 0.5 * free[j] * room(j as f64, (bent[j].0 + aside.0, bent[j].1 + aside.1));
                    bent[j] = (bent[j].0 + much * aside.0, bent[j].1 + much * aside.1);
                }
                let (winding, oxbows) = meanders::wind(&Course { at: bent, width, free }, &room);
                // Samples lie on it where it passes their place, the other points between them.
                let mut between: Vec<(u32, Vec<Place>)> = Vec::new();
                let mut j = 0;
                for (s, i) in (0..=last - from).map(|s| (s as f64, from + s)) {
                    while j + 2 < winding.len() && winding[j + 1].0 < s {
                        j += 1;
                    }
                    let (a, b) = (winding[j], winding[j + 1]);
                    let t = ((s - a.0) / (b.0 - a.0).max(1e-9)).clamp(0.0, 1.0);
                    line[i] = (a.1.0 + (b.1.0 - a.1.0) * t, a.1.1 + (b.1.1 - a.1.1) * t);
                }
                for (s, p) in winding.iter().filter(|w| w.0.fract() > 0.0) {
                    let i = way[from + *s as usize] as u32;
                    match between.last_mut().filter(|b| b.0 == i) {
                        Some(b) => b.1.push(*p),
                        None => between.push((i, vec![*p])),
                    }
                }
                (line, between, oxbows.into_iter().map(|o| (way[from + o.from] as u32, o)).collect())
            });
            for (k, (line, between, oxbows)) in rank.iter().zip(new) {
                let way = &ways[*k];
                way[..way.len() - 1].iter().zip(line).for_each(|(&i, p)| drawn.at[i] = p);
                drawn.between.extend(between);
                drawn.oxbows.extend(oxbows);
            }
        }
        drawn
    }

    /// How much of a plain and how much of a shallow valley a river runs through, 0..1. Both are 0 in
    /// a deep valley and at the edge of the window.
    fn levelness(&self, i: usize) -> [f64; 2] {
        const AROUND: usize = 4;
        let n = self.window.n;
        let (x, y) = (i % n, i / n);
        let to_edge = x.min(y).min(n - 1 - x).min(n - 1 - y);
        if to_edge <= AROUND {
            return [0.0; 2];
        }
        let rise = [-1i64, 0, 1]
            .iter()
            .flat_map(|v| [-1i64, 0, 1].map(|u| (i as i64 + AROUND as i64 * (v * n as i64 + u)) as usize))
            // It ends in the lake or the sea where it did.
            .map(|j| if self.is_sea(j) || self.is_lake(j) { f32::MAX } else { (self.height_m[j] - self.height_m[i]).abs() })
            .fold(0.0, f32::max);
        // Four samples are 600 m to 2 km.
        [(4.0, 11.0), (10.0, 28.0)].map(|(from, over)| (1.0 - (rise as f64 - from) / over).clamp(0.0, 1.0) * ((to_edge - AROUND) as f64 / 12.0).min(1.0))
    }

    /// The rivers with at least so much land above them, for borders: the points where they are drawn,
    /// and which one comes after each.
    pub(crate) fn courses(&self, least_km2: f32) -> (Vec<DVec3>, Vec<Option<u32>>) {
        let river = |i: usize| self.drainage_km2[i] >= least_km2 && self.is_river(i);
        let of: Vec<usize> = (0..self.receiver.len()).filter(|&i| river(i)).collect();
        if of.is_empty() {
            return Default::default();
        }
        let drawn = self.curves(&self.donors(&river), &river);
        let number = |i: usize| of.binary_search(&i).ok().map(|k| k as u32);
        let mut points: Vec<Place> = of.iter().map(|&i| drawn.at[i]).collect();
        let mut next: Vec<Option<u32>> = of.iter().map(|&i| number(self.receiver[i] as usize)).collect();
        // The bends between two samples come after all the samples.
        for (i, more) in &drawn.between {
            let Some(from) = number(*i as usize) else { continue };
            let first = points.len() as u32;
            let on = next[from as usize].replace(first);
            points.extend(more);
            next.extend((1..more.len() as u32).map(|k| Some(first + k)));
            next.push(on);
        }
        (points.iter().map(|p| self.window.dir(p.0, p.1)).collect(), next)
    }

    /// Its rivers, for boats to follow.
    pub fn waterways(&self) -> Waterways<'_> {
        let river = |i: usize| self.is_river(i);
        Waterways { of: self, drawn: self.curves(&self.donors(&river), &river) }
    }
}

/// The rivers of a close-up, for lines that follow them.
pub struct Waterways<'a> {
    of: &'a CloseUp,
    drawn: Drawn,
}

impl Waterways<'_> {
    /// `way` down one of the planet's rivers, with the parts that are in this close-up along its own.
    pub fn refine(&self, way: Vec<DVec3>) -> Vec<DVec3> {
        let w = &self.of.window;
        let inside = |d: DVec3| w.place(d).is_some_and(|p| w.contains(p));
        let mut out = Vec::with_capacity(way.len());
        let mut k = 0;
        while k < way.len() {
            let run = way[k..].iter().take_while(|&&d| inside(d)).count();
            // Its first points can be on an arm that this close-up doesn't have.
            let from = (0..run.saturating_sub(1)).find_map(|s| self.follow(&way[k + s..k + run]).map(|f| (s, f)));
            match from {
                Some((skipped, (line, upto))) => {
                    // The towns at both ends stay.
                    out.extend(&way[k..k + skipped]);
                    out.extend((k == 0 && skipped == 0).then_some(way[0]));
                    out.extend(line);
                    out.extend(&way[k + skipped + upto..k + run]);
                    k += run;
                    if k == way.len() && skipped + upto == run {
                        out.push(way[k - 1]);
                    }
                }
                None => {
                    out.extend(&way[k..k + run.max(1)]);
                    k += run.max(1);
                }
            }
        }
        out
    }

    /// The river along `way`, and from which point of `way` on it goes on without it: a river can
    /// end in a fjord.
    fn follow(&self, way: &[DVec3]) -> Option<(Vec<DVec3>, usize)> {
        /// The close-up's river can be this far from the planet's: a cell of it is 31 km wide.
        const BESIDE_KM: f64 = 20.0;
        /// The arms of a river that count as the river itself, by their share of its water.
        const ARM: f32 = 0.25;
        let (c, w) = (self.of, &self.of.window);
        let place = |d: DVec3| w.place(d).unwrap_or((f64::INFINITY, f64::INFINITY));
        let cell_km = w.cell_m() / 1000.0;
        let far = |i: usize, to: (f64, f64)| (self.drawn.at[i].0 - to.0).hypot_det(self.drawn.at[i].1 - to.1) * cell_km;
        let (first, last) = (place(way[0]), place(way[way.len() - 1]));
        let reach = BESIDE_KM / cell_km;
        let range = |v: f64| (v - reach).max(0.0) as usize..=((v + reach) as usize).min(w.n - 1);
        let mut beside: Vec<usize> = range(first.1).flat_map(|y| range(first.0).map(move |x| y * w.n + x)).filter(|&i| c.is_river(i) && far(i, first) < BESIDE_KM).collect();
        let area = |i: usize| c.drainage_km2[i];
        let largest = beside.iter().copied().max_by(|&i, &j| area(i).total_cmp(&area(j)).then(j.cmp(&i)))?;
        beside.retain(|&i| area(i) >= ARM * area(largest));
        beside.sort_by(|&i, &j| far(i, first).total_cmp(&far(j, first)));
        let down = |i: usize| std::iter::successors(Some(i), |&k| Some(c.receiver[k] as usize).filter(|&r| r != k));
        let start = beside.into_iter().find(|&i| down(i).take_while(|&k| k == largest || far(k, first) < BESIDE_KM).any(|k| k == largest))?;
        let river: Vec<usize> = down(start).take_while(|&i| !c.is_sea(i)).collect();
        // It passes the last point, or it ends at a fjord that `way` goes on along.
        let nearest = |to: (f64, f64)| (0..river.len()).map(|k| (far(river[k], to), k)).min_by(|p, q| p.0.total_cmp(&q.0));
        let (off, at_last) = nearest(last)?;
        let (end, upto) = if off < BESIDE_KM {
            (at_last, way.len())
        } else {
            let end = river.len() - 1;
            let off = |k: &usize| far(river[end], place(way[*k]));
            let k = (0..way.len()).min_by(|p, q| off(p).total_cmp(&off(q)))?;
            if off(&k) >= BESIDE_KM {
                return None;
            }
            (end, k + 1)
        };
        // Every other sample, all of the bends, and the last one.
        let mut line = Vec::new();
        for (k, i) in river.iter().enumerate().take(end + 1) {
            let more = self.drawn.between.get(&(*i as u32)).filter(|_| k < end);
            if k % 2 == 0 || k == end || more.is_some() {
                line.push(self.drawn.at[*i]);
            }
            line.extend(more.into_iter().flatten());
        }
        (end > 0).then(|| (line.into_iter().map(|(x, y)| w.dir(x, y)).collect(), upto))
    }
}

// ---------------------------------------------------------------- the world file

/// The header's entry.
#[derive(Serialize, Deserialize)]
struct Entry {
    id: u32,
    made_by: u32,
    /// "gnomonic": north up, the first sample in the north-west corner.
    projection: String,
    centre: [f64; 3],
    size_m: f64,
    samples: usize,
    band_m: f64,
    #[serde(default, skip_serializing_if = "LandShape::is_natural")]
    shape: LandShape,
    #[serde(flatten)]
    steps: Steps,
}

/// Metres = `offset_m` + `step_m` · value. The step is a power of two and the offset a multiple of
/// it, so sea level is exactly one of the values.
#[derive(Clone, Copy, Serialize, Deserialize)]
struct Steps {
    height_offset_m: f64,
    height_step_m: f64,
}

/// In place of a lake's level where there is none.
const NO_LAKE: u16 = u16::MAX;

impl Steps {
    fn of(c: &CloseUp) -> Self {
        let (low, high) = (0..c.height_m.len()).fold((0.0f64, 1.0f64), |(l, h), i| (l.min(c.height_m[i] as f64), h.max(c.top_m(i) as f64)));
        let mut step = 1.0 / 64.0;
        while (high - low) / step > 65_000.0 {
            step *= 2.0;
        }
        Self { height_offset_m: (low / step).floor() * step, height_step_m: step }
    }

    /// Land stays above sea level and the sea doesn't.
    fn code(self, h: f32) -> u16 {
        let sea = -self.height_offset_m / self.height_step_m;
        let v = ((h as f64 - self.height_offset_m) / self.height_step_m).round();
        (if h > 0.0 { v.max(sea + 1.0) } else { v.min(sea) }) as u16
    }

    fn metres(self, code: u16) -> f32 {
        (self.height_offset_m + self.height_step_m * code as f64) as f32
    }
}

/// Upstream areas on a logarithmic scale, to 0.03%: up to 25 million km².
const AREA_STEPS: f64 = 2660.0;

fn area_code(km2: f32) -> u16 {
    ((1.0 + km2 as f64).ln_det() / std::f64::consts::LN_2 * AREA_STEPS).round() as u16
}

fn area(code: u16) -> f32 {
    ((code as f64 / AREA_STEPS * std::f64::consts::LN_2).exp_det() - 1.0) as f32
}

/// Where a sample's water goes: to one of its eight neighbours, or nowhere (8).
const AROUND: [(i64, i64); 8] = [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)];

fn way(i: usize, to: usize, n: usize) -> u8 {
    let step = ((to % n) as i64 - (i % n) as i64, (to / n) as i64 - (i / n) as i64);
    AROUND.iter().position(|&s| s == step).unwrap_or(8) as u8
}

pub(crate) fn header(world: &World) -> serde_json::Value {
    let entry = |c: &Arc<CloseUp>| Entry {
        id: c.id,
        made_by: c.made_by,
        shape: c.shape,
        projection: "gnomonic".into(),
        centre: c.window.centre.to_array(),
        size_m: c.window.size_m,
        samples: c.window.n,
        band_m: c.band_m,
        steps: Steps::of(c),
    };
    serde_json::to_value(kept(world).map(entry).collect::<Vec<_>>()).expect("plain numbers")
}

pub(crate) fn to_chunks(world: &World) -> Vec<Chunk> {
    let mut out = Vec::new();
    for c in kept(world) {
        let name = |part: &str| format!("close_up.{}.{part}", c.id);
        let steps = Steps::of(c);
        out.push(Chunk::u16s(&name("height"), &c.height_m.iter().map(|&h| steps.code(h)).collect::<Vec<_>>()));
        if c.lake_level_m.iter().any(|l| l.is_finite()) {
            let level = |l: &f32| if l.is_finite() { steps.code(*l) } else { NO_LAKE };
            out.push(Chunk::u16s(&name("lake"), &c.lake_level_m.iter().map(level).collect::<Vec<_>>()));
        }
        out.push(Chunk::u8s(&name("water"), &c.water.iter().map(|&w| w as u8).collect::<Vec<_>>()));
        out.push(Chunk::u16s(&name("drainage"), &c.drainage_km2.iter().map(|&a| area_code(a)).collect::<Vec<_>>()));
        out.push(Chunk::u8s(&name("receiver"), &c.receiver.iter().enumerate().map(|(i, &r)| way(i, r as usize, c.window.n)).collect::<Vec<_>>()));
    }
    out
}

pub(crate) fn from_file(f: &WorldFile, radius_m: f64) -> Result<Vec<Arc<CloseUp>>, String> {
    let Some(list) = f.header.get("close_ups") else { return Ok(Vec::new()) };
    let entries: Vec<Entry> = serde_json::from_value(list.clone()).map_err(|e| format!("close-ups: {e}"))?;
    if entries.len() > MOST {
        return Err(format!("{} close-ups; a world has at most {MOST}", entries.len()));
    }
    // Two with one number would share their land.
    let mut seen = std::collections::BTreeSet::new();
    if let Some(e) = entries.iter().find(|e| !seen.insert(e.id)) {
        return Err(format!("two close-ups have the number {}", e.id));
    }
    entries.into_iter().map(|e| read(f, e, radius_m).map(Arc::new)).collect()
}

fn runs_in_circles(receiver: &[u32]) -> bool {
    // The walk that came by here first, counted from 1.
    let mut by = vec![0u32; receiver.len()];
    (0..receiver.len()).any(|start| {
        let (walk, mut i) = (start as u32 + 1, start);
        while by[i] == 0 {
            by[i] = walk;
            i = receiver[i] as usize;
        }
        by[i] == walk && receiver[i] as usize != i
    })
}

fn read(f: &WorldFile, e: Entry, radius_m: f64) -> Result<CloseUp, String> {
    let wrong = |what: &str| format!("close-up {}: {what}", e.id);
    let (n, s) = (e.samples, e.steps);
    let centre = glam::DVec3::from_array(e.centre);
    let sound = (e.size_m > 0.0 && e.size_m < radius_m) && (centre.length() - 1.0).abs() < 1e-6 && e.band_m >= 0.0;
    if n != SAMPLES || !sound || e.projection != "gnomonic" || !(s.height_step_m > 0.0 && s.height_offset_m.is_finite()) {
        return Err(wrong("its place or size can't be right"));
    }
    let chunk = |part: &str| f.chunk(&format!("close_up.{}.{part}", e.id));
    let numbers = |part: &str| -> Result<Vec<u16>, String> {
        chunk(part).and_then(Chunk::as_u16s).filter(|v| v.len() == n * n).ok_or_else(|| wrong(&format!("no {part}, or not all of it")))
    };
    let bytes = |part: &str| chunk(part).map(|c| &c.bytes).filter(|v| v.len() == n * n).ok_or_else(|| wrong(&format!("no {part}, or not all of it")));
    let water = bytes("water")?.iter().map(|&w| [Water::None, Water::Sea, Water::Fjord].get(w as usize).copied()).collect::<Option<Vec<_>>>().ok_or_else(|| wrong("unknown water"))?;
    let ways = bytes("receiver")?;
    let receiver = (0..n * n)
        .map(|i| {
            let Some(&(dx, dy)) = AROUND.get(ways[i] as usize) else { return Some(i as u32) };
            let (x, y) = ((i % n) as i64 + dx, (i / n) as i64 + dy);
            let inside = |v: i64| (0..n as i64).contains(&v);
            (inside(x) && inside(y)).then_some((y * n as i64 + x) as u32)
        })
        .collect::<Option<Vec<u32>>>()
        .ok_or_else(|| wrong("a river leaves the window"))?;
    if runs_in_circles(&receiver) {
        return Err(wrong("a river runs in a circle"));
    }
    Ok(CloseUp {
        id: e.id,
        kept: true,
        window: Window { centre, size_m: e.size_m, n, radius_m },
        band_m: e.band_m,
        made_by: e.made_by,
        shape: e.shape.sound(),
        water,
        height_m: numbers("height")?.into_iter().map(|v| s.metres(v)).collect(),
        lake_level_m: match chunk("lake") {
            Some(_) => numbers("lake")?.into_iter().map(|v| if v == NO_LAKE { f32::NAN } else { s.metres(v) }).collect(),
            None => vec![f32::NAN; n * n],
        },
        drainage_km2: numbers("drainage")?.into_iter().map(area).collect(),
        receiver,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::alive::tests::small_world;

    /// A made-up close-up: hills, a lake, sea and a fjord. (A real bake takes most of a minute.)
    pub(crate) fn made_up(id: u32, lat: f64) -> CloseUp {
        let window = Window::new(lat, 30.0, 300_000.0, SAMPLES, 6_371_000.0);
        let n = SAMPLES;
        let height_m: Vec<f32> = (0..n * n).map(|i| (3000.0 * ((i % n) as f64 * 0.01).sin_det() * ((i / n) as f64 * 0.013).cos_det()) as f32 + 0.003).collect();
        let mut lake_level_m = vec![f32::NAN; n * n];
        lake_level_m[5 * n..6 * n].fill(3200.0);
        let fjord = (0..n * n).map(|i| i % n < 9).collect();
        CloseUp::new(
            id,
            Bake {
                window,
                drainage_km2: (0..n * n).map(|i| i as f32 * 3.7).collect(),
                receiver: (0..n * n).map(|i| if i / n > 0 && i % n > 0 { (i - n - 1) as u32 } else { i as u32 }).collect(),
                height_m,
                fjord,
                lake_level_m,
                crossings: Vec::new(),
                band_m: 11_000.0,
                corrected_m: 0.0,
            },
        )
    }

    fn bytes(w: &World) -> Vec<u8> {
        let mut out = Vec::new();
        crate::file::to_file(w).write_to(&mut out).unwrap();
        out
    }

    #[test]
    fn rivers_in_a_damaged_file_are_seen_to_run_in_circles() {
        assert!(!runs_in_circles(&[0, 0, 1, 1, 4]));
        assert!(runs_in_circles(&[0, 2, 3, 1, 1]));
        assert!(runs_in_circles(&[1, 0]));
    }

    #[test]
    fn a_world_keeps_its_close_ups() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(made_up(0, 0.0)), Arc::new(made_up(3, 20.0))];
        w.eroded_under.global_temp_offset_c = 2.5;
        let saved = bytes(&w);
        let loaded = crate::file::from_file(&WorldFile::read_from(&saved[..]).unwrap()).unwrap();
        assert!(bytes(&loaded) == saved, "saving again changes the file");
        assert_eq!(loaded.eroded_under, w.eroded_under);
        for (a, b) in w.close_ups.iter().zip(&loaded.close_ups) {
            // The same before and after: values are rounded when it is made.
            let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!((a.id, a.window, a.band_m, &a.receiver, &a.water), (b.id, b.window, b.band_m, &b.receiver, &b.water));
            assert!(bits(&a.height_m) == bits(&b.height_m) && bits(&a.drainage_km2) == bits(&b.drainage_km2));
            assert!(a.lake_level_m.iter().zip(&b.lake_level_m).all(|(x, y)| x == y || (x.is_nan() && y.is_nan())));
        }
    }

    #[test]
    fn a_world_keeps_the_shape_of_its_land() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(made_up(0, 0.0))];
        let natural = bytes(&w);
        assert!(!String::from_utf8_lossy(&natural).contains("\"shape\""), "natural worlds are written as before");
        let shape = LandShape { steps: 100, ice: -40, ..Default::default() };
        w.params.shape = shape;
        w.close_ups = vec![Arc::new(made_up(0, 0.0)), Arc::new(CloseUp { shape, ..made_up(3, 20.0) })];
        let loaded = crate::file::from_file(&WorldFile::read_from(&bytes(&w)[..]).unwrap()).unwrap();
        assert_eq!(loaded.params.shape, shape);
        assert_eq!(loaded.close_ups.iter().map(|c| c.shape).collect::<Vec<_>>(), [LandShape::default(), shape]);
        assert!(bytes(&loaded) == bytes(&w));
        // One without the setting is natural, and a wild one is brought within the limits.
        let old = crate::file::from_file(&WorldFile::read_from(&natural[..]).unwrap()).unwrap();
        assert!(old.params.shape.is_natural() && old.close_ups[0].shape.is_natural());
        w.params.shape.ice = 127;
        let wild = crate::file::from_file(&WorldFile::read_from(&bytes(&w)[..]).unwrap()).unwrap();
        assert_eq!(wild.params.shape.ice, 100);
    }

    #[test]
    fn rounding_keeps_land_land_and_sea_sea() {
        let c = made_up(0, 0.0);
        let (sea, fjord) = (c.water.iter().filter(|&&w| w == Water::Sea).count(), c.water.iter().filter(|&&w| w == Water::Fjord).count());
        assert!(sea > 1000 && fjord > 100);
        for i in 0..c.height_m.len() {
            assert!(c.is_sea(i) == (c.height_m[i] <= 0.0) || c.is_lake(i), "sample {i}: {} m", c.height_m[i]);
        }
        assert!((c.lake_level_m[5 * SAMPLES] - 3200.0).abs() < 0.1);
        assert!((c.drainage_km2[100_000] / 370_000.0 - 1.0).abs() < 1e-3);
    }

    /// Two rivers that meet and run south into the sea, on otherwise dry land.
    pub(crate) fn with_rivers() -> CloseUp {
        let mut c = made_up(0, 0.0);
        let n = SAMPLES;
        c.height_m.fill(100.0);
        c.water.fill(Water::None);
        c.lake_level_m.fill(f32::NAN);
        c.drainage_km2.fill(1.0);
        c.receiver = (0..(n * n) as u32).collect();
        c.water[900 * n..].fill(Water::Sea);
        c.height_m[900 * n..].fill(-20.0);
        for y in 100..900 {
            let i = y * n + 500;
            c.receiver[i] = (i + n) as u32;
            c.height_m[i] = 60.0; // they run in valleys
            c.drainage_km2[i] = 1000.0 + y as f32 + if y >= 400 { 700.0 } else { 0.0 };
        }
        for k in 1..=200 {
            let i = (400 - k) * n + 500 - k;
            c.receiver[i] = (i + n + 1) as u32;
            c.height_m[i] = 60.0;
            c.drainage_km2[i] = 700.0 - k as f32;
        }
        c
    }

    #[test]
    fn a_boat_changes_to_the_close_ups_river() {
        let c = with_rivers();
        let to = |x: f64, y: f64| c.window.dir(x, y);
        // The planet's river runs beside it, from outside to the sea.
        let way: Vec<DVec3> = (-5..=17).map(|k| to(510.0, 50.0 * k as f64 + 45.0)).collect();
        let place = |d: &DVec3| c.window.place(*d).unwrap();
        let fine = c.waterways().refine(way.clone());
        let ys: Vec<f64> = fine.iter().map(|d| place(d).1).collect();
        assert!((ys[0] + 205.0).abs() < 1e-6 && (ys[ys.len() - 1] - 895.0).abs() < 1e-6);
        let on_it = fine.iter().map(place).filter(|p| (p.0 - 500.0).abs() < 1.0 && p.1 >= 100.0 && p.1 < 900.0).count();
        assert!(on_it > 390, "{on_it}");
        assert!(ys.windows(2).all(|p| p[1] >= p[0] - 1e-6), "never back up");
        // Between two towns on it.
        let part = c.waterways().refine(vec![to(503.0, 300.0), to(510.0, 500.0), to(503.0, 700.0)]);
        assert!(part.len() > 190 && place(&part[0]).0 > 502.0 && place(&part[part.len() - 1]).0 > 502.0);
        // No river here.
        let far = vec![to(900.0, 300.0), to(900.0, 500.0)];
        assert_eq!(c.waterways().refine(far.clone()), far);
    }

    #[test]
    fn rivers_run_from_spring_to_sea_and_join() {
        let c = with_rivers();
        let mut lines = c.rivers();
        assert_eq!(lines.len(), 2);
        lines.sort_by_key(|l| l.len());
        let at = |p: &RiverPoint| c.window.place(p.dir).unwrap();
        // With a guide at each end: from the springs to the bigger river's bank, and to the first
        // sample of the sea.
        let last = |l: &[RiverPoint]| l[l.len() - 2];
        assert!((at(&lines[0][1]).1 - 200.0).abs() < 1.0 && (at(&lines[1][1]).1 - 100.0).abs() < 1.0);
        let (join, mouth) = (at(&last(&lines[0])), at(&last(&lines[1])));
        assert!((join.0 - 500.0).abs() < 1.0 && (join.1 - 400.0).abs() < 1.0, "{join:?}");
        assert!((mouth.0 - 500.0).abs() < 0.01 && (mouth.1 - 900.0).abs() < 0.01 && last(&lines[1]).height_m == 0.0, "{mouth:?}");
        // They stay in their valleys, two samples wide.
        assert!(lines[1].iter().all(|p| (at(p).0 - 500.0).abs() < 0.4));
        // The small one keeps its size to the end, and bigger rivers are seen from further off.
        assert_eq!(last(&lines[0]).area_km2, 699.0);
        assert!(lines[1][700].seen_m > lines[0][100].seen_m && lines[1][700].width_m > lines[1][10].width_m);
    }

    #[test]
    fn rivers_wander_on_a_plain() {
        let mut c = with_rivers();
        c.height_m[..900 * SAMPLES].fill(100.0);
        let mut lines = c.rivers();
        lines.sort_by_key(|l| l.len());
        let line: Vec<(f64, f64)> = lines[1].iter().map(|p| c.window.place(p.dir).unwrap()).collect();
        let off = |p: &(f64, f64)| p.0 - 500.0;
        let (least, most) = (line.iter().map(off).fold(0.0, f64::min), line.iter().map(off).fold(0.0, f64::max));
        assert!(least < -1.5 && most > 1.5 && least > -16.0 && most < 16.0, "{least} {most}");
        // No sudden steps, also not at the sea, where it still ends.
        assert!(line.windows(2).all(|p| (p[1].0 - p[0].0).hypot_det(p[1].1 - p[0].1) < 3.0));
        assert!(off(&line[line.len() - 2]).abs() < 0.01);
        // The small one still meets it: it ends at its bank.
        let join = lines[0][lines[0].len() - 2];
        let (x, y) = c.window.place(join.dir).unwrap();
        let far = line.iter().map(|p| (p.0 - x).hypot_det(p.1 - y)).fold(f64::MAX, f64::min);
        assert!(far < 1.0, "{far} samples beside it");
    }

    #[test]
    fn relief_is_what_the_window_shows() {
        let mut c = with_rivers();
        let n = SAMPLES;
        let cell = c.window.cell_m() as f32;
        // Rises 1 m per sample to the east and 2 to the north.
        for i in 0..800 * n {
            c.height_m[i] = 5000.0 + (i % n) as f32 - 2.0 * (i / n) as f32;
        }
        c.lake_level_m[600 * n + 100..600 * n + 110].fill(9000.0);
        let r = c.relief();
        let [east, north, height, water] = r[300 * n + 300];
        assert!((east * cell - 1.0).abs() < 1e-3 && (north * cell - 2.0).abs() < 1e-3 && height == 4700.0 && water == 0.0);
        assert_eq!((r[600 * n + 105][2], r[600 * n + 105][3], r[600 * n + 105][0]), (9000.0, 1.0, 0.0));
        assert_eq!((r[950 * n + 5][2], r[950 * n + 5][3]), (-20.0, 1.0));
    }

    #[test]
    fn the_planets_fjords_make_room_for_its_own() {
        let mut w = small_world();
        let mut c = with_rivers();
        for y in 400..600 {
            c.water[y * SAMPLES + 495..y * SAMPLES + 505].fill(Water::Fjord);
        }
        let point = |y: f64| FjordPoint { dir: c.window.dir(500.0, y), height_m: 0.0, half_m: 500.0, depth_m: 300.0, fades: false };
        let line: Vec<FjordPoint> = (0..=20).map(|k| point(k as f64 * 50.0)).collect();
        let lines = vec![(DVec3::X, line)];
        assert_eq!(without_own_fjords(&w, lines.clone())[0].1.len(), 21);
        // Fjords that bend away from the planet's lines: none of these but at the edge.
        w.close_ups = vec![Arc::new(c.clone())];
        let near_edge = |p: &FjordPoint| (c.window.place(p.dir).unwrap().1 - 500.0).abs() > 420.0;
        let left = without_own_fjords(&w, lines.clone());
        assert!(left.iter().all(|l| l.1[1..l.1.len() - 1].iter().all(near_edge)));
        // Older ones follow them.
        c.made_by = 8;
        w.close_ups = vec![Arc::new(c)];
        let left = without_own_fjords(&w, lines);
        // Up to its water at 400 and on from 600, both cut exactly there.
        let ys = |k: usize| left[k].1.iter().map(|p| w.close_ups[0].window.place(p.dir).unwrap().1.round() as i32).collect::<Vec<_>>();
        assert_eq!(left.len(), 2);
        assert_eq!((ys(0)[0], ys(0)[ys(0).len() - 1]), (0, 397));
        assert_eq!((ys(1)[0], ys(1)[ys(1).len() - 1]), (603, 1000));
    }

    #[test]
    fn files_and_exports_have_only_kept_ones() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(CloseUp { kept: false, ..made_up(0, 0.0) }), Arc::new(made_up(1, 20.0))];
        let ids = |w: &World| w.close_ups.iter().map(|c| c.id).collect::<Vec<_>>();
        let loaded = crate::file::from_file(&WorldFile::read_from(&bytes(&w)[..]).unwrap()).unwrap();
        assert_eq!((ids(&loaded), loaded.close_ups[0].kept), (vec![1], true));
        assert!(!overlaps(&w, &w.close_ups[0].window) && overlaps(&w, &w.close_ups[1].window));
        let w = Arc::new(w);
        let exported = only_kept(Arc::clone(&w));
        assert_eq!((ids(&w), ids(&exported)), (vec![0, 1], vec![1]));
        assert!(Arc::ptr_eq(&only_kept(Arc::clone(&exported)), &exported), "a copy for nothing");
    }

    #[test]
    fn damaged_ones_are_refused() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(made_up(0, 0.0))];
        let good = crate::file::to_file(&w);
        let err = |change: &dyn Fn(&mut WorldFile)| {
            let mut f = good.clone();
            change(&mut f);
            crate::file::from_file(&f).err().expect("a damaged close-up was read")
        };
        fn part<'a>(f: &'a mut WorldFile, name: &str) -> &'a mut Vec<u8> {
            &mut f.chunks.iter_mut().find(|c| c.name == format!("close_up.0.{name}")).unwrap().bytes
        }
        assert!(err(&|f| part(f, "height").truncate(100)).contains("height"));
        assert!(err(&|f| f.chunks.retain(|c| c.name != "close_up.0.water")).contains("water"));
        assert!(err(&|f| part(f, "water")[7] = 9).contains("water"));
        assert!(err(&|f| part(f, "receiver")[0] = 0).contains("leaves the window"));
        assert!(err(&|f| f.header["close_ups"][0]["centre"][0] = 7.0.into()).contains("place or size"));
        assert!(err(&|f| f.header["close_ups"][0]["samples"] = 1_000_000.into()).contains("place or size"));
    }

    #[test]
    fn squares_that_touch_are_found() {
        let at = |lat, lon, km: f64| Window::new(lat, lon, km * 1000.0, SAMPLES, 6_371_000.0);
        let one = at(50.0, 10.0, 300.0);
        for (other, touches) in [(at(50.0, 10.0, 150.0), true), (at(52.0, 12.0, 300.0), true), (at(53.0, 10.0, 300.0), false), (at(50.0, 14.4, 300.0), false), (at(50.0, 13.9, 300.0), true), (at(-50.0, -170.0, 600.0), false)] {
            assert_eq!(touch(&one, &other), touches, "{other:?}");
            assert_eq!(touch(&other, &one), touches, "{other:?}, the other way round");
        }
    }

    #[test]
    fn where_two_overlap_each_river_is_drawn_once() {
        let mut w = small_world();
        let one = CloseUp { kept: false, ..with_rivers() };
        // The same land again, three quarters of a square to the north.
        let half = (SAMPLES / 2) as f64;
        let centre = one.window.dir(half, half - 0.75 * (SAMPLES - 1) as f64);
        let mut other = CloseUp { id: 1, window: Window { centre, ..one.window }, ..one.clone() };
        // Its river comes out as big as the other one's begins.
        other.drainage_km2.iter_mut().for_each(|a| *a *= 0.45);
        assert!(touch(&one.window, &other.window) && !crowd(&one.window, &other.window));
        assert!(crowd(&one.window, &Window { centre: one.window.dir(half, half + 0.6 * SAMPLES as f64), ..one.window }));
        let whole = one.rivers();
        w.close_ups = vec![Arc::new(one.clone())];
        let rivers = |w: &World| rivers(w).into_iter().filter(|l| l.1[0].kind == Kind::River).collect::<Vec<_>>();
        assert_eq!(rivers(&w).len(), whole.len());
        w.close_ups.push(Arc::new(other));
        let lines = rivers(&w);
        // Where one passes into the other: an eighth of its size from the edge.
        let seam = 0.125 * SAMPLES as f64;
        for (k, line) in &lines {
            let window = &w.close_ups[*k].window;
            // The last point may be the first one of the other's line.
            for p in &line[1..line.len() - 2] {
                let (_, y) = window.place(p.dir).unwrap();
                assert!(if *k == 0 { y > seam - 3.0 } else { y < SAMPLES as f64 - seam + 3.0 }, "{k}: {y}");
            }
        }
        let of = |k: usize| lines.iter().filter(move |l| l.0 == k);
        assert!(of(0).count() > 0 && of(1).count() > 0);
        // No gap: each line that ends at the seam ends where one of the other begins.
        let joined = |a: usize, b: usize| of(a).filter(|l| of(b).any(|o| o.1[1].dir == l.1[l.1.len() - 2].dir)).count();
        assert!(joined(0, 1) + joined(1, 0) > 0);
    }

    #[test]
    fn a_rough_version_comes_first() {
        let w = small_world();
        let ready = prepare(&w, &|_| true).unwrap();
        let highest = w.tectonics.height_m.iter_samples().max_by(|a, b| w.tectonics.height_m.data[a.0].total_cmp(&w.tectonics.height_m.data[b.0])).unwrap().4;
        let window = Window { centre: highest, size_m: 140_000.0, n: 256, radius_m: w.params.tectonics.radius_m };
        for shape in [LandShape::default(), LandShape { slopes: 80, steps: 60, floors: 80, ..Default::default() }] {
            let first = std::cell::RefCell::new(None);
            let c = bake(&w, &ready, window, shape, None, &|_| true, Some(&|c| drop(first.replace(Some(c))))).unwrap();
            let first: CloseUp = first.take().expect("a rough version comes first");
            let high = |c: &CloseUp| c.height_m.iter().map(|&h| h.max(0.0) as f64).sum::<f64>() / c.height_m.len() as f64;
            assert!((first.id, first.window, first.shape) == (c.id, c.window, shape) && first.height_m != c.height_m && (high(&first) / high(&c) - 1.0).abs() < 0.1, "{} and {} m", high(&first), high(&c));
            assert!(c.height_m == bake(&w, &ready, window, shape, None, &|_| true, None).unwrap().height_m, "the rough version changes the end");
        }
    }

    /// The whole way, on a small world: prepared, baked and painted. The planet and its people stay.
    #[test]
    fn made_from_a_world() {
        let w = small_world();
        assert!(can_have(&w));
        let ready = prepare(&w, &|_| true).unwrap();
        let natural = LandShape::default();
        let (k, _, _, _, d) = w.tectonics.height_m.iter_samples().filter(|s| w.tectonics.height_m.data[s.0] > 300.0).max_by(|a, b| w.tectonics.height_m.data[a.0].total_cmp(&w.tectonics.height_m.data[b.0])).unwrap();
        assert!(w.tectonics.height_m.data[k] > 300.0);
        let window = Window { centre: d, size_m: 600_000.0, n: 256, radius_m: w.params.tectonics.radius_m };
        assert!(bake(&w, &ready, window, natural, None, &|p| p.step < 1, None).is_none(), "it can't be stopped");
        let c = bake(&w, &ready, window, natural, None, &|_| true, None).unwrap();
        assert!(c.height_m.iter().all(|h| h.is_finite()));
        // A river ends at the edge and doesn't run along it.
        for line in c.rivers() {
            let on_edge = |p: &&RiverPoint| c.window.place(p.dir).is_none_or(|(x, y)| x.min(y) < 0.5 || x.max(y) > 254.5);
            assert!(line[1..line.len() - 1].iter().filter(on_edge).count() <= 1);
        }
        for layer in Layer::ALL {
            assert_eq!(c.paint(&w, layer, None).len(), 4 * 256 * 256);
        }
        // A finer one inside it is the same land: heights, sea and the big rivers.
        let place = (0..256 * 256).filter(|i| c.window.from_edge(*i) > 50 && !c.is_sea(*i) && !c.is_lake(*i)).max_by(|a, b| c.drainage_km2[*a].total_cmp(&c.drainage_km2[*b])).unwrap();
        let near = Window { centre: c.window.dir((place % 256) as f64, (place / 256) as f64), size_m: FINEST_KM * 1000.0, ..window };
        assert!(can_hold(&c.window, &near) && !can_hold(&near, &c.window));
        let mut with = w.clone();
        with.close_ups = vec![Arc::new(c.clone())];
        let f = bake(&with, &ready, near, natural, parent(&with, &near), &|_| true, None).unwrap();
        // It has the shape of the land around it, whatever is set now.
        let again = bake(&with, &ready, near, LandShape { slopes: -100, ..natural }, parent(&with, &near), &|_| true, None).unwrap();
        assert!(again.shape.is_natural() && f.height_m == again.height_m, "not the same each time");
        let coarse = |i: usize| c.window.place(near.dir((i % 256) as f64, (i / 256) as f64)).map(|(x, y)| y.round() as usize * 256 + x.round() as usize).unwrap();
        let off = (0..256 * 256).map(|i| (f.top_m(i) - c.top_m(coarse(i))) as f64).sum::<f64>() / 65536.0;
        assert!(off.abs() < 40.0, "{off} m higher than before");
        let unlike = (0..256 * 256).filter(|&i| (f.is_sea(i) || f.is_lake(i)) != (c.is_sea(coarse(i)) || c.is_lake(coarse(i)))).count();
        assert!(unlike < 65536 / 20, "{unlike} samples of water have become land or land water");
        // In the middle, within one coarse sample. (At the edge other rivers may join a little earlier or later.)
        let by = (c.window.cell_m() / near.cell_m()).ceil() as usize;
        let middle = |v: usize| v % 256 + by >= 128 && v % 256 <= 128 + by && v / 256 + by >= 128 && v / 256 <= 128 + by;
        let most = (0..256 * 256).filter(|&i| middle(i)).map(|i| f.drainage_km2[i]).fold(0.0, f32::max);
        assert!((0.9..1.1).contains(&(most / c.drainage_km2[place])), "the river has {most} km² instead of {}", c.drainage_km2[place]);
        for i in 0..256 * 256 {
            assert!(f.is_sea(i) || f.top_m(f.receiver[i] as usize) <= f.top_m(i), "uphill");
        }

        // Without the history that came with the world, as after loading, it is the same land.
        assert!(w.history.is_some());
        let mut loaded = w.clone();
        loaded.history = None;
        let again = bake(&loaded, &prepare(&loaded, &|_| true).unwrap(), window, natural, None, &|_| true, None).unwrap();
        assert!(c.height_m == again.height_m && c.receiver == again.receiver, "another land after loading");
    }
}
