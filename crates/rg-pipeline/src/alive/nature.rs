//! Seas, lakes, rivers, fjords and mountain ranges worth a name (alive-world.md §6.4). Like the
//! people, they are found on Normal's ground, so they are the same at every preset. Only the fjords
//! are those of the world itself: Ultra has others than Normal.

use rg_terrain::{is_land, lake_share};
use rg_geo::DetMath;
use std::collections::BTreeMap;
use super::{REACH_RAD, culture_of, rg_realms::{NOBODY, Realms}, rg_settle::SettlementId};
use crate::fjords::whole;
use crate::river_lines::Courses;
use crate::{Hydrology, vector::trace_rivers};
use glam::DVec3;
use rg_erosion::fjords::FjordReach;
use rg_geo::CubeField;
use rg_names::Kind;
use rg_tectonics::grid::Grid;
use serde::{Deserialize, Serialize};

// What is large enough for a name, km². Chosen by eye on seeds 1 and 3.
const OCEAN: f64 = 15.0e6;
const SEA: f64 = 150.0e3;
const BAY: f64 = 700.0e3;
const LAKE: f64 = 5.0e3;
const RANGE: f64 = 50.0e3;
const RIVER_BASIN: f64 = 50.0e3;
const RIVER_KM: f64 = 400.0;
const FJORD_KM: f64 = 40.0;
/// Two basins of a sea are one when the strait between them is wider than this share of the
/// smaller one.
const STRAIT: f64 = 0.6;
/// A range longer than this is cut into several.
const LONGEST_RANGE_KM: f64 = 2200.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum What {
    Ocean,
    Sea,
    /// A small sea, open to a larger one.
    Bay,
    Lake,
    River,
    Mountains,
    Fjord,
}

impl What {
    pub fn kind(self) -> Kind {
        match self {
            What::Ocean | What::Sea | What::Bay => Kind::Sea,
            What::Lake => Kind::Lake,
            What::River => Kind::River,
            What::Mountains => Kind::Mountain,
            What::Fjord => Kind::Fjord,
        }
    }

    /// As on a map: "Lake Orrun". The kind of water is not part of the name itself, unless
    /// somebody typed it: "Gulf of Orrun" stays as it is.
    pub fn title(self, name: &str) -> String {
        let said: &[&str] = match self {
            What::Ocean | What::Sea | What::Bay => &["ocean", "sea", "bay", "gulf", "strait", "straits", "sound", "channel", "lagoon", "waters"],
            What::Lake => &["lake", "lakes", "sea", "loch", "lagoon", "waters"],
            What::Mountains => &["mountain", "mountains", "mount", "mounts", "range", "ranges", "alps", "hills", "highlands", "peaks"],
            What::Fjord => &["fjord", "fiord", "sound", "inlet", "firth", "loch", "bay", "arm", "channel"],
            What::River => &[],
        };
        if name.split_whitespace().any(|w| said.contains(&w.to_lowercase().as_str())) {
            return name.to_string();
        }
        match self {
            What::Ocean => format!("{name} Ocean"),
            What::Sea => format!("{name} Sea"),
            What::Bay => format!("{name} Bay"),
            What::Lake => format!("Lake {name}"),
            What::River => name.to_string(),
            What::Mountains => format!("{name} Mountains"),
            What::Fjord => format!("{name} Fjord"),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Place {
    pub what: What,
    /// A cell of the society grid: a sea's or lake's widest spot, a river's or fjord's mouth, a
    /// range's highest place. Unique among places of one `Kind`.
    pub id: u32,
    /// The `CultureId` that names it.
    pub culture: u32,
    /// Where its name goes.
    pub at: DVec3,
    /// From there to its edge; for a range or a fjord, half its length.
    pub room_km: f64,
    /// A river's or fjord's course down to its mouth, or the two ends of a range.
    pub line: Vec<DVec3>,
    /// A river's basin, otherwise its own area.
    pub area_km2: f64,
    /// The highest place of a range, the bottom of a fjord (below 0); otherwise 0.
    pub summit_m: f64,
    /// What a river flows into, or the fjord this one is an arm of (index in the same list).
    pub into: Option<u16>,
}

pub(super) struct Input<'a> {
    pub radius_km: f64,
    pub height_m: &'a CubeField<f32>,
    pub hydrology: &'a Hydrology,
    pub realms: &'a Realms,
}

const NONE: u32 = u32::MAX;

/// Seas first, then lakes, ranges and rivers, each with the largest first. And which sea or lake
/// each cell belongs to.
pub(super) fn find(input: &Input) -> (Vec<Place>, CubeField<u16>) {
    let grid = super::society_grid();
    // Above 0 exactly where the globe has land.
    let height: Vec<f32> = grid.dir.iter().map(|&d| (input.height_m.sample(d), is_land(input.height_m, d))).map(|(h, land)| if land { h.max(1.0) } else { h.min(0.0) }).collect();
    // As the globe shows them (`layers.rs`): 2 m of water make a lake.
    let depth = &input.hydrology.lake_depth_m;
    let deep = CubeField { res: depth.res, data: depth.data.iter().map(|m| m - 2.0).collect() };
    let lake: Vec<bool> = grid.dir.iter().zip(&height).map(|(&d, &h)| h > 0.0 && lake_share(&deep, d) > 0.0).collect();
    let f = Finder { input, grid, height, lake };
    let mut out = Vec::new();
    let mut water = vec![NONE; f.grid.n];
    f.seas(&mut out, &mut water);
    f.lakes(&mut out, &mut water);
    f.ranges(&mut out);
    f.rivers(&mut out, &water);
    let cells = f.grid.sample_node.iter().map(|&n| if water[n as usize] == NONE { NOBODY } else { water[n as usize] as u16 });
    let water = CubeField { res: f.grid.res, data: cells.collect() };
    (out, water)
}

struct Finder<'a> {
    input: &'a Input<'a>,
    grid: Grid,
    height: Vec<f32>,
    lake: Vec<bool>,
}

impl Finder<'_> {
    fn area_km2(&self, node: usize) -> f64 {
        self.grid.weight[node] as f64 * 4.0 * std::f64::consts::PI * self.input.radius_km.powi_det(2)
    }

    /// The culture that lives on most of these nodes (coastal waters belong to the coast's);
    /// where nobody does, the nearest.
    fn culture(&self, nodes: impl Iterator<Item = usize>, at: usize) -> Option<u32> {
        let r = self.input.realms;
        let mut count = vec![0usize; r.cultures.len()];
        for n in nodes {
            if let Some(c) = count.get_mut(r.culture.data[self.grid.node_sample[n] as usize] as usize) {
                *c += 1;
            }
        }
        // The first of the largest: ties go to the older culture.
        let most = (0..count.len()).rev().max_by_key(|&c| count[c]).filter(|&c| count[c] > 0);
        most.map(|c| &r.cultures[c]).or_else(|| culture_of(r, self.grid.node_sample[at] as usize, self.grid.dir[at])).map(|c| c.id.0)
    }

    /// Connected groups of the nodes in `of`, largest first.
    fn groups(&self, of: &[bool]) -> Vec<Vec<usize>> {
        let mut seen = vec![false; of.len()];
        let mut groups = Vec::new();
        for start in 0..of.len() {
            if !of[start] || std::mem::replace(&mut seen[start], true) {
                continue;
            }
            let mut group = vec![start];
            let mut next = 0;
            while next < group.len() {
                for &m in self.grid.neighbors(group[next]) {
                    if of[m as usize] && !std::mem::replace(&mut seen[m as usize], true) {
                        group.push(m as usize);
                    }
                }
                next += 1;
            }
            groups.push(group);
        }
        groups.sort_by_key(|g| (std::cmp::Reverse(g.len()), g[0]));
        groups
    }

    /// Distance of every node to the nearest one where `of` is false, radians.
    fn inside(&self, of: &[bool]) -> Vec<f32> {
        let edge: Vec<u32> = (0..of.len()).filter(|&n| !of[n]).map(|n| n as u32).collect();
        self.grid.nearest_source(&edge, std::f32::consts::PI).dist_rad
    }

    /// Water is cut into basins where it narrows: from each widest spot a basin grows towards
    /// the coast, and where two meet in a wide strait they become one.
    fn seas(&self, out: &mut Vec<Place>, water: &mut [u32]) {
        let sea: Vec<bool> = self.height.iter().map(|&h| h <= 0.0).collect();
        if sea.iter().all(|&s| s) {
            return;
        }
        let width = self.inside(&sea);
        let mut order: Vec<usize> = (0..sea.len()).filter(|&n| sea[n]).collect();
        order.sort_by(|&a, &b| width[b].total_cmp(&width[a]).then(a.cmp(&b)));
        // A basin is known by its widest node.
        let mut basin = vec![NONE; sea.len()];
        let mut part_of: Vec<u32> = (0..sea.len() as u32).collect();
        fn root(part_of: &mut [u32], mut b: u32) -> u32 {
            while part_of[b as usize] != b {
                part_of[b as usize] = part_of[part_of[b as usize] as usize];
                b = part_of[b as usize];
            }
            b
        }
        for &n in &order {
            let widest = self.grid.neighbors(n).iter().filter(|&&m| basin[m as usize] != NONE).max_by(|&&a, &&b| width[a as usize].total_cmp(&width[b as usize]).then(b.cmp(&a)));
            let Some(&widest) = widest else {
                basin[n] = n as u32;
                continue;
            };
            let mut here: Vec<u32> = self.grid.neighbors(n).iter().map(|&m| basin[m as usize]).filter(|&b| b != NONE).map(|b| root(&mut part_of, b)).collect();
            here.sort_by(|&a, &b| width[b as usize].total_cmp(&width[a as usize]).then(a.cmp(&b)));
            here.dedup();
            for &smaller in &here[1..] {
                if width[n] as f64 > STRAIT * width[smaller as usize] as f64 {
                    part_of[smaller as usize] = here[0];
                }
            }
            basin[n] = basin[widest as usize];
        }
        let mut nodes: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
        for &n in &order {
            let b = root(&mut part_of, basin[n]);
            basin[n] = b;
            nodes.entry(b).or_default().push(n);
        }
        let mut basins: Vec<(f64, u32, Vec<usize>)> = nodes.into_iter().map(|(b, ns)| (ns.iter().map(|&n| self.area_km2(n)).sum(), b, ns)).collect();
        basins.retain(|b| b.0 >= SEA);
        basins.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut larger: Vec<u32> = Vec::new(); // the basins before this one
        for (area_km2, b, ns) in basins {
            let open = ns.iter().any(|&n| self.grid.neighbors(n).iter().any(|&m| larger.contains(&basin[m as usize])));
            larger.push(b);
            let what = if area_km2 >= OCEAN { What::Ocean } else if area_km2 < BAY && open { What::Bay } else { What::Sea };
            let Some(culture) = self.culture(ns.iter().copied(), b as usize) else { continue };
            ns.iter().for_each(|&n| water[n] = out.len() as u32);
            out.push(self.spot(what, b as usize, culture, width[b as usize], area_km2));
        }
    }

    /// Something without a line, named at its widest node.
    fn spot(&self, what: What, at: usize, culture: u32, width_rad: f32, area_km2: f64) -> Place {
        let room_km = width_rad as f64 * self.input.radius_km;
        Place { what, id: self.grid.node_sample[at], culture, at: self.grid.dir[at], room_km, line: Vec::new(), area_km2, summit_m: 0.0, into: None }
    }

    fn lakes(&self, out: &mut Vec<Place>, water: &mut [u32]) {
        let width = self.inside(&self.lake);
        for group in self.groups(&self.lake) {
            let area_km2 = group.iter().map(|&n| self.area_km2(n)).sum();
            let at = *group.iter().max_by(|&&a, &&b| width[a].total_cmp(&width[b]).then(b.cmp(&a))).expect("groups aren't empty");
            let Some(culture) = self.culture(group.iter().copied(), at).filter(|_| area_km2 >= LAKE) else { continue };
            group.iter().for_each(|&n| water[n] = out.len() as u32);
            out.push(self.spot(What::Lake, at, culture, width[at], area_km2));
        }
    }

    /// Mountains stand out of the land around them. High plains don't.
    fn ranges(&self, out: &mut Vec<Place>) {
        let g = &self.grid;
        let mut around: Vec<f32> = self.height.iter().map(|h| h.max(0.0)).collect();
        for _ in 0..40 {
            // Averages over about 200 km around in the end.
            around = (0..g.n).map(|n| (around[n] + g.neighbors(n).iter().map(|&m| around[m as usize]).sum::<f32>()) / (1 + g.neighbors(n).len()) as f32).collect();
        }
        let high: Vec<bool> = (0..g.n).map(|n| self.height[n] > 900.0 && self.height[n] - around[n] > 350.0 && !self.lake[n]).collect();
        let mut summit = vec![0.0f32; g.n];
        for (k, _, _, _, d) in self.input.height_m.iter_samples() {
            let n = g.nearest_node(d);
            summit[n] = summit[n].max(self.input.height_m.data[k]);
        }
        let mut parts: Vec<Vec<usize>> = Vec::new();
        for group in self.groups(&high) {
            self.cut(group, &mut parts);
        }
        let mut found: Vec<Place> = Vec::new();
        for group in parts {
            let area_km2: f64 = group.iter().map(|&n| self.area_km2(n)).sum();
            if area_km2 < RANGE {
                continue;
            }
            let top = *group.iter().max_by(|&&a, &&b| summit[a].total_cmp(&summit[b]).then(b.cmp(&a))).expect("not empty");
            let middle = group.iter().map(|&n| g.dir[n]).sum::<DVec3>().normalize_or(g.dir[top]);
            let at = *group.iter().max_by(|&&a, &&b| g.dir[a].dot(middle).total_cmp(&g.dir[b].dot(middle)).then(b.cmp(&a))).expect("not empty");
            let (line, half_rad) = self.axis(&group, g.dir[at]);
            let Some(culture) = self.culture(group.iter().copied(), at) else { continue };
            let place = self.spot(What::Mountains, at, culture, half_rad, area_km2);
            found.push(Place { id: g.node_sample[top], line, summit_m: summit[top] as f64, ..place });
        }
        found.sort_by(|a, b| b.area_km2.total_cmp(&a.area_km2).then(a.id.cmp(&b.id)));
        out.extend(found);
    }

    /// Cut a long range across, in halves, until every piece is short enough for one name.
    fn cut(&self, group: Vec<usize>, out: &mut Vec<Vec<usize>>) {
        let far = |from: DVec3| *group.iter().min_by(|&&a, &&b| self.grid.dir[a].dot(from).total_cmp(&self.grid.dir[b].dot(from)).then(a.cmp(&b))).expect("not empty");
        let a = self.grid.dir[far(self.grid.dir[group[0]])];
        let b = self.grid.dir[far(a)];
        if a.angle_between(b) * self.input.radius_km <= LONGEST_RANGE_KM {
            return out.push(group);
        }
        let (one, two): (Vec<usize>, Vec<usize>) = group.iter().partition(|&&n| self.grid.dir[n].dot(a) > self.grid.dir[n].dot(b));
        self.cut(one, out);
        self.cut(two, out);
    }

    /// The long axis through `at`, as its two ends, and half its length.
    fn axis(&self, group: &[usize], at: DVec3) -> (Vec<DVec3>, f32) {
        let (x, y) = at.any_orthonormal_pair();
        let flat: Vec<(f64, f64)> = group.iter().map(|&n| (self.grid.dir[n].dot(x), self.grid.dir[n].dot(y))).collect();
        let sum = |f: &dyn Fn(&(f64, f64)) -> f64| flat.iter().map(f).sum::<f64>();
        let angle = 0.5 * (2.0 * sum(&|p| p.0 * p.1)).atan2_det(sum(&|p| p.0 * p.0) - sum(&|p| p.1 * p.1));
        let along = x * angle.cos_det() + y * angle.sin_det();
        // Not to the outermost cell: a lone spur isn't the range.
        let mut t: Vec<f64> = group.iter().map(|&n| self.grid.dir[n].dot(along)).collect();
        t.sort_by(f64::total_cmp);
        let (t0, t1) = (t[t.len() / 20], t[t.len() - 1 - t.len() / 20]);
        (vec![(at + along * t0).normalize(), (at + along * t1).normalize()], (0.5 * (t1 - t0)) as f32)
    }

    fn rivers(&self, out: &mut Vec<Place>, water: &[u32]) {
        let segments = &self.input.hydrology.rivers;
        let areas: Vec<f32> = segments.iter().map(|s| s.area_km2).collect();
        let courses = Courses::new(segments, &[]);
        // The index in `out` of each river that gets a name. The largest come first, so a river
        // is there before those that flow into it.
        let mut named: Vec<Option<u16>> = Vec::new();
        for river in trace_rivers(&courses, &areas) {
            named.push(None);
            let mut line: Vec<DVec3> = river.reaches.iter().map(|&i| segments[i].from).collect();
            let last = segments[river.reaches[river.reaches.len() - 1]].to;
            line.push(last);
            let length_km = line.windows(2).map(|p| p[0].angle_between(p[1])).sum::<f64>() * self.input.radius_km;
            let mouth = line[line.len() - 1];
            let id = SettlementId::at(&self.grid, mouth).0;
            let taken = out.iter().any(|p| p.what == What::River && p.id == id);
            if river.area_km2 < RIVER_BASIN || length_km < RIVER_KM || taken {
                continue;
            }
            // For labels: a point every 25 km will do.
            let mut kept = line[0];
            line.retain(|&d| {
                let far = d == kept || d == last || d.angle_between(kept) * self.input.radius_km > 25.0;
                if far {
                    kept = d;
                }
                far
            });
            let end = self.grid.nearest_node(mouth);
            let nodes = line.iter().map(|&d| self.grid.nearest_node(d));
            let Some(culture) = self.culture(nodes, end) else { continue };
            let around = std::iter::once(end).chain(self.grid.neighbors(end).iter().map(|&m| m as usize));
            let sea_or_lake = around.map(|n| water[n]).find(|&w| w != NONE).map(|w| w as u16);
            let into = river.joins.map_or(sea_or_lake, |j| named.get(j).copied().flatten());
            *named.last_mut().expect("just added") = Some(out.len() as u16);
            out.push(Place { what: What::River, id, culture, at: line[line.len() / 2], room_km: 0.0, line, area_km2: river.area_km2, summit_m: 0.0, into });
        }
    }
}

/// The fjords worth a name, after everything else in `places`.
pub(super) fn add_fjords(places: &mut Vec<Place>, reaches: &[FjordReach], realms: &Realms, radius_km: f64) {
    let grid = super::society_grid();
    let all = whole(reaches);
    let mut named: Vec<Option<u16>> = vec![None; all.len()];
    let mut taken = std::collections::BTreeSet::new();
    for (k, fjord) in all.iter().enumerate() {
        let of = |i: &usize| &reaches[*i];
        let mut line: Vec<DVec3> = fjord.reaches.iter().rev().map(|i| of(i).from).collect();
        let mouth = of(&fjord.reaches[0]).to;
        line.push(mouth);
        let km = |r: &FjordReach| r.from.angle_between(r.to) * radius_km;
        let length_km: f64 = fjord.reaches.iter().map(|i| km(of(i))).sum();
        let id = SettlementId::at(&grid, mouth).0;
        let Some(culture) = culture_of(realms, id as usize, mouth).filter(|_| length_km >= FJORD_KM) else { continue };
        if !taken.insert(id) {
            continue;
        }
        let area_km2 = fjord.reaches.iter().map(|i| km(of(i)) * 0.5e-3 * (of(i).width_m[0] + of(i).width_m[1]) as f64).sum();
        let deepest = fjord.reaches.iter().map(|i| of(i).depth_m[1]).fold(0.0, f32::max);
        named[k] = Some(places.len() as u16);
        places.push(Place {
            what: What::Fjord,
            id,
            culture: culture.id.0,
            at: line[line.len() / 2],
            room_km: 0.5 * length_km,
            line,
            area_km2,
            summit_m: -deepest as f64,
            into: fjord.into.and_then(|j| named[j]),
        });
    }
}

/// The nearest point on a river that drains more than `least_km2`, or `d` when there is none close by.
pub(super) fn onto_river(fine: &Hydrology, d: DVec3, least_km2: f64) -> DVec3 {
    let flow = &fine.drainage_km2;
    let step = flow.spacing_rad();
    let rings = (REACH_RAD / step).ceil() as usize;
    let (x, y) = d.any_orthonormal_pair();
    let near = (0..=rings).find_map(|r| {
        let n = (6 * r).max(1);
        let ring = (0..n).map(|i| {
            let (s, c) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos_det();
            flow.nearest_dir((d + (x * c + y * s) * r as f64 * step).normalize())
        });
        ring.max_by(|a, b| flow.nearest(*a).total_cmp(&flow.nearest(*b))).filter(|&d| flow.nearest(d) as f64 > least_km2)
    });
    near.unwrap_or(d)
}

/// The large rivers of a finer world, each point with the next one down.
pub(super) struct Downriver {
    points: Vec<DVec3>,
    down: BTreeMap<[u32; 3], DVec3>,
}

/// Single precision, as rivers are saved: the end of one stretch is exactly the start of the next.
fn key(d: DVec3) -> [u32; 3] {
    d.as_vec3().to_array().map(f32::to_bits)
}

impl Downriver {
    pub(super) fn new(fine: &Hydrology, least_km2: f32) -> Downriver {
        let as_saved = |d: DVec3| d.as_vec3().as_dvec3();
        let large = || fine.rivers.iter().filter(|r| r.area_km2 > least_km2);
        Downriver { points: large().map(|r| as_saved(r.from)).collect(), down: large().map(|r| (key(r.from), as_saved(r.to))).collect() }
    }

    /// The course that goes the way of `line`, from near its start down to near its end. One river
    /// all the way: moving each point to the nearest river jumps between two that run side by side.
    pub(super) fn along(&self, line: &[DVec3]) -> Option<Vec<DVec3>> {
        let (start, end) = (*line.first()?, *line.last()?);
        let longest = 1.7 * line.windows(2).map(|p| p[0].distance(p[1])).sum::<f64>() + 4.0 * REACH_RAD;
        let beside = |p: DVec3| line.iter().map(|q| q.distance(p)).fold(f64::MAX, f64::min);
        let from = |p: DVec3| -> Option<(f64, Vec<DVec3>)> {
            let (mut path, mut length) = (vec![p], 0.0);
            // In a damaged file a piece can lead back to itself.
            for _ in 0..self.points.len() {
                let Some(&next) = self.down.get(&key(path[path.len() - 1])) else { break };
                length += next.distance(path[path.len() - 1]);
                if length > longest {
                    break;
                }
                path.push(next);
            }
            let to_end = |k: &usize| path[*k].distance(end);
            let last = (0..path.len()).min_by(|p, q| to_end(p).total_cmp(&to_end(q)))?;
            let off = to_end(&last);
            path.truncate(last + 1);
            let apart = path.iter().map(|&p| beside(p)).sum::<f64>() / path.len() as f64;
            (path.len() > 1 && off <= REACH_RAD).then_some((apart + off + p.distance(start), path))
        };
        let near = self.points.iter().filter(|p| p.distance(start) <= REACH_RAD);
        near.filter_map(|&p| from(p)).min_by(|p, q| p.0.total_cmp(&q.0)).map(|(_, path)| path)
    }
}

/// Move the courses onto the rivers of a finer world, where those are close by.
pub(super) fn follow_finer(places: &mut [Place], fine: &Hydrology) {
    // Upstream they are smaller, but far larger than the streams beside them.
    let courses = Downriver::new(fine, 8.0e3);
    for p in places.iter_mut().filter(|p| p.what == What::River) {
        if let Some(course) = courses.along(&p.line) {
            p.line = course;
        } else {
            p.line.iter_mut().for_each(|d| *d = onto_river(fine, *d, 8.0e3));
            p.line.dedup();
        }
        if p.line.len() < 2 {
            p.line = vec![p.at, p.at];
        }
        p.at = p.line[p.line.len() / 2];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;

    #[test]
    fn places_are_what_they_say() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let count = |f: &dyn Fn(&Place) -> bool| a.nature.iter().filter(|p| f(p)).count();
        assert!(count(&|p| p.what.kind() == Kind::Sea) > 0 && count(&|p| p.what == What::River) > 0);
        let mut ids: Vec<(Kind, u32)> = a.nature.iter().map(|p| (p.what.kind(), p.id)).collect();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), a.nature.len(), "every place has an id of its own");
        for p in &a.nature {
            assert!(a.name(p.what.kind(), p.id).is_some_and(|n| !n.text.is_empty()));
            let h = w.tectonics.height_m.sample(p.at);
            match p.what.kind() {
                Kind::Sea => assert!(h <= 0.0 && p.room_km > 0.0 && a.water_at(p.at) == Some(p)),
                Kind::Mountain => assert!(h > 500.0 && p.summit_m >= 900.0 && p.line.len() == 2),
                Kind::Fjord => assert!(p.line.len() >= 2 && p.summit_m < 0.0),
                Kind::River => {
                    assert!(p.line.len() >= 2);
                    assert!(p.into.is_none_or(|i| a.nature[i as usize].what != What::Mountains));
                }
                _ => assert!(h > 0.0 && a.water_at(p.at) == Some(p)),
            }
        }
    }

    #[test]
    fn long_fjords_have_names() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        // 60 km from the sea inland, with an arm of 50 km and one of 10.
        let mouth = a.society.settlements.iter().find(|t| t.port.is_some()).unwrap().dir;
        let (x, y) = mouth.any_orthonormal_pair();
        let at = |e: f64, n: f64| (mouth + (x * e + y * n) / 6371.0).normalize();
        let reach = |from, to, w| FjordReach { from, to, width_m: [w, w], depth_m: [500.0, 600.0] };
        let reaches = [reach(at(30.0, 0.0), mouth, 3000.0), reach(at(60.0, 0.0), at(30.0, 0.0), 2000.0), reach(at(30.0, 50.0), at(30.0, 0.0), 1000.0), reach(at(30.0, -10.0), at(30.0, 0.0), 1000.0)];
        let mut places = Vec::new();
        add_fjords(&mut places, &reaches, &a.realms, 6371.0);
        assert_eq!(places.len(), 2);
        assert_eq!((places[0].into, places[1].into), (None, Some(0)));
        assert!((places[0].room_km - 30.0).abs() < 0.1 && places[0].summit_m == -600.0 && places[0].line[2] == mouth);
        assert_eq!(What::Fjord.title("Sogne"), "Sogne Fjord");
    }

    #[test]
    fn typed_words_are_not_said_twice() {
        assert_eq!(What::Sea.title("Orrun"), "Orrun Sea");
        assert_eq!(What::Sea.title("Black Sea"), "Black Sea");
        assert_eq!(What::Bay.title("Gulf of Orrun"), "Gulf of Orrun");
        assert_eq!(What::Lake.title("lake Foo"), "lake Foo");
        assert_eq!(What::Mountains.title("Seaham"), "Seaham Mountains");
    }
}
