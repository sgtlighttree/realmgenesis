//! Landmarks: volcanoes, waterfalls, gorges, hot springs, passes, bridges, ferries and
//! lighthouses, and whatever the user puts on the map
//! (`docs/design/alive-world-roads-and-provinces.md` §6).
//!
//! A landmark is a claim about the terrain, so each one needs a reason in the terrain, and keeps
//! it as a sentence.

use rg_terrain::{is_land, lake_share};
use rg_geo::DetMath;
use super::{HandLandmark, What};
use glam::DVec3;
use rg_geo::CubeField;
use rg_realms::RiverStretch;
use rg_routes::{CrossingKind, RoadClass, Routes};
use rg_settle::{PortKind, SettlementClass, SettlementId, Society, TechLevel};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum LandmarkKind {
    Volcano,
    HotSpring,
    Waterfall,
    Gorge,
    Pass,
    Bridge,
    Ferry,
    Lighthouse,
    // Only by hand: nothing in the terrain tells where they are.
    Castle,
    Ruin,
    Temple,
    Battlefield,
    Mine,
    Other,
}

impl LandmarkKind {
    /// New ones go at the end: the position is part of `Landmark::key`.
    pub const ALL: [LandmarkKind; 14] = {
        use LandmarkKind::*;
        [Volcano, HotSpring, Waterfall, Gorge, Pass, Bridge, Ferry, Lighthouse, Castle, Ruin, Temple, Battlefield, Mine, Other]
    };

    pub fn word(self) -> &'static str {
        match self {
            LandmarkKind::Volcano => "Volcano",
            LandmarkKind::HotSpring => "Hot spring",
            LandmarkKind::Waterfall => "Waterfall",
            LandmarkKind::Gorge => "Gorge",
            LandmarkKind::Pass => "Mountain pass",
            LandmarkKind::Bridge => "Bridge",
            LandmarkKind::Ferry => "Ferry",
            LandmarkKind::Lighthouse => "Lighthouse",
            LandmarkKind::Castle => "Castle",
            LandmarkKind::Ruin => "Ruin",
            LandmarkKind::Temple => "Temple",
            LandmarkKind::Battlefield => "Battlefield",
            LandmarkKind::Mine => "Mine",
            LandmarkKind::Other => "Place",
        }
    }

    /// As on a map: "Mount Orrun". A name that somebody typed with the word in it stays as it is.
    pub fn title(self, name: &str) -> String {
        let (before, after, said): (&str, &str, &[&str]) = match self {
            LandmarkKind::Volcano => ("Mount ", "", &["mount", "mountain", "volcano", "peak"]),
            LandmarkKind::HotSpring => ("", " Springs", &["spring", "springs", "well", "wells", "bath", "baths"]),
            LandmarkKind::Waterfall => ("", " Falls", &["fall", "falls", "waterfall", "cataract", "cataracts"]),
            LandmarkKind::Gorge => ("", " Gorge", &["gorge", "canyon", "ravine", "chasm", "narrows"]),
            LandmarkKind::Pass => ("", " Pass", &["pass", "gap", "gate", "saddle"]),
            LandmarkKind::Bridge => ("", " Bridge", &["bridge", "bridges"]),
            LandmarkKind::Ferry => ("", " Ferry", &["ferry", "crossing"]),
            LandmarkKind::Lighthouse => ("", " Light", &["light", "lighthouse", "beacon"]),
            _ => return name.to_string(),
        };
        if name.is_empty() || name.split_whitespace().any(|w| said.contains(&w.to_lowercase().as_str())) {
            return name.to_string();
        }
        format!("{before}{name}{after}")
    }
}

/// What a landmark is called after. The rest have names of their own.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum NamedAfter {
    /// `SettlementId`.
    Town(u32),
    /// `Place::id` of a river.
    River(u32),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Landmark {
    pub kind: LandmarkKind,
    /// The cell of the society grid in which it was found or placed. Unique within its kind,
    /// apart from those by hand.
    pub cell: u32,
    pub at: DVec3,
    /// The `CultureId` that names it.
    pub culture: u32,
    pub after: Option<NamedAfter>,
    /// The reason it is there, as a sentence. Empty when the user put it there.
    pub why: String,
    /// What the user wrote about it.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
    /// The user took it away; it isn't shown.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub gone: bool,
}

/// The kind takes the bits above those of a cell.
const CELL_BITS: u32 = 20;
const BY_HAND: u32 = 1 << 28;

/// Kind, cell and whether it is by hand in one number: the id of its name.
pub fn key(kind: LandmarkKind, cell: u32, by_hand: bool) -> u32 {
    let k = LandmarkKind::ALL.iter().position(|&o| o == kind).expect("listed") as u32;
    k << CELL_BITS | cell | if by_hand { BY_HAND } else { 0 }
}

/// The other way round.
pub fn of_key(key: u32) -> Option<(LandmarkKind, u32, bool)> {
    let kind = LandmarkKind::ALL.get(((key & !BY_HAND) >> CELL_BITS) as usize)?;
    Some((*kind, key & ((1 << CELL_BITS) - 1), key & BY_HAND != 0))
}

impl Landmark {
    pub fn key(&self) -> u32 {
        key(self.kind, self.cell, self.by_hand)
    }
}

pub(super) struct Input<'a> {
    pub radius_km: f64,
    pub plate_id: &'a CubeField<u16>,
    /// As in `TectonicSnapshot`.
    pub crust: &'a CubeField<u8>,
    pub boundary: &'a CubeField<u8>,
    /// Normal's ground, like everything the people see.
    pub height_m: &'a CubeField<f32>,
    pub lake_depth_m: Option<&'a CubeField<f32>>,
    pub rivers: &'a [RiverStretch],
    pub nature: &'a [super::Place],
    pub society: &'a Society,
    pub routes: &'a Routes,
    pub tech: TechLevel,
}

/// Everything found in the terrain and on the roads. `culture` is still 0.
pub(super) fn find(input: &Input) -> Vec<Landmark> {
    let f = Finder { input, grid: super::society_grid(), radius_km: input.radius_km };
    let (volcanoes, rivers) = rg_tectonics::util::join(|| f.volcanoes(), || f.falls_and_gorges());
    let mut out = f.hot_springs(&volcanoes);
    out.extend(volcanoes);
    out.extend(rivers);
    f.on_roads(&mut out);
    f.lighthouses(&mut out);
    // One of a kind in each cell: the first is the more notable one.
    let mut seen = std::collections::BTreeSet::new();
    out.retain(|l| seen.insert((l.kind, l.cell)));
    out.sort_by_key(Landmark::key);
    out
}

/// Volcanoes stand this far behind a trench on Earth, km: the middle half of them (Syracuse &
/// Abers 2006).
const ARC_KM: [f64; 2] = [180.0, 275.0];
/// The farthest any of them stands from one.
const TRENCH_REACH_KM: f64 = 470.0;
/// Earth has one per 39 km of arc, far too many for a map. Own choice.
const VOLCANO_SPACING_KM: f64 = 200.0;
/// A volcano stands out by this much from the lowest land within 40 km. Own choice.
const VOLCANO_M: f32 = 300.0;
/// Share of land in a circle of 60 km; 0.5 would be a straight coast.
const POINT_LAND: f64 = 0.42;

/// Discharge from which a fall counts, m³/s.
const FALL_M3S: f32 = 20.0;
/// How much steeper than above and below, for the same water, and how much lower at its end (m).
/// Own choice, from seed 1: 4 times and 100 m leave 4 falls on a whole planet.
const FALL_STEEPER: f64 = 2.5;
const FALL_DROP_M: f64 = 60.0;
const FALL_SPACING_KM: f64 = 300.0;
/// Both banks this much higher than the river. The Iron Gates of the Danube have about as much;
/// at 10 km between points deeper ones hardly exist.
const GORGE_M: f32 = 300.0;
/// A bridge or ferry has its name from a town up to this far away, km.
const NEAR_KM: f64 = 40.0;
const GORGES: usize = 20;

struct Finder<'a> {
    input: &'a Input<'a>,
    grid: Grid,
    radius_km: f64,
}

impl Finder<'_> {
    fn km(&self, a: DVec3, b: DVec3) -> f64 {
        a.angle_between(b) * self.radius_km
    }

    fn height(&self, d: DVec3) -> f32 {
        self.input.height_m.sample(d)
    }

    fn is_dry(&self, d: DVec3) -> bool {
        self.is_land(d) && self.input.lake_depth_m.is_none_or(|l| lake_share(l, d) <= 0.0)
    }

    fn is_land(&self, d: DVec3) -> bool {
        is_land(self.input.height_m, d)
    }

    fn landmark(&self, kind: LandmarkKind, at: DVec3, after: Option<NamedAfter>, why: String) -> Landmark {
        Landmark { kind, cell: SettlementId::at(&self.grid, at).0, at, culture: 0, after, why, note: String::new(), by_hand: false, gone: false }
    }

    /// Points on rings around `d`, up to `km` away and about 8 km apart.
    fn around(&self, d: DVec3, km: f64) -> impl Iterator<Item = DVec3> {
        let (x, y) = d.any_orthonormal_pair();
        let radius_km = self.radius_km;
        let rings = (km / 8.0).ceil() as usize;
        (0..=rings).flat_map(move |r| {
            let n = (6 * r).max(1);
            (0..n).map(move |i| {
                let (s, c) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos_det();
                (d + (x * c + y * s) * (r as f64 / rings as f64 * km / radius_km)).normalize()
            })
        })
    }

    /// How much of the circle around `d` is land.
    fn land_share(&self, d: DVec3, km: f64) -> f64 {
        let (all, land) = self.around(d, km).fold((0, 0), |(n, l), p| (n + 1, l + usize::from(self.is_land(p))));
        land as f64 / all as f64
    }

    /// The best of `found` (highest number first), each at least `km` from those before it.
    fn spread_out(&self, mut found: Vec<(f64, DVec3, String)>, km: f64) -> Vec<(DVec3, String)> {
        found.sort_by(|p, q| q.0.total_cmp(&p.0).then(p.1.x.total_cmp(&q.1.x)));
        let mut out: Vec<(DVec3, String)> = Vec::new();
        for (_, at, why) in found {
            if out.iter().all(|o| self.km(o.0, at) >= km) {
                out.push((at, why));
            }
        }
        out
    }

    fn volcanoes(&self) -> Vec<Landmark> {
        let t = self.input;
        let grid = &self.grid;
        // Trenches: where ocean floor dives, one point for each cell. Between two continents
        // there is no volcano; that border has continental crust on both sides.
        let mut trench: BTreeMap<u32, DVec3> = BTreeMap::new();
        let mut plates: BTreeMap<u32, u16> = BTreeMap::new();
        for (k, _, _, _, d) in t.boundary.iter_samples() {
            if t.boundary.data[k] == 1 && t.crust.data[k] == 0 {
                let node = grid.nearest_node(d) as u32;
                trench.entry(node).or_insert(d);
                plates.entry(node).or_insert(t.plate_id.data[k]);
            }
        }
        let sources: Vec<u32> = trench.keys().copied().collect();
        let near = grid.nearest_source(&sources, ((TRENCH_REACH_KM + 40.0) / self.radius_km) as f32);
        let heights: Vec<f32> = par_map(grid.n, |a| self.height(grid.dir[a]));
        let from_trench = |a: usize| trench.get(&near.src[a]).map(|&d| self.km(d, grid.dir[a]));

        let mut arcs = Vec::new();
        let mut alone = Vec::new();
        for a in (0..grid.n).filter(|&a| heights[a] > 0.0) {
            let d = grid.dir[a];
            let own = t.plate_id.nearest(d);
            match from_trench(a) {
                Some(km) if (ARC_KM[0]..=ARC_KM[1]).contains(&km) => {
                    // An island of the diving plate itself has nothing diving under it.
                    let diving = plates[&near.src[a]] == own && t.crust.nearest(d) == 0;
                    if !diving {
                        arcs.push((heights[a] as f64, d, format!("The sea floor dives under this land; its trench lies {:.0} km away. Volcanoes stand about that far behind one.", (km / 10.0).round() * 10.0)));
                    }
                }
                None if heights[a] >= 1000.0 && t.crust.nearest(d) == 0 && self.land_share(d, 300.0) < 0.25 => {
                    alone.push((heights[a] as f64, d, "An island in the deep ocean, far from the edges of the plates: only a volcano builds that.".to_string()));
                }
                _ => {}
            }
        }
        let mut out = Vec::new();
        for (list, km) in [(arcs, VOLCANO_SPACING_KM), (alone, 150.0)] {
            for (d, why) in self.spread_out(list, km) {
                // On its summit.
                let top = self.around(d, 25.0).max_by(|p, q| self.height(*p).total_cmp(&self.height(*q))).unwrap_or(d);
                let low = self.around(top, 40.0).map(|p| self.height(p)).fold(f32::INFINITY, f32::min).max(0.0);
                if self.height(top) - low >= VOLCANO_M {
                    out.push(self.landmark(LandmarkKind::Volcano, top, None, why));
                }
            }
        }
        out
    }

    /// One near each volcano, and along rifts on land.
    fn hot_springs(&self, volcanoes: &[Landmark]) -> Vec<Landmark> {
        let mut out = Vec::new();
        for v in volcanoes {
            // In the lowest valley around it. Not every volcano has one.
            let valley = self.around(v.at, 60.0).filter(|d| self.km(*d, v.at) > 15.0 && self.is_dry(*d)).min_by(|p, q| self.height(*p).total_cmp(&self.height(*q)));
            if let Some(at) = valley.filter(|_| v.cell % 3 == 0) {
                out.push(self.landmark(LandmarkKind::HotSpring, at, None, "A volcano nearby heats the water in the ground.".into()));
            }
        }
        let t = self.input;
        let rift: Vec<(f64, DVec3, String)> = t
            .boundary
            .iter_samples()
            .filter(|s| t.boundary.data[s.0] == 2 && t.crust.data[s.0] == 1 && self.is_dry(s.4))
            .map(|s| (-self.height(s.4) as f64, s.4, "Two plates drift apart here, and the ground is hot not far below.".to_string()))
            .collect();
        out.extend(self.spread_out(rift, 350.0).into_iter().map(|(at, why)| self.landmark(LandmarkKind::HotSpring, at, None, why)));
        out
    }

    /// The river with a name that runs through this place.
    fn river_at(&self, d: DVec3, km: f64) -> Option<u32> {
        let far = |p: &super::Place| p.line.iter().map(|&q| self.km(q, d)).fold(f64::INFINITY, f64::min);
        let rivers = self.input.nature.iter().filter(|p| p.what == What::River);
        rivers.map(|p| (far(p), p.id)).filter(|r| r.0 <= km).min_by(|p, q| p.0.total_cmp(&q.0)).map(|r| r.1)
    }

    fn falls_and_gorges(&self) -> Vec<Landmark> {
        let rivers = self.input.rivers;
        let bits = |d: DVec3| d.to_array().map(f64::to_bits);
        // The stretch that begins at each point, and the largest one that ends there.
        let mut from: BTreeMap<[u64; 3], usize> = BTreeMap::new();
        let mut into: BTreeMap<[u64; 3], usize> = BTreeMap::new();
        for (k, r) in rivers.iter().enumerate() {
            from.insert(bits(r.from), k);
            let best = into.entry(bits(r.to)).or_insert(k);
            if rivers[*best].discharge_m3s < r.discharge_m3s {
                *best = k;
            }
        }
        let drop: Vec<f64> = par_map(rivers.len(), |k| (self.height(rivers[k].from).max(0.0) - self.height(rivers[k].to).max(0.0)) as f64);
        // How steep, compared with what a river of its size would be: slope × area^0.45.
        let steep = |k: usize| drop[k].max(1.0) / self.km(rivers[k].from, rivers[k].to).max(0.1) * (rivers[k].discharge_m3s as f64).powf_det(0.45);
        let median = |next: &dyn Fn(usize) -> Option<usize>, start: usize| -> Option<f64> {
            let mut three = Vec::new();
            let mut at = start;
            while three.len() < 3 {
                at = next(at)?;
                three.push(steep(at));
            }
            three.sort_by(f64::total_cmp);
            Some(three[1])
        };
        let up = |k: usize| into.get(&bits(rivers[k].from)).copied();
        let down = |k: usize| from.get(&bits(rivers[k].to)).copied();
        let mut falls = Vec::new();
        let mut gorges = Vec::new();
        for (k, r) in rivers.iter().enumerate().filter(|(_, r)| r.discharge_m3s >= FALL_M3S) {
            let middle = (r.from + r.to).normalize();
            if drop[k] >= FALL_DROP_M && self.is_dry(r.from) && self.is_dry(r.to) {
                let around = median(&up, k).zip(median(&down, k)).map(|(a, b)| a.max(b));
                if around.is_some_and(|m| steep(k) >= FALL_STEEPER * m) {
                    let why = "Here the river falls steeply, between gentle stretches above and below. How high the falls are, a map of this scale can't tell.";
                    falls.push((drop[k] * (r.discharge_m3s as f64).sqrt(), middle, why.to_string()));
                }
            }
            if r.discharge_m3s >= 100.0 {
                // High ground on both sides.
                let across = (r.to - r.from).cross(middle).normalize_or(DVec3::X);
                let side = |s: f64| (1..=3).map(|n| self.height((middle + across * (s * n as f64 * 9.0 / self.radius_km)).normalize())).fold(0.0, f32::max);
                let deep = side(1.0).min(side(-1.0)) - self.height(middle).max(0.0);
                if deep >= GORGE_M {
                    let why = format!("The land on both banks rises more than {:.0} m above the river within 27 km.", (deep / 100.0).floor() * 100.0);
                    gorges.push((deep as f64, middle, why));
                }
            }
        }
        let mut called = std::collections::BTreeSet::new();
        let mut out = Vec::new();
        for (kind, list, km, most) in [(LandmarkKind::Waterfall, falls, FALL_SPACING_KM, usize::MAX), (LandmarkKind::Gorge, gorges, 300.0, GORGES)] {
            for (at, why) in self.spread_out(list, km).into_iter().take(most) {
                // The first on a river has the river's name.
                let river = self.river_at(at, 15.0).filter(|id| called.insert((kind, *id)));
                out.push(self.landmark(kind, at, river.map(NamedAfter::River), why));
            }
        }
        out
    }

    /// Passes, and the greatest bridges and ferries of the main roads.
    fn on_roads(&self, out: &mut Vec<Landmark>) {
        let r = self.input.routes;
        let class = |road: u32| r.roads[road as usize].class;
        let mut passes: Vec<_> = r.passes.iter().filter(|p| class(p.road) != RoadClass::Trail).collect();
        passes.sort_by_key(|p| class(p.road) != RoadClass::Main); // stable: main roads first
        for p in passes {
            if out.iter().all(|o| o.kind != LandmarkKind::Pass || self.km(o.at, p.at) >= 30.0) {
                let kind = if class(p.road) == RoadClass::Main { "main road" } else { "road" };
                let why = format!("The {kind} crosses the mountains here, at about {:.0} m.", (p.height_m as f64 / 50.0).round() * 50.0);
                out.push(self.landmark(LandmarkKind::Pass, p.at, None, why));
            }
        }
        let mut crossings: Vec<_> = r.crossings.iter().filter(|c| class(c.road) == RoadClass::Main && c.kind != CrossingKind::Ford).collect();
        crossings.sort_by(|p, q| q.discharge_m3s.total_cmp(&p.discharge_m3s));
        let mut called = std::collections::BTreeSet::new();
        for c in crossings {
            let (kind, by) = if c.kind == CrossingKind::Bridge { (LandmarkKind::Bridge, "on a bridge") } else { (LandmarkKind::Ferry, "by ferry: it is too wide for a bridge") };
            if out.iter().any(|o| matches!(o.kind, LandmarkKind::Bridge | LandmarkKind::Ferry) && self.km(o.at, c.at) < 60.0) {
                continue;
            }
            let near = self.input.society.settlements.iter().map(|t| (self.km(t.dir, c.at), t.id.0)).min_by(|p, q| p.0.total_cmp(&q.0));
            let near = near.filter(|n| n.0 <= NEAR_KM).map(|n| NamedAfter::Town(n.1));
            let river = self.river_at(c.at, 5.0).map(NamedAfter::River);
            let after = [near, river].into_iter().flatten().find(|n| called.insert(*n));
            let why = format!("The main road crosses the river {by}. It carries about {} m³ of water a second.", two_figures(c.discharge_m3s as f64));
            out.push(self.landmark(kind, c.at, after, why));
        }
    }

    /// On points that stick out into the sea, near the ports with the most ships.
    fn lighthouses(&self, out: &mut Vec<Landmark>) {
        let great = |c: SettlementClass| c >= if self.input.tech >= TechLevel::EarlyModern { SettlementClass::Town } else { SettlementClass::City };
        let ports = self.input.society.settlements.iter().filter(|t| t.port.is_some_and(|p| p.kind == PortKind::Sea) && great(t.class));
        let knot = |id: u32| self.input.routes.knots.iter().position(|k| k.town == Some(id));
        for t in ports {
            let Some(knot) = knot(t.id.0) else { continue };
            let lines: Vec<&Vec<DVec3>> = self.input.routes.sea.iter().filter(|s| !s.river && s.ends.contains(&(knot as u32))).map(|s| &s.line).collect();
            if lines.len() < 2 {
                continue;
            }
            let beside_sea = |d: DVec3| self.around(d, 8.0).any(|p| !self.is_land(p));
            let seen = |d: DVec3| lines.iter().any(|l| l.iter().any(|&p| self.km(p, d) < 30.0));
            let points = self.around(t.dir, 60.0).filter(|&d| self.is_dry(d) && beside_sea(d) && seen(d));
            let best = points.map(|d| (self.land_share(d, 60.0), d)).filter(|p| p.0 < POINT_LAND).min_by(|p, q| p.0.total_cmp(&q.0));
            if let Some((_, at)) = best.filter(|b| out.iter().all(|o| o.kind != LandmarkKind::Lighthouse || self.km(o.at, b.1) >= 60.0)) {
                let why = format!("A point that reaches into the sea on the way to a great port; {} sea routes lead there.", lines.len());
                out.push(self.landmark(LandmarkKind::Lighthouse, at, Some(NamedAfter::Town(t.id.0)), why));
            }
        }
    }
}

fn two_figures(n: f64) -> String {
    let step = 10f64.powf_det(n.max(1.0).log10_det().floor() - 1.0).max(1.0);
    format!("{:.0}", (n / step).round() * step)
}

/// The generator's landmarks (those not `by_hand` in `found`) with the user's edits of this world
/// on them. `reach_rad`: how far an edit looks for its landmark.
pub(super) fn with_edits(found: &[Landmark], edits: &[&HandLandmark], reach_rad: f64) -> Vec<Landmark> {
    let clean = |l: &Landmark| Landmark { gone: false, note: String::new(), ..l.clone() };
    let mut out: Vec<Landmark> = found.iter().filter(|l| !l.by_hand).map(clean).collect();
    for (e, i) in edits.iter().zip(targets(&out, edits, reach_rad)) {
        if let Some(l) = i.map(|i| &mut out[i]) {
            (l.gone, l.note) = (e.gone, e.note.clone());
        }
    }
    for e in edits.iter().filter(|e| e.added) {
        out.push(Landmark { kind: e.kind, cell: e.cell, at: e.at, culture: 0, after: None, why: String::new(), note: e.note.clone(), by_hand: true, gone: false });
    }
    out.sort_by_key(Landmark::key);
    out.dedup_by_key(|l| l.key()); // only a damaged file has the same edit twice
    out
}

/// Which generated landmark each edit speaks of (index into `all`): the same one, or the closest
/// of its kind that no other edit is for. `None` too for those that add one.
pub(super) fn targets(all: &[Landmark], edits: &[&HandLandmark], reach_rad: f64) -> Vec<Option<usize>> {
    let made: Vec<(u64, usize)> = all.iter().enumerate().filter(|(_, l)| !l.by_hand).map(|(i, l)| (l.key() as u64, i)).collect();
    let things: Vec<u64> = made.iter().map(|m| m.0).collect();
    let mine: Vec<u64> = edits.iter().filter(|e| !e.added).map(|e| key(e.kind, e.cell, false) as u64).collect();
    let mut found = super::edits::landmark_places(&mine, &things, reach_rad).into_iter();
    let target = |e: &&HandLandmark| {
        let id = if e.added { None } else { found.next().flatten() }?;
        made.iter().find(|m| m.0 == id).map(|m| m.1)
    };
    edits.iter().map(target).collect()
}

/// Edits of landmarks that aren't there now.
pub(super) fn waiting(all: &[Landmark], edits: &[&HandLandmark], reach_rad: f64) -> usize {
    edits.iter().zip(targets(all, edits, reach_rad)).filter(|(e, found)| !e.added && found.is_none()).count()
}

/// Onto the ground of a finer world: summits, rivers and coasts are close by, but not in the same
/// spot. `were` and `are`: the passes and crossings of the roads before and after they moved.
pub(super) fn follow_finer(all: &mut [Landmark], were: &[DVec3], are: &[DVec3], height_m: &CubeField<f32>, hy: &crate::Hydrology, radius_km: f64) {
    let step = height_m.spacing_rad().max(2.0 / radius_km);
    for l in all.iter_mut().filter(|l| !l.by_hand) {
        let from = l.at;
        let (x, y) = from.any_orthonormal_pair();
        let near = |km: f64| {
            let rings = (km / radius_km / step).ceil() as usize;
            (0..=rings).flat_map(move |r| {
                let n = (6 * r).max(1);
                (0..n).map(move |i| {
                    let (s, c) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos_det();
                    (from + (x * c + y * s) * (r as f64 * step)).normalize()
                })
            })
        };
        let dry = |d: &DVec3| is_land(height_m, *d) && lake_share(&hy.lake_depth_m, *d) <= 0.0;
        let highest = |f: &CubeField<f32>, km: f64| near(km).filter(dry).max_by(|p, q| f.sample(*p).total_cmp(&f.sample(*q)));
        let to = match l.kind {
            LandmarkKind::Volcano => highest(height_m, 25.0),
            LandmarkKind::Waterfall | LandmarkKind::Gorge => highest(&hy.drainage_km2, 15.0).map(|d| hy.drainage_km2.nearest_dir(d)),
            LandmarkKind::Pass | LandmarkKind::Bridge | LandmarkKind::Ferry => were.iter().position(|p| *p == from).map(|i| are[i]),
            _ => near(40.0).find(dry), // the nearest: the rings go outwards
        };
        l.at = to.unwrap_or(l.at);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::World;
    use crate::alive::rg_names::Kind;
    use crate::alive::{populate, set_names, settle_again, tests::{peopled_world, small_world}};

    #[test]
    fn landmarks_have_a_reason() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let t = &w.tectonics;
        let mut count = BTreeMap::new();
        for l in &a.landmarks {
            *count.entry(l.kind).or_insert(0) += 1;
            assert!(!l.why.is_empty() && !l.gone && !l.by_hand && !a.landmark_title(l).is_empty(), "{l:?}");
            assert_eq!(of_key(l.key()), Some((l.kind, l.cell, false)));
            assert!(a.landmark(l.key()).is_some_and(|m| m == l));
        }
        println!("{count:?}");
        // A volcano belongs to diving ocean floor or to a lonely island. Between two continents
        // there is neither.
        let radius_km = t_radius_km(&w);
        let trench: Vec<DVec3> = t.boundary.iter_samples().filter(|s| t.boundary.data[s.0] == 1 && t.crust.data[s.0] == 0).map(|s| s.4).collect();
        for v in a.landmarks.iter().filter(|l| l.kind == LandmarkKind::Volcano) {
            let km = trench.iter().map(|d| d.angle_between(v.at)).fold(f64::INFINITY, f64::min) * radius_km;
            assert!(km < TRENCH_REACH_KM + 60.0 || v.why.contains("island"), "{km:.0} km from a trench");
        }
        assert!(count[&LandmarkKind::Volcano] > 5 && count[&LandmarkKind::Bridge] > 5 && count.len() >= 5, "{count:?}");
    }

    fn t_radius_km(w: &World) -> f64 {
        w.params.tectonics.radius_m / 1000.0
    }

    /// One height changed by a metre doesn't move the falls elsewhere.
    #[test]
    fn falls_stay_where_they_are() {
        let w = small_world();
        let society = populate(&w, &|_| true).unwrap().society;
        let rivers = super::super::rivers(&w);
        let find = |height: &CubeField<f32>| -> Vec<u32> {
            let input = Input { radius_km: t_radius_km(&w), plate_id: &w.tectonics.plate_id, crust: &w.tectonics.crust, boundary: &w.tectonics.boundary, height_m: height, lake_depth_m: None, rivers: &rivers, nature: &[], society: &society, routes: &Routes::default(), tech: TechLevel::Medieval };
            let f = Finder { input: &input, grid: super::super::society_grid(), radius_km: t_radius_km(&w) };
            f.falls_and_gorges().iter().map(Landmark::key).collect()
        };
        let before = find(&w.tectonics.height_m);
        let mut other = w.tectonics.height_m.clone();
        let at = rivers[rivers.len() / 2].from;
        let k = other.iter_samples().map(|s| (s.4.dot(at), s.0)).max_by(|p, q| p.0.total_cmp(&q.0)).unwrap().1;
        other.data[k] += 1.0;
        let after = find(&other);
        println!("{} falls and gorges", before.len());
        let moved = before.iter().filter(|k| !after.contains(k)).count();
        assert!(moved * 3 <= before.len(), "{moved} of {}", before.len());
    }

    #[test]
    fn landmarks_by_hand() {
        let mut w = peopled_world();
        let first = w.alive.clone().unwrap();
        let mut edits = w.params.alive.edits.clone();
        let town = first.society.settlements[0].dir;
        // A ruin by hand, with a note and a name.
        let ruin = edits.add_landmark(&w, LandmarkKind::Ruin, town).unwrap();
        set_names(&mut w, &edits);
        let title = |w: &World, k: u32| w.alive.as_ref().unwrap().landmark(k).map(|l| w.alive.as_ref().unwrap().landmark_title(l));
        assert!(title(&w, ruin).is_some_and(|t| !t.is_empty()));
        assert!(edits.add_landmark(&w, LandmarkKind::Ruin, town).is_err());
        edits.write_note(&w, Kind::Landmark, ruin, "  Haunted. ");
        // A generated one taken away, another one moved: it keeps its name.
        let volcano: Vec<u32> = first.landmarks.iter().filter(|l| l.kind == LandmarkKind::Volcano).map(Landmark::key).collect();
        edits.remove_landmark(&w, volcano[0]);
        let moved = edits.move_landmark(&w, volcano[1], town).unwrap();
        set_names(&mut w, &edits);
        let now = w.alive.clone().unwrap();
        assert!(now.landmark(volcano[0]).is_none() && now.landmark(volcano[1]).is_none());
        assert!(now.landmark(ruin).unwrap().note == "Haunted." && now.landmark(moved).unwrap().at == town);
        assert_eq!(title(&w, moved).unwrap(), first.landmark_title(first.landmark(volcano[1]).unwrap()));
        // Nothing else has changed.
        let others = |a: &super::super::Alive| a.names.iter().filter(|n| n.kind != Kind::Landmark).cloned().collect::<Vec<_>>();
        assert!(others(&now) == others(&first));
        // The same after settling again, and through the file.
        let again = settle_again(&w, &w.params.alive, &|_| true).unwrap();
        assert!(again.landmarks == now.landmarks && again.names == now.names);
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.alive == w.alive && back.params.alive == w.params.alive);
        // By hand can be moved and removed again; without the edits all is as it was.
        let mut edits = w.params.alive.edits.clone();
        let there = edits.move_landmark(&w, moved, first.society.settlements[1].dir).unwrap();
        set_names(&mut w, &edits);
        assert_eq!(edits.landmarks.iter().filter(|l| l.kind == LandmarkKind::Volcano && l.added).count(), 1);
        edits.remove_landmark(&w, there);
        edits.remove_landmark(&w, ruin);
        assert!(edits.names.is_empty() && edits.landmarks.iter().all(|l| l.gone));
        edits.landmarks.clear();
        set_names(&mut w, &edits);
        assert!(w.alive.as_ref().unwrap().landmarks == first.landmarks);
    }

    /// What the review of stage 6 found: edits that went to a neighbour, or couldn't be undone.
    #[test]
    fn edits_of_landmarks_stay_with_them() {
        let mut w = peopled_world();
        // Two of a kind in neighbouring cells. Worlds differ a little from one system's maths library
        // to another, so put the second one there instead of hoping for a pair.
        let grid = super::super::society_grid();
        let cells = |c: u32| grid.neighbors(grid.sample_node[c as usize] as usize).iter().map(|&n| grid.node_sample[n as usize]);
        let alive = w.alive.as_mut().unwrap();
        let named = |l: &Landmark| alive.names.iter().find(|n| (n.kind, n.id) == (Kind::Landmark, l.key() as u64));
        let first = alive.landmarks.iter().find(|l| l.after.is_none() && named(l).is_some()).unwrap().clone();
        let row = named(&first).unwrap().clone();
        let beside = cells(first.cell).find(|&c| alive.landmarks.iter().all(|l| (l.kind, l.cell) != (first.kind, c))).unwrap();
        let twin = Landmark { cell: beside, at: super::super::rg_settle::SettlementId(beside).cell_centre(), ..first.clone() };
        let (one, other) = (twin.key(), first.key());
        alive.names.push(super::super::Named { id: one as u64, ..row });
        alive.names.sort_by_key(|n| (n.kind, n.id));
        alive.landmarks.push(twin);
        alive.landmarks.sort_by_key(Landmark::key);
        let a = w.alive.clone().unwrap();
        let name = |w: &World, key: u32| w.alive.as_ref().unwrap().name(Kind::Landmark, key).map(|n| n.text.clone());
        let was = name(&w, other);
        super::super::rename(&mut w, Kind::Landmark, one, super::super::typed("Heroes").unwrap());
        let mut edits = w.params.alive.edits.clone();
        edits.remove_landmark(&w, one);
        set_names(&mut w, &edits);
        assert_eq!((name(&w, one), name(&w, other)), (None, was));
        assert!(edits.waiting(&w).names.is_empty());

        // A note from when the landmark stood in the next cell can be cleared.
        let mut edits = super::super::AliveEdits::default();
        edits.write_note(&w, Kind::Landmark, other, "Old note");
        let beside = cells(first.cell).find(|&c| c != beside).unwrap();
        edits.landmarks[0].cell = beside;
        edits.landmarks[0].at = super::super::rg_settle::SettlementId(beside).cell_centre();
        set_names(&mut w, &edits);
        let note = |w: &World| w.alive.as_ref().unwrap().landmarks.iter().map(|l| l.note.clone()).collect::<String>();
        assert_eq!(note(&w), "Old note");
        let l = w.alive.as_ref().unwrap().landmarks.iter().find(|l| !l.note.is_empty()).unwrap().key();
        edits.write_note(&w, Kind::Landmark, l, "");
        set_names(&mut w, &edits);
        assert_eq!((note(&w).as_str(), edits.landmarks.len()), ("", 0));

        // A damaged file.
        edits.landmarks.push(HandLandmark { seed: 7, kind: LandmarkKind::Castle, cell: 4_000_000, at: DVec3::X, added: true, gone: false, note: String::new() });
        set_names(&mut w, &edits);
        assert!(a.landmarks.len() == w.alive.as_ref().unwrap().landmarks.len());
    }
}
