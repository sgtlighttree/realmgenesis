//! What goes in and what comes out.

use glam::DVec3;
use rg_climate::ClimateFields;
use rg_geo::CubeField;
use rg_realms::RiverStretch;
use serde::{Deserialize, Serialize};

/// A town, as far as travel is concerned.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TownAt {
    pub id: u32,
    /// Where it stands: dry land.
    pub dir: DVec3,
    pub population: u32,
    /// A state is ruled from here.
    pub seat: bool,
    /// A point on the sea beside a sea port, and the number of that sea.
    pub harbour: Option<(DVec3, u32)>,
    /// People here don't build roads (nomads): paths only.
    pub only_trails: bool,
}

/// Everything the layer reads.
#[derive(Clone, Copy)]
pub struct RoutesInput<'a> {
    pub radius_m: f64,
    /// Committed surface, metres, any resolution. Land is `> 0`.
    pub height_m: &'a CubeField<f32>,
    /// Depth of standing water in lakes, metres (0 = dry), any resolution.
    pub lake_depth_m: Option<&'a CubeField<f32>>,
    /// The rivers, in short stretches and any order.
    pub rivers: &'a [RiverStretch],
    pub climate: &'a ClimateFields,
    /// Any order.
    pub towns: &'a [TownAt],
    /// Who holds each place (`rg_realms::Realms::state`).
    pub states: &'a CubeField<u16>,
    /// `false`: nobody builds roads yet, only paths.
    pub roads: bool,
    /// What the user built and took away, one after the other.
    pub edits: &'a [RoadEdit],
}

/// A road by hand. Towns by `TownAt::id`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum RoadEdit {
    /// The easiest way between two towns becomes a road of this class. Where one is that is
    /// better, it stays.
    Build { from: u32, to: u32, class: RoadClass },
    /// The stretch between these two ends that runs through `at` is gone.
    Remove { at: DVec3, ends: [RoadEnd; 2] },
}

/// A town, or a fork at this place.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum RoadEnd {
    Town(u32),
    Fork(DVec3),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum RoadClass {
    /// A path: no faster than the open country.
    Trail,
    /// Joins a town to the network.
    Side,
    /// Between the seats of neighbouring states.
    Main,
}

/// Where roads and routes begin, end or meet.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Knot {
    pub at: DVec3,
    /// The town here (`TownAt::id`); `None` = a fork in the open country.
    pub town: Option<u32>,
}

/// A stretch of road without forks or towns in between.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Road {
    /// Indices into `Routes::knots`; `line` runs from the first to the second.
    pub ends: [u32; 2],
    pub class: RoadClass,
    /// Unit directions, about 5 km apart.
    #[serde(skip)]
    pub line: Vec<DVec3>,
    pub km: f64,
    /// Hours on foot, both directions averaged, pauses at crossings included.
    pub walk_h: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum CrossingKind {
    Ford,
    Bridge,
    /// The river is too wide for a bridge.
    Ferry,
}

/// Where a road crosses a river.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Crossing {
    pub at: DVec3,
    pub kind: CrossingKind,
    pub discharge_m3s: f32,
    /// Index into `Routes::roads`.
    pub road: u32,
}

/// The highest point of a road over a mountain range.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Pass {
    pub at: DVec3,
    pub height_m: f32,
    /// Index into `Routes::roads`.
    pub road: u32,
}

/// A way for ships between two ports, or for boats between two towns on a river.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeaRoute {
    /// Indices into `Routes::knots` (towns).
    pub ends: [u32; 2],
    /// Over water, from the first to the second.
    #[serde(skip)]
    pub line: Vec<DVec3>,
    pub km: f64,
    /// Days from the first to the second and back again: the wind isn't the same both ways.
    /// Mean of the best six months.
    pub out_days: f64,
    pub home_days: f64,
    /// Bit 0 = January … bit 11 = December: free of ice.
    pub months: u16,
    /// A short crossing that joins two road networks.
    pub ferry: bool,
    /// Boats on a river; the first end lies upstream.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub river: bool,
}

/// All roads and sea routes of a world.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Routes {
    pub knots: Vec<Knot>,
    pub roads: Vec<Road>,
    pub crossings: Vec<Crossing>,
    pub passes: Vec<Pass>,
    pub sea: Vec<SeaRoute>,
}

/// How far from a town that has moved its roads give way, km.
const GIVE_KM: f64 = 60.0;

impl Routes {
    /// All lines, roads first: for files, which keep the points apart from the rest.
    pub fn lines(&self) -> impl Iterator<Item = &Vec<DVec3>> {
        self.roads.iter().map(|r| &r.line).chain(self.sea.iter().map(|s| &s.line))
    }

    pub fn lines_mut(&mut self) -> impl Iterator<Item = &mut Vec<DVec3>> {
        self.roads.iter_mut().map(|r| &mut r.line).chain(self.sea.iter_mut().map(|s| &mut s.line))
    }

    /// Towns stand elsewhere now (`to`: by id). The roads near them give way, with their bridges
    /// and passes; ships go on to the new place.
    pub fn follow(&mut self, radius_km: f64, to: impl Fn(u32) -> Option<DVec3>) {
        let new: Vec<DVec3> = self.knots.iter().map(|k| k.town.and_then(&to).unwrap_or(k.at)).collect();
        for (k, r) in self.roads.iter_mut().enumerate() {
            let shift = r.ends.map(|e| new[e as usize] - self.knots[e as usize].at);
            if shift == [DVec3::ZERO; 2] {
                continue;
            }
            let old = std::mem::take(&mut r.line);
            // How far along the road each point is, so that at one end nothing is left of the
            // other end's shift.
            let mut along = vec![0.0];
            for w in old.windows(2) {
                along.push(along[along.len() - 1] + w[0].distance(w[1]) * radius_km);
            }
            let all = along[along.len() - 1];
            let give = GIVE_KM.min(all).max(1e-6);
            let part = |km: f64| (1.0 - km / give).max(0.0);
            let moved = |k: usize| shift[0] * part(along[k]) + shift[1] * part(all - along[k]);
            r.line = old.iter().enumerate().map(|(k, d)| (*d + moved(k)).normalize()).collect();
            let near = |at: DVec3| (0..old.len()).min_by(|&a, &b| old[a].distance_squared(at).total_cmp(&old[b].distance_squared(at))).unwrap_or(0);
            let on_it = |at: &mut DVec3| *at = (*at + moved(near(*at))).normalize();
            self.crossings.iter_mut().filter(|c| c.road == k as u32).for_each(|c| on_it(&mut c.at));
            self.passes.iter_mut().filter(|p| p.road == k as u32).for_each(|p| on_it(&mut p.at));
            let km = crate::lines::length_km(&r.line, radius_km);
            r.walk_h *= km / r.km.max(1e-6);
            r.km = km;
        }
        for s in self.sea.iter_mut().filter(|s| s.ends.iter().any(|&e| new[e as usize] != self.knots[e as usize].at)) {
            let last = s.line.len() - 1;
            (s.line[0], s.line[last]) = (new[s.ends[0] as usize], new[s.ends[1] as usize]);
            let km = crate::lines::length_km(&s.line, radius_km);
            let longer = km / s.km.max(1e-6);
            (s.km, s.out_days, s.home_days) = (km, s.out_days * longer, s.home_days * longer);
        }
        for (k, at) in self.knots.iter_mut().zip(new) {
            k.at = at;
        }
        self.round();
    }

    /// To the precision of the file (single precision, half a metre), so that a saved world is
    /// the same as before. Lengths and times to a thousandth: their last digits come from `exp`
    /// and `acos`, which aren't the same on every machine.
    pub(crate) fn round(&mut self) {
        let round = |d: &mut DVec3| *d = d.as_vec3().as_dvec3();
        self.lines_mut().flatten().for_each(round);
        self.knots.iter_mut().for_each(|k| round(&mut k.at));
        self.crossings.iter_mut().for_each(|c| round(&mut c.at));
        self.passes.iter_mut().for_each(|p| round(&mut p.at));
        let number = |v: &mut f64| *v = (*v * 1000.0).round() / 1000.0;
        for r in &mut self.roads {
            number(&mut r.km);
            number(&mut r.walk_h);
        }
        for s in &mut self.sea {
            number(&mut s.km);
            number(&mut s.out_days);
            number(&mut s.home_days);
        }
    }
}
