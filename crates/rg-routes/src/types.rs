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

/// A way for ships between two ports.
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

    /// Towns stand elsewhere now (`to`: by id). The roads near them give way.
    pub fn follow(&mut self, radius_km: f64, to: impl Fn(u32) -> Option<DVec3>) {
        let shift: Vec<DVec3> = self.knots.iter().map(|k| k.town.and_then(&to).map_or(DVec3::ZERO, |p| p - k.at)).collect();
        for r in self.roads.iter_mut().filter(|r| r.ends.iter().any(|&e| shift[e as usize] != DVec3::ZERO)) {
            let give = (GIVE_KM / radius_km).min(r.km / radius_km);
            let [a, b] = r.ends.map(|e| (self.knots[e as usize].at, shift[e as usize]));
            for d in &mut r.line {
                let part = |from: DVec3| (1.0 - d.distance(from) / give).max(0.0);
                *d = (*d + a.1 * part(a.0) + b.1 * part(b.0)).normalize();
            }
            r.km = crate::lines::length_km(&r.line, radius_km);
        }
        for (k, s) in self.knots.iter_mut().zip(shift) {
            k.at = (k.at + s).normalize();
        }
        self.round();
    }

    /// To the precision of the file (single precision, half a metre), so that a saved world is
    /// the same as before.
    pub(crate) fn round(&mut self) {
        let round = |d: &mut DVec3| *d = d.as_vec3().as_dvec3();
        self.lines_mut().flatten().for_each(round);
        self.knots.iter_mut().for_each(|k| round(&mut k.at));
    }
}
