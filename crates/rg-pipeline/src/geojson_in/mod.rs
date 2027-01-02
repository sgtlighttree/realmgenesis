//! Bringing features in from a GeoJSON file (`docs/design/geojson-import.md`): our own export,
//! edited in QGIS or not, Azgaar's Fantasy Map Generator, or anything in longitude and latitude.
//!
//! Two steps. [`read`] turns a file into [`Found`]: what is in it, sorted by what this world can
//! take. [`bring_in`] writes the chosen parts into the world's settings as things made by hand:
//! the coast as a mask, the rest as the same edits that the tools of the app make. What can't be
//! taken is counted in [`LeftOut`], with the reason in plain words.

mod bring;
mod raster;
mod read;
mod words;

pub use bring::{Report, bring_in};
pub use read::read;

use crate::alive::LandmarkKind;
use glam::DVec3;
use rg_names::Kind;

/// A position in the file: longitude and latitude, degrees. Within a ring or line the longitude
/// goes on past 180 where it crosses that meridian, so that neighbors stay close.
pub type LonLat = [f64; 2];

/// The outline first, then its holes. Rings aren't closed: the first point isn't repeated.
pub type Polygon = Vec<Vec<LonLat>>;

/// What one or more files hold.
#[derive(Clone, Debug, Default)]
pub struct Found {
    pub land: Vec<Polygon>,
    pub lakes: Vec<Area>,
    pub rivers: Vec<River>,
    pub towns: Vec<Town>,
    pub states: Vec<Area>,
    pub landmarks: Vec<Mark>,
    /// Names of seas, lakes, ranges and rivers, as points.
    pub names: Vec<NamedPlace>,
    /// How many areas count as land only because the file doesn't say what they are.
    pub guessed_land: usize,
    pub left_out: Vec<LeftOut>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Area {
    pub name: String,
    pub parts: Vec<Polygon>,
    /// Only for states: our own number for the seat, or its name.
    pub seat_id: Option<u32>,
    pub seat: String,
    /// Only for lakes, m.
    pub depth_m: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct River {
    pub name: String,
    pub line: Vec<LonLat>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Town {
    pub name: String,
    pub at: LonLat,
    pub people: Option<u32>,
    /// The seat of a state.
    pub capital: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Mark {
    pub name: String,
    pub at: LonLat,
    pub kind: LandmarkKind,
    pub note: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NamedPlace {
    pub name: String,
    pub at: LonLat,
    pub kind: Kind,
    /// Our own number for the place.
    pub id: Option<u32>,
}

/// Things that don't come in, how many, and why not.
#[derive(Clone, Debug, PartialEq)]
pub struct LeftOut {
    pub what: String,
    pub count: usize,
    pub why: String,
}

impl std::fmt::Display for LeftOut {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}. {}", self.what, self.count, self.why)
    }
}

/// Which parts to take.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Choice {
    pub land: bool,
    pub lakes: bool,
    pub rivers: bool,
    pub towns: bool,
    pub states: bool,
    pub landmarks: bool,
    pub names: bool,
}

impl Choice {
    pub const ALL: Self = Self { land: true, lakes: true, rivers: true, towns: true, states: true, landmarks: true, names: true };

    /// Those of them that the file has.
    pub fn of(self, f: &Found) -> Self {
        let all = Self::all(f);
        Self {
            land: self.land && all.land,
            lakes: self.lakes && all.lakes,
            rivers: self.rivers && all.rivers,
            towns: self.towns && all.towns,
            states: self.states && all.states,
            landmarks: self.landmarks && all.landmarks,
            names: self.names && all.names,
        }
    }

    /// Everything there is.
    pub fn all(f: &Found) -> Self {
        Self {
            land: !f.land.is_empty(),
            lakes: !f.lakes.is_empty(),
            rivers: !f.rivers.is_empty(),
            towns: !f.towns.is_empty(),
            states: !f.states.is_empty(),
            landmarks: !f.landmarks.is_empty(),
            names: !f.names.is_empty(),
        }
    }

    pub fn is_empty(&self) -> bool {
        ![self.land, self.lakes, self.rivers, self.towns, self.states, self.landmarks, self.names].contains(&true)
    }
}

impl Found {
    /// Another file of the same world: our export writes one for each layer.
    pub fn add(&mut self, other: Found) {
        self.land.extend(other.land);
        self.lakes.extend(other.lakes);
        self.rivers.extend(other.rivers);
        self.towns.extend(other.towns);
        self.states.extend(other.states);
        self.landmarks.extend(other.landmarks);
        self.names.extend(other.names);
        self.guessed_land += other.guessed_land;
        for l in other.left_out {
            self.leave_out(&l.what, &l.why, l.count);
        }
    }

    pub fn is_empty(&self) -> bool {
        Choice::all(self).is_empty()
    }

    fn leave_out(&mut self, what: &str, why: &str, count: usize) {
        leave_out(&mut self.left_out, what, why, count);
    }
}

/// Add to a list of things left out; the same reason is said once.
fn leave_out(list: &mut Vec<LeftOut>, what: &str, why: &str, count: usize) {
    if count == 0 {
        return;
    }
    match list.iter_mut().find(|l| l.what == what && l.why == why) {
        Some(l) => l.count += count,
        None => list.push(LeftOut { what: what.into(), count, why: why.into() }),
    }
}

fn dir(p: LonLat) -> DVec3 {
    rg_tectonics::mask::dir_of(p[1], p[0])
}

#[cfg(test)]
mod tests;
