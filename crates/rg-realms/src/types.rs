//! Public types: what goes in, what comes out.

use crate::Borders;
use glam::DVec3;
use rg_climate::LatLonGrid;
use rg_geo::CubeField;

/// In the culture and state fields: belongs to nobody (frontier, wilderness, open sea).
pub const NOBODY: u16 = u16::MAX;

/// A settlement, as far as politics cares.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Town {
    /// Cell of the realm grid it stands in (sample index in `RealmsInput::people`), at most one
    /// town per cell. The same number as `rg_settle::SettlementId`.
    pub id: u32,
    pub dir: DVec3,
    pub population: u32,
    /// A natural seat for a state.
    pub capital: bool,
    /// The population the generator gave it, by which seats are chosen. `None` = put there by
    /// hand: it rules a state only if `Edits::founded` says so.
    pub generated: Option<u32>,
    /// The generator put it there and the user took it away. It still counts when seats are
    /// chosen, so that its loss changes nothing far away; it just can't be one.
    pub gone: bool,
    /// The town (`gone`) this one stands for: the user moved it here. Its state comes along.
    pub instead_of: Option<u32>,
    /// For a town put there by hand and moved since: the id it began with.
    pub first: Option<u32>,
}

/// A short straight piece of a river (unit directions).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RiverStretch {
    pub from: DVec3,
    pub to: DVec3,
    /// Mean discharge, m³/s.
    pub discharge_m3s: f32,
}

/// Everything the layer reads. Plain fields, so this crate depends neither on `rg-pipeline`
/// nor on `rg-settle`; `rg-pipeline/examples/realms_map.rs` has the adapter.
#[derive(Clone, Copy)]
pub struct RealmsInput<'a> {
    pub radius_m: f64,
    /// Committed surface, metres, any resolution. Land is `> 0`.
    pub height_m: &'a CubeField<f32>,
    /// Depth of standing water in lakes, metres (0 = dry), any resolution.
    pub lake_depth_m: Option<&'a CubeField<f32>>,
    /// The rivers, in short stretches and any order. Those under 150 m³/s are ignored, so the
    /// caller may leave them out.
    pub rivers: &'a [RiverStretch],
    /// Köppen classes (`rg_climate::Koppen as u8`, 0 = none).
    pub koppen: &'a LatLonGrid<u8>,
    /// People in each cell, towns included. **Its resolution is the realm grid's.** Samples on
    /// cube-face edges are read once, at the lowest index (`Grid::node_sample`).
    pub people: &'a CubeField<f32>,
    /// How good the land is to live on, 0..1, same resolution as `people`.
    pub habitability: &'a CubeField<f32>,
    pub towns: &'a [Town],
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct RealmParams {
    /// Use the world seed.
    pub seed: u64,
    /// Number of cultures. `None` = by habitable land area.
    pub cultures: Option<u32>,
    /// Lesser states per capital in the town list. 0 = only the capitals found states.
    pub lesser_states: f64,
    /// How far states can hold land, 1 = default. Less leaves more unclaimed frontier.
    pub reach: f64,
    /// `false` = nothing but the claims and paint in `Edits` belongs to anybody.
    pub generated: bool,
}

impl Default for RealmParams {
    fn default() -> Self {
        Self { seed: 1, cultures: None, lesser_states: 1.0, reach: 1.0, generated: true }
    }
}

/// Names a culture for good: the grid cell of its hearth.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub struct CultureId(pub u32);

/// Names a state for good: the grid cell of its seat (the seat's `Town::id`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub struct StateId(pub u32);

/// What a culture lives by. Decides which ground it spreads over easily.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum WayOfLife {
    Farmers,
    RiverPeople,
    Seafarers,
    Highlanders,
    Nomads,
    Woodlanders,
}

/// How closely a culture is related to its parent (the steps of `rg_names::Distance`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum Kinship {
    Dialect,
    Sister,
    Cousin,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Parent {
    /// Index into `Realms::cultures`, always lower than the child's own.
    pub culture: u16,
    pub kinship: Kinship,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Culture {
    pub id: CultureId,
    /// Where it began (unit direction).
    pub hearth: DVec3,
    pub way: WayOfLife,
    /// Spreading power: 1 = ordinary.
    pub expansion: f64,
    /// The culture it descends from. `None` = the first of its family.
    pub parent: Option<Parent>,
    /// Index of the first culture of its family (its own index if it is the first).
    pub family: u16,
    pub land_km2: f64,
    pub people: f64,
}

/// A part of a state that land doesn't join to its seat.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Detached {
    /// A cell in it (sample index) and that cell's centre.
    pub cell: u32,
    pub dir: DVec3,
    pub land_km2: f64,
    /// Painted or claimed by hand, rather than generated across the water.
    pub by_hand: bool,
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct State {
    pub id: StateId,
    /// The user moved its seat: the id it had before. It is still the same state.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub moved_from: Option<StateId>,
    pub seat: DVec3,
    /// Index into `Realms::cultures` of the culture at its seat (`NOBODY` if none).
    pub culture: u16,
    /// One of the capitals of the town list; otherwise a lesser state.
    pub great: bool,
    /// Spreading power: 1 = ordinary.
    pub strength: f64,
    pub land_km2: f64,
    pub people: f64,
    /// The state it is a vassal of (index into `Realms::states`).
    pub overlord: Option<u16>,
    pub detached: Vec<Detached>,
}

/// Names a province for good: the grid cell of its seat (the seat's `Town::id`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub struct ProvinceId(pub u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum ProvinceKind {
    /// Around the state's own seat.
    Crownland,
    Plain,
    /// Much of its border is against another state or nobody's land.
    March,
    /// Nothing but whole islands.
    Island,
}

/// A part of a state, ruled from one of its towns.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Province {
    pub id: ProvinceId,
    pub seat: DVec3,
    /// Index into `Realms::states`.
    pub state: u16,
    pub kind: ProvinceKind,
    pub land_km2: f64,
    pub people: f64,
    /// How many pieces of land it is made of; more than one = islands.
    pub parts: u32,
}

/// The result, on the realm grid.
#[derive(Clone, Debug, PartialEq)]
pub struct Realms {
    /// Index into `cultures`, or [`NOBODY`]. Covers a strip of coastal water too, so clip it
    /// with the real coastline when drawing.
    pub culture: CubeField<u16>,
    /// Index into `states`, or [`NOBODY`]. Covers coastal water too.
    pub state: CubeField<u16>,
    /// Parents before their children.
    pub cultures: Vec<Culture>,
    pub states: Vec<State>,
    /// Index into `provinces`, or [`NOBODY`]. Covers exactly what `state` covers.
    pub province: CubeField<u16>,
    /// Those of a state stand together, the one around its seat first.
    pub provinces: Vec<Province>,
    pub culture_borders: Borders,
    pub state_borders: Borders,
    /// All of them, also where they are state borders (then on the very same line).
    pub province_borders: Borders,
    /// Share of all the steps between neighbouring land cells that cross a sizeable river or
    /// crest: what [`crate::Border::natural`] would average if borders ignored the terrain.
    pub natural_ground: f64,
}

impl Realms {
    /// The land borders between provinces of the same state.
    pub fn inner_province_borders(&self) -> impl Iterator<Item = &crate::Border> {
        let state = |o: u16| self.provinces.get(o as usize).map(|p| p.state);
        self.province_borders.lines.iter().filter(move |b| b.kind == crate::BorderKind::Land && state(b.left) == state(b.right))
    }
}
