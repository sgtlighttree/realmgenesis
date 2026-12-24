//! Public types: what goes in, what comes out. Other crates (cultures, states, names, roads)
//! build on these, so keep them stable.

use glam::DVec3;
use rg_climate::{ClimateFields, LatLonGrid};
use rg_geo::{CubeFace, CubeField};
use rg_tectonics::grid::Grid;

/// Cells per cube-face edge of the **society grid**: ~39 km cells on an Earth-sized planet
/// (the L0 grid of ARCHITECTURE §4, as `docs/research/2026-11-02-alive-world-features.md` §3
/// recommends).
///
/// It is a constant, not a setting, on purpose: every world resolution is reduced to the same
/// society grid, so settlement counts, spacing and ids don't change when the terrain is
/// generated finer. (V1 counted settlements per mesh cell and had 30 or 600 towns depending on
/// the resolution.)
pub const SOCIETY_RES: u32 = 256;

/// Everything the layer reads. Plain fields, so this crate doesn't depend on `rg-pipeline`;
/// `rg-pipeline/examples/settle_map.rs` shows the adapter from a `World`.
#[derive(Clone, Copy)]
pub struct SettleInput<'a> {
    pub radius_m: f64,
    /// Committed surface, metres. Land is `> 0`.
    pub height_m: &'a CubeField<f32>,
    /// Depth of standing water in lakes, metres (0 = dry). Any resolution.
    pub lake_depth_m: Option<&'a CubeField<f32>>,
    /// Upstream drainage area, km², **weighted by runoff** relative to the land mean, as
    /// `rg_erosion::ErosionResult::drainage_km2` stores it. So discharge is this times the
    /// planet's mean runoff. Without it there are no rivers, only coasts and climate.
    pub drainage_km2: Option<&'a CubeField<f32>>,
    /// Downstream unit tangent at each `drainage_km2` sample (zero at sea). With it, the crate
    /// can tell confluences, river mouths and lake outlets from ordinary river banks.
    pub flow_dir: Option<&'a CubeField<[f32; 3]>>,
    /// Mean land runoff, mm per year (Earth ~300; `rg_pipeline::water_balance`). Turns the
    /// weighted drainage area into discharge.
    pub mean_runoff_mm: f64,
    pub climate: &'a ClimateFields,
    /// The heights the climate model saw. With these, temperatures are corrected from the 1°
    /// climate cell to the real height (lapse rate), so narrow ranges and valleys show.
    pub climate_heights: Option<&'a LatLonGrid<f32>>,
    /// Axial tilt, degrees (day length in the evapotranspiration formula).
    pub axial_tilt_deg: f64,
}

/// How well people can farm, move food and live in towns. Sets the carrying capacity, the
/// planet's default population and the share of people in towns. The numbers and their sources
/// are in `docs/design/settlements.md`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum TechLevel {
    /// First farmers (Earth about 5000 BCE).
    EarlyFarming,
    /// Iron-age empires (about 1 CE).
    Classical,
    /// About 1300 CE.
    #[default]
    Medieval,
    /// About 1700 CE.
    EarlyModern,
    /// About 1850 CE.
    EarlyIndustrial,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct SettleParams {
    /// Seeds the small random part of site choice. Use the world seed.
    pub seed: u64,
    pub tech: TechLevel,
    /// Total people on the planet. `None` = what the technology level usually supports on this
    /// planet (a fixed share of its carrying capacity).
    pub population: Option<f64>,
    /// Settlement density. 1 = default, 2 = twice as many. **0 = capitals only** (Matt's V1
    /// ruling: a deliberate mode, not a bug). The count follows habitable land area.
    pub settlement_density: f64,
    /// Number of capitals. `None` = by habitable land area.
    pub capitals: Option<u32>,
}

impl Default for SettleParams {
    fn default() -> Self {
        Self { seed: 1, tech: TechLevel::default(), population: None, settlement_density: 1.0, capitals: None }
    }
}

/// Names a settlement for good: the society-grid cell it stands in.
///
/// It depends only on the place, not on the settlement's rank, the order of generation or the
/// other settlements, so names, edits and history can be keyed on it (for example as
/// `rg_names::Key::id`). There is at most one settlement per cell. The value is the cell's
/// sample index in any `CubeField` of `SOCIETY_RES`, so `habitability.data[id.index()]` works.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub struct SettlementId(pub u32);

impl SettlementId {
    /// The id of the society cell that contains `dir`. `grid` must be `Grid::new(SOCIETY_RES)`.
    pub fn at(grid: &Grid, dir: DVec3) -> Self {
        assert_eq!(grid.res, SOCIETY_RES, "ids are only defined on the society grid");
        Self(grid.node_sample[grid.nearest_node(dir)])
    }

    /// Is this the id of a cell? (A damaged file can hold any number.)
    pub fn is_cell(id: u64) -> bool {
        id < 6 * (SOCIETY_RES as u64 + 1).pow(2)
    }

    /// Sample index in a `CubeField` of `SOCIETY_RES`.
    pub fn index(self) -> usize {
        self.0 as usize
    }

    /// Centre of the cell. The settlement itself (`Settlement::dir`) is up to half a cell away.
    pub fn cell_centre(self) -> DVec3 {
        let per_edge = (SOCIETY_RES + 1) as usize;
        let (face, rest) = (self.index() / (per_edge * per_edge), self.index() % (per_edge * per_edge));
        let uv = |k: usize| -1.0 + 2.0 * k as f64 / SOCIETY_RES as f64;
        CubeFace::ALL[face].uv_to_dir(uv(rest % per_edge), uv(rest / per_edge))
    }
}

/// Size class, from population.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum SettlementClass {
    /// Under 5,000 people.
    SmallTown,
    /// 5,000 to 20,000.
    Town,
    /// 20,000 to 100,000.
    City,
    /// 100,000 or more.
    GreatCity,
}

impl SettlementClass {
    pub fn of(population: u32) -> Self {
        match population {
            0..5_000 => Self::SmallTown,
            5_000..20_000 => Self::Town,
            20_000..100_000 => Self::City,
            _ => Self::GreatCity,
        }
    }
}

/// What the place itself offers: the strongest reason to build a town exactly here.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum Site {
    /// Nothing special: the market of its farmland.
    Inland,
    /// On a navigable river.
    Riverside,
    /// Where two sizeable rivers meet.
    Confluence,
    LakeShore,
    /// Where a river leaves a lake.
    LakeOutlet,
    /// Open sea coast.
    Coast,
    /// Sea coast sheltered from the open sea.
    Harbour,
    /// Where a navigable river reaches the sea.
    RiverMouth,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum PortKind {
    Sea,
    Lake,
    River,
}

/// A settlement's access to navigable water.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Port {
    pub kind: PortKind,
    /// A point on the water next to the settlement (unit direction): where a sea route starts.
    /// For a river port, the settlement's own point on the river.
    pub water: DVec3,
    /// Which sea (for `PortKind::Sea`): seas are connected bodies of water numbered from 0,
    /// the largest. Two sea ports can reach each other by ship if this is equal. `None` for
    /// lakes and rivers.
    pub sea: Option<u32>,
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Settlement {
    pub id: SettlementId,
    /// Where it stands (unit direction). Always on dry land.
    pub dir: DVec3,
    /// People.
    pub population: u32,
    /// 1 = the largest settlement on the planet.
    pub rank: u32,
    pub class: SettlementClass,
    /// Head of a region: a natural seat for a state. Capitals are placed first, far apart in
    /// travel time. A capital is large but not always the largest city of its area.
    pub capital: bool,
    pub site: Site,
    pub port: Option<Port>,
    /// Shelter of the adjoining sea water from open-sea waves: 0 = open coast (or not on the
    /// sea), 1 = enclosed.
    pub harbour: f32,
    /// Mean discharge of the river it stands on, m³/s (0 = none).
    pub discharge_m3s: f32,
    pub elevation_m: f32,
    /// Köppen class of the place (`rg_climate::Koppen as u8`).
    pub koppen: u8,
}

/// The result: population fields on the society grid, and the settlements.
///
/// The fields are `CubeField`s of [`SOCIETY_RES`]. **Samples on face edges exist twice** (once
/// per face, same value), so to add something up use [`Society::cells`], never `data` itself.
#[derive(Clone, Debug, PartialEq)]
pub struct Society {
    /// How good the land is to live on, 0..1 (0 = sea, lake, ice, bare desert). Independent of
    /// technology.
    pub habitability: CubeField<f32>,
    /// People per km² of dry land that this technology could feed.
    pub capacity_per_km2: CubeField<f32>,
    /// People per km² of dry land living outside the listed settlements (villages and farms).
    pub rural_per_km2: CubeField<f32>,
    /// Dry land in each cell, km².
    pub land_km2: CubeField<f32>,
    /// Largest first.
    pub settlements: Vec<Settlement>,
    /// Rural people plus settlements. Equals `SettleParams::population` when that is given.
    pub total_population: f64,
}

impl Society {
    /// Every society cell once: `(sample index, rural people in the cell)`.
    pub fn cells<'a>(&'a self, grid: &'a Grid) -> impl Iterator<Item = (usize, f64)> + 'a {
        grid.node_sample.iter().map(|&s| {
            let s = s as usize;
            (s, self.rural_per_km2.data[s] as f64 * self.land_km2.data[s] as f64)
        })
    }

    /// Everyone in each cell: rural people plus the settlement standing there. This is the
    /// population field to weigh borders and cultures with. A settlement on a face edge counts
    /// only in the sample its id names, so read this through `Grid::node_sample`.
    pub fn people_per_cell(&self) -> CubeField<f32> {
        let mut out = self.rural_per_km2.clone();
        for (v, a) in out.data.iter_mut().zip(&self.land_km2.data) {
            *v *= a;
        }
        for s in &self.settlements {
            out.data[s.id.index()] += s.population as f32;
        }
        out
    }
}
