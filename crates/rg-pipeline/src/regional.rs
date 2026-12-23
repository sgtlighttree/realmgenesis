//! What a regional bake (`rg_regional`) needs from a world.
//!
//! The history of the crust isn't stored in the world file (about 70 MB). It is made again from
//! the world's parameters, by the same Normal stage that made the planet. If the generator has
//! changed since the world was saved, the window's texture differs from what it would have
//! been; its large shapes don't, because the committed heights rule there.

use crate::{erode_canonical, Hydrology, Progress, World, WorldParams};
use rg_erosion::refine_aged::AgedLand;
use rg_geo::CubeField;
use rg_regional::PlanetInput;

/// The parts of the Normal stage that a bake reads.
pub struct CrustHistory {
    pub aged: AgedLand,
    /// Relative to the land mean.
    pub runoff: CubeField<f32>,
}

/// Run the Normal stage of a world again. None if stopped, or if the world isn't made of land
/// with ages (`LandModel::Ages`).
pub fn crust_history(params: &WorldParams, on: &dyn Fn(Progress) -> bool) -> Option<CrustHistory> {
    let mut p = params.clone();
    p.planet.radius_m = p.tectonics.radius_m;
    p.erosion.seed = p.tectonics.seed;
    let canon = p.erosion.canonical_res;
    if canon > 0 && p.tectonics.res > canon {
        p.tectonics.res = canon;
    }
    let (tectonics, plates, _) = rg_tectonics::generate_with_model(&p.tectonics);
    let (eroded, runoff, _) = erode_canonical(&p, &tectonics, &plates, on)?;
    Some(CrustHistory { aged: eroded.aged?, runoff })
}

/// The world as a bake's input. `erosion` must carry the world's seed (`erosion_params`).
pub fn planet_input<'a>(world: &'a World, hydrology: &'a Hydrology, history: &'a CrustHistory, erosion: &'a rg_erosion::ErosionParams) -> PlanetInput<'a> {
    PlanetInput {
        radius_m: world.params.tectonics.radius_m,
        height_m: &world.tectonics.height_m,
        drainage_km2: &hydrology.drainage_km2,
        flow_dir: &hydrology.flow_dir,
        lake_depth_m: &hydrology.lake_depth_m,
        runoff: Some(&history.runoff),
        history: &history.aged,
        erosion,
    }
}

/// The world's erosion settings as generation used them: its random streams follow the world.
pub fn erosion_params(params: &WorldParams) -> rg_erosion::ErosionParams {
    rg_erosion::ErosionParams { seed: params.tectonics.seed, ..params.erosion.clone() }
}
