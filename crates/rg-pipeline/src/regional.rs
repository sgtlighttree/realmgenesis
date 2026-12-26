//! What a regional bake (`rg_regional`) needs from a world.
//!
//! The history of the crust isn't stored in the world file (about 70 MB). It is made again from
//! the world's parameters, by the same Normal stage that made the planet. If the generator has
//! changed since the world was saved, the window's texture differs from what it would have
//! been; its large shapes don't, because the committed heights rule there.

use crate::{erode_canonical, ice_age_line, run_climate, Hydrology, Progress, World, WorldParams};
use rg_erosion::refine_aged::AgedLand;
use rg_geo::CubeField;
use rg_regional::{FjordBed, IceAge, PlanetInput};

/// The parts of the Normal stage that a bake reads.
pub struct CrustHistory {
    pub aged: AgedLand,
    /// Relative to the land mean.
    pub runoff: CubeField<f32>,
}

impl CrustHistory {
    pub(crate) fn of(aged: Option<AgedLand>, runoff: CubeField<f32>) -> Option<std::sync::Arc<Self>> {
        Some(std::sync::Arc::new(Self { aged: aged?, runoff }))
    }
}

/// Run the Normal stage of a world again. None if stopped, or if the world isn't made of land
/// with ages (`LandModel::Ages`).
pub fn crust_history(world: &World, on: &dyn Fn(Progress) -> bool) -> Option<CrustHistory> {
    let mut p = WorldParams { planet: world.eroded_under, climate_by_hand: world.eroded_by_hand.clone(), ..world.params.clone() };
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

/// The world as a bake's input. `ice_line_m`: [`ice_line`], or None for rivers only. `erosion` must carry the world's seed (`erosion_params`).
pub fn planet_input<'a>(world: &'a World, hydrology: &'a Hydrology, history: &'a CrustHistory, ice_line_m: Option<&'a CubeField<f32>>, erosion: &'a rg_erosion::ErosionParams) -> PlanetInput<'a> {
    PlanetInput {
        radius_m: world.params.tectonics.radius_m,
        height_m: &world.tectonics.height_m,
        drainage_km2: &hydrology.drainage_km2,
        flow_dir: &hydrology.flow_dir,
        lake_depth_m: &hydrology.lake_depth_m,
        lakes: crate::layers::shown_lakes(world).expect("a world with rivers"),
        runoff: Some(&history.runoff),
        history: &history.aged,
        erosion,
        ice: ice_line_m.map(|snow_line_m| IceAge { snow_line_m, fjords: crate::fjords::allowed(&world.params) }),
        fjords: fjord_beds(world, hydrology),
    }
}

/// The fjords as the globe shows them.
fn fjord_beds(world: &World, hydrology: &Hydrology) -> Vec<Vec<FjordBed>> {
    let bed = |p: &crate::fjords::FjordPoint| FjordBed { dir: p.dir, half_m: p.half_m, depth_m: p.depth_m };
    let lines = crate::fjords::fjord_lines(hydrology, &crate::terrain_sampler(world), 0);
    // The first and last point are guides.
    lines.iter().map(|(_, line)| line[1..line.len() - 1].iter().map(bed).collect()).collect()
}

/// The snow line of an average ice age, m, for glaciers in a bake: on the climate the land was
/// eroded in. None if the world was made without glacier wear.
pub fn ice_line(world: &World) -> Option<CubeField<f32>> {
    let line = |heights, climate| ice_age_line(&world.params, heights, climate, world.params.erosion.canonical_res.max(64));
    if world.eroded_under == world.params.planet {
        let climate = crate::climate_by_hand::with_strokes(&world.params, &world.tectonics.height_m, &world.climate, &world.eroded_by_hand);
        return line(&world.climate_heights, &climate);
    }
    let p = WorldParams { planet: world.eroded_under, ..world.params.clone() };
    let (heights, climate, _) = run_climate(&p, &world.eroded_by_hand, &world.tectonics.height_m);
    line(&heights, &climate)
}

/// The world's erosion settings as generation used them: its random streams follow the world.
pub fn erosion_params(params: &WorldParams) -> rg_erosion::ErosionParams {
    rg_erosion::ErosionParams { seed: params.tectonics.seed, ..params.erosion.clone() }
}
