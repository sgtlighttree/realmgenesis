//! Orchestration: runs the simulations in order and bakes display layers.
//!
//! The app (UI) calls into this crate and never runs simulations itself. M1 turns these
//! calls into stepped `Job`s (ARCHITECTURE §5b). For the MVP they're plain functions
//! run between frames.

pub mod alive;
pub mod beaches;
pub mod by_hand;
pub mod climate_by_hand;
pub mod close_up;
mod cloud_ways;
pub mod clouds;
mod sky_pieces;
pub mod export_close_up;
pub mod export_game;
pub mod export_raster;
pub mod export_town;
pub mod file;
pub mod fjords;
pub mod flow_lines;
pub mod geojson_in;
pub mod grid;
pub mod import;
pub mod layers;
pub mod legend;
pub mod looks;
pub mod picture;
pub mod regional;
pub mod river_lines;
pub mod rocks;
pub mod masks;
pub mod scenery;
mod meanders;
mod deltas;
mod palette;
pub mod svg;
pub mod typhoons;
pub mod terrain_controls;
pub mod vector;
/// The coast mask types (R3), re-exported for the app.
use rg_geo::DetMath;
pub use rg_tectonics::mask;

pub use rg_climate::PlanetParams;
pub use rg_erosion::ErosionParams;
pub use rg_regional::LandShape;
pub use rg_tectonics::TectonicsParams;
use rg_climate::by_hand::ClimateEdits;
use rg_climate::{ClimateFields, ClimateInput, LatLonGrid};
use rg_erosion::{ErosionStats, RiverSegment};
use rg_geo::CubeField;
use rg_tectonics::plates::PlateModel;
use rg_tectonics::TectonicSnapshot;

pub use layers::{Equirect, Layer, When};
pub use legend::Legend;

/// Everything the user sets before generating.
#[derive(Clone, Debug, Default)]
pub struct WorldParams {
    pub tectonics: TectonicsParams,
    pub erosion: ErosionParams,
    pub planet: PlanetParams,
    /// Settings for towns, cultures, states and names.
    pub alive: alive::AliveParams,
    /// Warmer, colder, wetter, drier: what the author painted, and the currents they drew.
    pub climate_by_hand: ClimateEdits,
    /// Finished maps that the author keeps with the world. Nothing in the world follows from them.
    pub maps: Vec<looks::KeptMap>,
    /// What the land that close-ups work out has more or less of. The planet itself doesn't change.
    pub shape: LandShape,
}

/// Wall-clock timings of the last run of each stage, for the HUD.
#[derive(Clone, Debug, Default)]
pub struct Timings {
    pub tectonics_ms: f64,
    pub erosion_ms: f64,
    pub climate_ms: f64,
}

/// A generated world: the committed fields plus derived data.
/// Hydrology from the erosion stage (committed with the world).
#[derive(Clone)]
pub struct Hydrology {
    /// Upstream drainage area, km² (erosion grid resolution).
    pub drainage_km2: CubeField<f32>,
    /// Downstream unit flow direction (tangent vectors; zero at sea).
    pub flow_dir: CubeField<[f32; 3]>,
    /// Standing water depth in closed basins, m.
    pub lake_depth_m: CubeField<f32>,
    /// Rock uplift rate, mm/yr (= erosion rate at steady state). None in files before
    /// schema 4.
    pub uplift_mm_yr: Option<CubeField<f32>>,
    /// Solved → committed height factor under linear calibration (k_sn = factor·U/K).
    pub height_scale: Option<f64>,
    pub rivers: Vec<RiverSegment>,
    /// Drowned glacier valleys; empty in worlds from before 2026-12-25.
    pub fjords: Vec<rg_erosion::fjords::FjordReach>,
    pub stats: ErosionStats,
}

/// Land, rivers and climate at one resolution: what `alive::populate` settles.
#[derive(Clone)]
pub struct Ground {
    pub height_m: CubeField<f32>,
    pub hydrology: Hydrology,
    pub climate_heights: LatLonGrid<f32>,
    pub climate: ClimateFields,
    /// None in files from before there were landmarks.
    pub plates: Option<PlateMap>,
}

/// Plates, crust and borders as in `TectonicSnapshot`.
#[derive(Clone)]
pub struct PlateMap {
    pub plate_id: CubeField<u16>,
    pub crust: CubeField<u8>,
    pub boundary: CubeField<u8>,
}

#[derive(Clone)]
pub struct World {
    pub params: WorldParams,
    /// `tectonics.height_m` holds the **eroded** macro heights (the committed surface).
    pub tectonics: TectonicSnapshot,
    /// None for worlds generated with erosion off or loaded from schema-1 files.
    pub hydrology: Option<Hydrology>,
    /// Heights resampled to the climate grid. Kept so display-time downscaling can
    /// compare fine heights with what the climate model saw.
    pub climate_heights: LatLonGrid<f32>,
    pub climate: ClimateFields,
    /// Only on worlds finer than Normal: the same world as Normal shows it. People settle on this,
    /// so a seed has the same towns, states and names at every preset.
    pub normal: Option<Box<Ground>>,
    /// Towns, cultures, states and names. `generate` leaves this empty; see `alive::populate`.
    pub alive: Option<alive::Alive>,
    /// The planet settings its land was eroded with. `params.planet` moves on with the climate.
    pub eroded_under: PlanetParams,
    /// The climate strokes its land was eroded with; empty unless they shape the land.
    pub eroded_by_hand: ClimateEdits,
    /// Shared, because editing the people copies the world.
    pub close_ups: Vec<std::sync::Arc<close_up::CloseUp>>,
    /// How the crust came to be, for close-ups (about 70 MB). Files don't have it; without it the
    /// first close-up works it out again, which takes half a minute.
    pub history: Option<std::sync::Arc<regional::CrustHistory>>,
    pub timings: Timings,
}

/// Climate grid resolution (1°). See ARCHITECTURE §4.
pub const CLIMATE_W: u32 = 360;
pub const CLIMATE_H: u32 = 180;

/// A generation stage, for progress reporting (the app's status line and console, s02).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stage {
    Tectonics,
    /// Climate on the tectonic surface (feeds erosion's runoff and lakes).
    ClimatePre,
    /// The erosion solve, reported per implicit step.
    Erosion,
    /// Climate on the eroded surface.
    Climate,
    /// Detailing a finer world from the canonical one (`rg_erosion::refine`).
    Refine,
    /// Baking a close-up, reported per round.
    CloseUp,
    /// The four steps of `alive::populate`.
    Towns,
    Realms,
    Names,
    Roads,
}

impl Stage {
    pub fn label(self) -> &'static str {
        match self {
            Stage::Tectonics => "tectonics",
            Stage::ClimatePre => "climate (pre-erosion)",
            Stage::Erosion => "erosion",
            Stage::Climate => "climate",
            Stage::Refine => "refine (detail)",
            Stage::CloseUp => "close-up",
            Stage::Towns => "people and towns",
            Stage::Realms => "cultures and states",
            Stage::Roads => "roads, trade and beliefs",
            Stage::Names => "names",
        }
    }
}

/// Where generation is: `step` of `steps` within `stage` (both 0 when the stage has no
/// sub-steps).
#[derive(Clone, Copy, Debug)]
pub struct Progress {
    pub stage: Stage,
    pub step: u32,
    pub steps: u32,
}

// The app moves a finished World from its generation thread to the UI thread (s02).
#[allow(dead_code)]
fn assert_world_is_send() {
    fn is_send<T: Send>() {}
    is_send::<World>();
}

/// True when a world is coarser than the canonical resolution: a **seed scanner**
/// (coastlines, plates, biomes, climate; no erosion). Erosion there would be its own,
/// different solve and wouldn't match Normal (s04, Matt: Draft as a seed scanner).
/// Coastlines and plates already match at every resolution (s03).
pub fn is_seed_scanner(params: &WorldParams) -> bool {
    let canon = params.erosion.canonical_res;
    canon > 0 && params.tectonics.res < canon
}

/// Generate a world: tectonics → fluvial erosion → climate.
pub fn generate(params: &WorldParams) -> World {
    generate_with_progress(params, &|_| true).expect("generation without a cancelling callback always finishes")
}

/// As [`generate`], calling `on` at the start of each stage and each erosion step, on this
/// thread. If `on` returns false, generation stops at that checkpoint and returns `None`
/// (cancelled). Tectonics and the post-solve part of erosion have no checkpoints inside.
pub fn generate_with_progress(params: &WorldParams, on: &dyn Fn(Progress) -> bool) -> Option<World> {
    let stage = |stage: Stage| on(Progress { stage, step: 0, steps: 0 });
    let mut params = params.clone();
    // One radius for everything; erosion's random streams follow the world seed.
    params.planet.radius_m = params.tectonics.radius_m;
    params.erosion.seed = params.tectonics.seed;
    // The sliders of an import may have moved since its lakes were found.
    for m in &mut params.tectonics.conditioning.masks {
        if m.elevation.is_some_and(|e| e.flat_lakes) {
            std::sync::Arc::make_mut(m).build_lakes();
        }
    }

    // Finer than the canonical world (Normal): erode at the canonical resolution, then
    // refine. The large-scale shape is then the same at every preset (s04).
    let canon = params.erosion.canonical_res;
    if params.erosion.enabled && canon > 0 && params.tectonics.res > canon {
        return generate_refined(params, canon, on);
    }
    let erode_now = params.erosion.enabled && !is_seed_scanner(&params);

    let t0 = web_time::Instant::now();
    if !stage(Stage::Tectonics) {
        return None;
    }
    let (mut tectonics, plates, _) = rg_tectonics::generate_with_model(&params.tectonics);
    let tectonics_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = web_time::Instant::now();
    let mut bed_m = None;
    let mut history = None;
    let mut hydrology = if erode_now {
        let (r, runoff, _) = erode_canonical(&params, &tectonics, &plates, on)?;
        tectonics.height_m = r.height_m;
        bed_m = r.bed_m;
        history = regional::CrustHistory::of(r.aged, runoff);
        Some(Hydrology {
            drainage_km2: r.drainage_km2,
            flow_dir: r.flow_dir,
            lake_depth_m: r.lake_depth_m,
            uplift_mm_yr: Some(r.uplift_mm_yr),
            height_scale: r.height_scale,
            rivers: r.rivers,
            fjords: Vec::new(),
            stats: r.stats,
        })
    } else {
        None
    };
    tectonics.moved = None; // only erosion needs it
    let erosion_ms = t1.elapsed().as_secs_f64() * 1000.0;

    if !stage(Stage::Climate) {
        return None;
    }
    let (climate_heights, climate, climate_ms) = run_climate(&params, &params.climate_by_hand, &tectonics.height_m);
    if let Some(h) = &mut hydrology {
        let known = climate_by_hand::for_land(&params, &tectonics.height_m, &climate);
        h.fjords = fjords::of_world(&params, &tectonics.height_m, bed_m.as_deref(), h, &climate_heights, &known);
    }
    Some(World {
        eroded_under: params.planet,
        eroded_by_hand: params.climate_by_hand.for_land(),
        close_ups: Vec::new(),
        history,
        params,
        tectonics,
        hydrology,
        climate_heights,
        climate,
        normal: None,
        alive: None,
        timings: Timings { tectonics_ms, erosion_ms, climate_ms },
    })
}

/// The erosion result, the relative runoff it used, and (runoff, open-water evaporation − rain)
/// in mm/yr when lakes are on.
type Eroded = (rg_erosion::ErosionResult, CubeField<f32>, Option<(CubeField<f32>, CubeField<f32>)>);

/// The snow line of an average ice age, m. None without glacier wear.
fn ice_age_line(params: &WorldParams, heights: &LatLonGrid<f32>, climate: &ClimateFields, res: u32) -> Option<CubeField<f32>> {
    (params.erosion.ages.glacier_cut > 0.0).then(|| {
        let line = fjords::snow_line(heights, climate, AVERAGE_ICE_AGE * params.erosion.fjords.colder_c);
        let mut out = CubeField::<f32>::new(res);
        let samples: Vec<_> = out.iter_samples().map(|(k, _, _, _, d)| (k, d)).collect();
        for (k, d) in samples {
            out.data[k] = line.sample(d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
        }
        out
    })
}

/// How much colder than today the average of the ice ages was, as a share of the coldest one:
/// 500 m lower snow lines instead of 900-1,000.
const AVERAGE_ICE_AGE: f64 = 0.54;

/// Climate pre-pass → erosion: climate on the tectonic surface gives runoff, so rivers carve
/// with discharge and rain shadows and deserts erode less. Returns the eroded snapshot,
/// the erosion result and the relative runoff the solve used.
fn erode_canonical(params: &WorldParams, tectonics: &TectonicSnapshot, plates: &PlateModel, on: &dyn Fn(Progress) -> bool) -> Option<Eroded> {
    let stage = |stage: Stage| on(Progress { stage, step: 0, steps: 0 });
    let mut ep = params.erosion.clone();
    // The "mountains" setting scales the target heights (Earth = 1; steady land only: land
    // with ages has it in its uplift).
    ep.hypsometry_scale = params.tectonics.mountain_scale as f64 * params.erosion.hypsometry_scale;
    if !stage(Stage::ClimatePre) {
        return None;
    }
    // Mountains by hand: rivers get the rain of the planet without them. One range changes rain and
    // the planet's average, and with them rivers on every continent.
    let ground = tectonics.untouched_m.as_ref().unwrap_or(&tectonics.height_m);
    let of = |ground: &CubeField<f32>| {
        let (heights, climate, _) = run_climate(params, &params.climate_by_hand.for_land(), ground);
        let wb = water_balance(&params.planet, &climate, ground);
        let ice_line = ice_age_line(params, &heights, &climate, params.tectonics.res);
        (wb, ice_line)
    };
    // Moved land gets the climate of its new place, every other landmass that of the planet before
    // the move: so nothing changes there.
    let (wb, ice_line) = match &tectonics.moved {
        None => of(ground),
        Some(m) => {
            let ((mut wb, mut ice_line), (new, new_line)) = (of(&m.height_m), of(ground));
            for (was, now) in [(&mut wb.runoff_mm, &new.runoff_mm), (&mut wb.precip_mm, &new.precip_mm), (&mut wb.pet_mm, &new.pet_mm)].into_iter().chain(ice_line.as_mut().zip(new_line.as_ref())) {
                let samples: Vec<_> = was.iter_samples().map(|(k, _, _, _, d)| (k, d)).collect();
                for (k, _) in samples.into_iter().filter(|(_, d)| m.touched.sample(*d) > 0.5) {
                    was.data[k] = now.data[k];
                }
            }
            (wb, ice_line)
        }
    };
    let mean = wb.mean_land_runoff_mm.max(1.0) as f32;
    let runoff = CubeField { res: wb.runoff_mm.res, data: wb.runoff_mm.data.iter().map(|v| v / mean).collect() };
    // Lakes and closed basins from the water balance: open-water net evaporation ≈ PET − P.
    let net_evap = CubeField { res: wb.pet_mm.res, data: wb.pet_mm.data.iter().zip(&wb.precip_mm.data).map(|(e, p)| e - p).collect() };
    let lakes = ep.lakes.then_some((&wb.runoff_mm, &net_evap));
    if !stage(Stage::Erosion) {
        return None;
    }
    let on_step = |step, steps| on(Progress { stage: Stage::Erosion, step, steps });
    let r = rg_erosion::erode_climate_with_progress(tectonics, params.tectonics.radius_m, &ep, Some(&runoff), lakes, Some((&params.tectonics, plates)), ice_line.as_ref(), &on_step)?;
    let lakes = lakes.is_some().then_some((wb.runoff_mm, net_evap));
    Some((r, runoff, lakes))
}

/// A world finer than the canonical resolution: the canonical world (Normal) is generated
/// and eroded exactly as at its own preset, then detailed onto the fine grid
/// (`rg_erosion::refine`). See `docs/design/canonical-refine.md`.
fn generate_refined(params: WorldParams, canon: u32, on: &dyn Fn(Progress) -> bool) -> Option<World> {
    let stage = |stage: Stage| on(Progress { stage, step: 0, steps: 0 });
    let t0 = web_time::Instant::now();
    if !stage(Stage::Tectonics) {
        return None;
    }
    let canon_tp = TectonicsParams { res: canon, ..params.tectonics.clone() };
    let (canon_tect, plates, _) = rg_tectonics::generate_with_model(&canon_tp);
    let mut fine = rg_tectonics::generate_finer(&params.tectonics, rg_tectonics::Normal::of(&canon_tect, &plates));
    let tectonics_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = web_time::Instant::now();
    let canon_params = WorldParams { tectonics: canon_tp, ..params.clone() };
    let (r, runoff, lakes) = erode_canonical(&canon_params, &canon_tect, &plates, on)?;
    if !stage(Stage::Refine) {
        return None;
    }
    // Upsampled and carved: every world of the steady solver, and imported land on any world.
    let carved = || {
        let input = rg_erosion::refine::RefineInput {
            canon_h: &r.height_m,
            canon_t: &canon_tect.height_m,
            canon_lake_m: &r.lake_depth_m,
            canon_closed: &r.closed_lake,
            fine_t: &fine.height_m,
            height_scale: r.height_scale.unwrap_or(1.0),
            fine_pin: fine.pin.as_ref(),
            fine_freedom: fine.guided.as_ref(),
            fine_tolerance: fine.guided_tolerance.as_ref(),
            fine_valley: fine.valley_m.as_ref(),
            // With ages this result is only a guide, and the lakes come last.
            map_lake: fine.map_lake.as_ref().filter(|_| r.aged.is_none()),
            map_downstream: fine.map_downstream.as_ref(),
            runoff: Some(&runoff),
        };
        let mut ep = params.erosion.clone();
        ep.hypsometry_scale = params.tectonics.mountain_scale as f64 * params.erosion.hypsometry_scale;
        rg_erosion::refine::refine(&input, params.tectonics.radius_m, &ep)
    };
    let refined = if let Some(aged) = &r.aged {
        let on_round = |step, steps| on(Progress { stage: Stage::Refine, step, steps });
        let on_import = fine.pin.as_ref().map(|_| carved());
        let import = on_import.as_ref().zip(fine.pin.as_ref()).map(|(r, weight)| rg_erosion::refine_aged::Import { height_m: &r.height_m, course_m: r.course_m.as_ref(), valley_m: fine.valley_m.as_ref(), map_lake: fine.map_lake.as_ref(), map_downstream: fine.map_downstream.as_ref(), weight });
        rg_erosion::refine_aged::refine_aged(aged, &fine.height_m, Some(&runoff), lakes.as_ref().map(|(r, e)| (r, e)), import, params.tectonics.radius_m, &params.erosion, &on_round)?
    } else {
        carved()
    };
    fine.height_m = refined.height_m;
    // Uplift is the canonical rate, sampled onto the hydrology grid.
    let mut uplift = CubeField::<f32>::new(refined.drainage_km2.res);
    let samples: Vec<_> = uplift.iter_samples().map(|(k, _, _, _, d)| (k, d)).collect();
    for (k, d) in samples {
        uplift.data[k] = r.uplift_mm_yr.sample(d);
    }
    let mut hydrology = Hydrology {
        drainage_km2: refined.drainage_km2,
        flow_dir: refined.flow_dir,
        lake_depth_m: refined.lake_depth_m,
        uplift_mm_yr: Some(uplift),
        height_scale: r.height_scale,
        rivers: refined.rivers,
        fjords: Vec::new(),
        stats: r.stats.clone(),
    };
    let erosion_ms = t1.elapsed().as_secs_f64() * 1000.0;

    if !stage(Stage::Climate) {
        return None;
    }
    let (climate_heights, climate, climate_ms) = run_climate(&params, &params.climate_by_hand, &fine.height_m);
    let known = climate_by_hand::for_land(&params, &fine.height_m, &climate);
    hydrology.fjords = fjords::of_world(&params, &fine.height_m, refined.bed_m.as_deref(), &hydrology, &climate_heights, &known);
    drop(known);
    let (normal_heights, normal_climate, _) = run_climate(&params, &params.climate_by_hand, &r.height_m);
    let normal = Ground {
        height_m: r.height_m,
        hydrology: Hydrology {
            drainage_km2: r.drainage_km2,
            flow_dir: r.flow_dir,
            lake_depth_m: r.lake_depth_m,
            uplift_mm_yr: None, // people don't need it
            height_scale: None,
            rivers: r.rivers,
            fjords: Vec::new(),
            stats: r.stats,
        },
        climate_heights: normal_heights,
        climate: normal_climate,
        plates: Some(PlateMap { plate_id: canon_tect.plate_id.clone(), crust: canon_tect.crust.clone(), boundary: canon_tect.boundary.clone() }),
    };
    Some(World { eroded_under: params.planet, eroded_by_hand: params.climate_by_hand.for_land(), close_ups: Vec::new(), history: regional::CrustHistory::of(r.aged, runoff), params, tectonics: fine, hydrology: Some(hydrology), climate_heights, climate, normal: Some(Box::new(normal)), alive: None, timings: Timings { tectonics_ms, erosion_ms, climate_ms } })
}

/// The displayed terrain surface of a world (the committed macro heights, smoothly
/// interpolated; `rg_terrain::TerrainSampler`). Use this everywhere (app, tests, probes) so
/// they all see the same surface.
///
/// This is the bare planet, without its close-ups.
pub fn terrain_sampler(world: &World) -> rg_terrain::TerrainSampler {
    let height = std::sync::Arc::new(world.tectonics.height_m.clone());
    rg_terrain::TerrainSampler::new(height, world.params.tectonics.radius_m)
}

/// Land water balance on a climate run: annual precipitation, potential evapotranspiration
/// (Thornthwaite) and runoff (Budyko–Fu), each on a cube field (res 128), mm/yr.
pub struct WaterBalance {
    pub precip_mm: CubeField<f32>,
    pub pet_mm: CubeField<f32>,
    pub runoff_mm: CubeField<f32>,
    /// Mean land runoff, mm/yr (Earth ≈ 300: ~40,000 km³/yr over ~135 M km²).
    pub mean_land_runoff_mm: f64,
}

pub fn water_balance(planet: &PlanetParams, climate: &ClimateFields, height: &CubeField<f32>) -> WaterBalance {
    let (w, h) = (climate.width, climate.height);
    let mut pr = Vec::with_capacity((w * h) as usize);
    let mut pe = Vec::with_capacity((w * h) as usize);
    let mut ro = Vec::with_capacity((w * h) as usize);
    for y in 0..h {
        let lat = layers::lat_of_row(y, h);
        for x in 0..w {
            let k = climate.index(x, y);
            let p: f64 = climate.precip_mm[k].iter().map(|&v| v as f64).sum();
            let pet = rg_climate::water::thornthwaite_pet_mm(&climate.temp_c[k], lat, planet.axial_tilt_deg);
            pr.push(p as f32);
            pe.push(pet as f32);
            ro.push(rg_climate::water::budyko_fu_runoff_mm(p, pet, rg_climate::water::FU_OMEGA) as f32);
        }
    }
    let to_cube = |v: Vec<f32>| {
        let g = LatLonGrid::from_vec(w, h, v);
        CubeField::<f32>::from_fn(128, |d| g.sample(d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x)))
    };
    let (precip_mm, pet_mm, runoff_mm) = (to_cube(pr), to_cube(pe), to_cube(ro));
    // Land mean (sample density on the cube is uneven; the tangent warp keeps it within
    // ~30%, fine for a normaliser and a sanity check).
    let (mut sum, mut cnt) = (0.0f64, 0usize);
    for (k, _, _, _, d) in runoff_mm.iter_samples() {
        if height.sample(d) > 0.0 {
            sum += runoff_mm.data[k] as f64;
            cnt += 1;
        }
    }
    WaterBalance { precip_mm, pet_mm, runoff_mm, mean_land_runoff_mm: sum / cnt.max(1) as f64 }
}

/// Runoff on the tectonic surface relative to its land mean (1 = average): the erosion
/// solve's discharge proxy. Runoff (Budyko), not precipitation: deserts shed far less water
/// than their rainfall suggests.
fn relative_runoff(planet: &PlanetParams, t: &TectonicSnapshot) -> CubeField<f32> {
    let p = WorldParams { planet: *planet, ..Default::default() };
    let (_, climate, _) = run_climate(&p, &p.climate_by_hand, &t.height_m);
    let wb = water_balance(planet, &climate, &t.height_m);
    let mean = wb.mean_land_runoff_mm.max(1.0) as f32;
    CubeField { res: wb.runoff_mm.res, data: wb.runoff_mm.data.iter().map(|v| v / mean).collect() }
}

/// [`relative_runoff`] for probes.
pub fn relative_runoff_for_probe(planet: &PlanetParams, t: &TectonicSnapshot) -> CubeField<f32> {
    relative_runoff(planet, t)
}

/// The two or three letters of a stored Köppen class, such as "Cfb"; empty when unknown.
pub fn koppen_code(class: u8) -> &'static str {
    rg_climate::Koppen::from_u8(class).map_or("", |k| k.code())
}

/// Re-run only the climate (after changing planet parameters), with the strokes the world has.
/// Heights, and close-ups with them, stay. `climate_by_hand::apply` changes the strokes too.
pub fn rerun_climate(world: &mut World, planet: &PlanetParams) {
    world.params.planet = PlanetParams { radius_m: world.params.tectonics.radius_m, ..*planet };
    let (h, c, ms) = run_climate(&world.params, &world.params.climate_by_hand, &world.tectonics.height_m);
    world.climate_heights = h;
    world.climate = c;
    world.timings.climate_ms = ms;
    if let Some(n) = &mut world.normal {
        (n.climate_heights, n.climate, _) = run_climate(&world.params, &world.params.climate_by_hand, &n.height_m);
    }
    if let Some(a) = &mut world.alive {
        a.behind = true;
    }
}

/// The climate over these heights: of `params.planet`, with `edits`, which can be fewer than the
/// params have.
fn run_climate(params: &WorldParams, edits: &ClimateEdits, height_m: &CubeField<f32>) -> (LatLonGrid<f32>, ClimateFields, f64) {
    let t0 = web_time::Instant::now();
    // Six samples per cell each way, as for Earth when the model was fitted.
    let fine = LatLonGrid::from_cube_field(height_m, 6 * CLIMATE_W, 6 * CLIMATE_H);
    let input = ClimateInput::from_fine(&fine, 6);
    let heights = input.height_m.clone();
    let climate = rg_climate::by_hand::climate_by_hand(&params.planet, &input, edits, params.tectonics.seed);
    (heights, climate, t0.elapsed().as_secs_f64() * 1000.0)
}

#[cfg(test)]
mod progress_tests {
    use super::*;

    fn tiny() -> WorldParams {
        let mut p = WorldParams::default();
        p.tectonics.res = 32;
        // A tiny world is coarser than Normal, so it would be a seed scanner (no erosion,
        // s04). These tests are about erosion progress: erode it directly.
        p.erosion.canonical_res = 0;
        p
    }

    #[test]
    fn cancelling_at_an_erosion_step_stops_generation() {
        let seen = std::cell::RefCell::new(Vec::new());
        let world = generate_with_progress(&tiny(), &|p| {
            seen.borrow_mut().push(p.stage);
            // Stop at the second erosion step.
            !(p.stage == Stage::Erosion && p.step == 2)
        });
        assert!(world.is_none(), "cancelled generation must not return a world");
        let seen = seen.into_inner();
        assert_eq!(seen.first(), Some(&Stage::Tectonics));
        assert!(!seen.contains(&Stage::Climate), "stopped before the final climate pass");
    }

    #[test]
    fn progress_reports_every_erosion_step() {
        let steps = std::cell::RefCell::new(Vec::new());
        let world = generate_with_progress(&tiny(), &|p| {
            if p.stage == Stage::Erosion && p.steps > 0 {
                steps.borrow_mut().push((p.step, p.steps));
            }
            true
        });
        assert!(world.is_some());
        let steps = steps.into_inner();
        let n = steps.last().map(|s| s.1).unwrap_or(0);
        assert!(n > 0 && steps.len() == n as usize, "{steps:?}");
    }
}

/// Resolution coherence guard (s04, Matt: "permanently fix or avoid popping up again").
/// A world finer than the canonical resolution must keep the canonical world's large-scale
/// shape: averaged over each canonical cell it matches the canonical world, and it shares
/// its height calibration. Before s04, erosion ran at full resolution and Ultra lost whole
/// massifs that Normal had (seed 1: height factor 0.75 vs 0.57).
#[cfg(test)]
mod coherence_tests {
    use super::*;
    use glam::DVec3;

    fn world(res: u32, canonical_res: u32, seed: u64) -> World {
        let mut p = WorldParams::default();
        p.tectonics.seed = seed;
        p.tectonics.res = res;
        p.erosion.canonical_res = canonical_res;
        generate(&p)
    }

    #[test]
    fn coarser_than_canonical_is_a_seed_scanner_with_the_same_coast() {
        // 128/96, not 64/48: at ~200 km cells the coastal band alone is ~6% of samples.
        let canon = world(128, 128, 7);
        let scan = world(96, 128, 7);
        assert!(scan.hydrology.is_none(), "a scanner world doesn't erode");
        let (hc, hs) = (&canon.tectonics.height_m, &scan.tectonics.height_m);
        let (mut same, mut total) = (0usize, 0usize);
        for (k, _, _, _, d) in hs.iter_samples() {
            total += 1;
            same += ((hs.data[k] > 0.0) == (hc.sample(d) > 0.0)) as usize;
        }
        let share = same as f64 / total as f64;
        assert!(share > 0.95, "land/sea agreement {share:.3}");
    }

    /// The highest peaks differ by up to 12% on single worlds (156 km cells average them away), so they
    /// count together: one seed alone passed or failed by luck (s12).
    #[test]
    fn refined_world_keeps_the_canonical_shape() {
        let peaks: f64 = [1, 2, 3, 4].map(|seed| keeps_the_canonical_shape(seed) / 4.0).iter().sum();
        assert!((peaks - 1.0).abs() <= 0.1, "p99 {peaks:.3} of Normal's");
    }

    /// Returns the 99th percentile of the refined land's height as a share of Normal's.
    fn keeps_the_canonical_shape(seed: u64) -> f64 {
        let canon = world(64, 64, seed);
        let fine = world(128, 64, seed);
        let (hc, hf) = (&canon.tectonics.height_m, &fine.tectonics.height_m);
        assert_eq!(hf.res, 128);
        let scale = |w: &World| w.hydrology.as_ref().and_then(|h| h.height_scale);
        assert_eq!(scale(&canon), scale(&fine), "refinement must not recalibrate");

        // Fine heights averaged over each canonical cell (5×5 points), on canonical land.
        let cell = hc.spacing_rad();
        let (mut xs, mut ys) = (Vec::new(), Vec::new());
        for (k, _, _, _, d) in hc.iter_samples() {
            if hc.data[k] <= 0.0 || hf.sample(d) <= 0.0 {
                continue;
            }
            let east = DVec3::Z.cross(d).normalize_or(DVec3::X);
            let north = d.cross(east);
            let mean = (0..25)
                .map(|q| {
                    let (x, y) = ((q % 5) as f64 / 4.0 - 0.5, (q / 5) as f64 / 4.0 - 0.5);
                    hf.sample_f64((d + (east * x + north * y) * cell).normalize())
                })
                .sum::<f64>()
                / 25.0;
            xs.push(hc.data[k] as f64);
            ys.push(mean);
        }
        let n = xs.len() as f64;
        let rms = (xs.iter().zip(&ys).map(|(a, b)| (a - b).powi_det(2)).sum::<f64>() / n).sqrt();
        let q = |v: &mut Vec<f64>, f: f64| {
            v.sort_by(f64::total_cmp);
            v[((v.len() - 1) as f64 * f) as usize]
        };
        let (c50, f50) = (q(&mut xs.clone(), 0.5), q(&mut ys.clone(), 0.5));
        let (c99, f99) = (q(&mut xs.clone(), 0.99), q(&mut ys.clone(), 0.99));
        eprintln!("land cells {n} · rms {rms:.0} m · p50 {c50:.0}/{f50:.0} · p99 {c99:.0}/{f99:.0}");
        assert!((f50 - c50).abs() <= 0.1 * c50.max(100.0), "p50 {c50:.0} vs {f50:.0}");
        assert!(rms <= 0.1 * c99, "rms {rms:.0} m vs p99 {c99:.0}");
        f99 / c99
    }

    /// R3.1b gate 1 (erosion half): with strict coasts, erosion's ocean is the mask at its
    /// own nodes, so the eroded surface's sign matches the mask everywhere, and no lake bed
    /// or valley drops to sea level on land.
    #[test]
    fn strict_coasts_survive_erosion() {
        let mut params = WorldParams::default();
        params.tectonics.res = 48;
        params.erosion.canonical_res = 0;
        params.erosion.steps = 8;
        params.tectonics.conditioning.strict = true;
        params.tectonics.conditioning.islands = false;
        let snap = rg_tectonics::generate(&params.tectonics);
        let cover = snap.land_cover.as_ref().unwrap();
        let w = crate::generate(&params);
        let hm = &w.tectonics.height_m;
        let mut checked = 0;
        for (idx, _, _, _, d) in hm.iter_samples() {
            let land = cover.sample(d) > 0.5;
            let h = hm.data[idx];
            assert_eq!(land, h > 0.0, "sample {idx}: mask land {land}, height {h}");
            checked += 1;
        }
        assert!(checked > 0);
    }

    /// The same gate through the refine path (High/XH/Ultra = canonical + refine): the
    /// refined surface's sign must still be the fine mask's (advisor, s05).
    #[test]
    fn strict_coasts_survive_refine() {
        let mut params = WorldParams::default();
        params.tectonics.res = 96;
        params.erosion.canonical_res = 48;
        params.erosion.steps = 8;
        params.tectonics.conditioning.strict = true;
        params.tectonics.conditioning.islands = false;
        let snap = rg_tectonics::generate(&params.tectonics);
        let cover = snap.land_cover.as_ref().unwrap();
        let w = crate::generate(&params);
        let hm = &w.tectonics.height_m;
        assert!(hm.res > params.erosion.canonical_res, "refine path taken");
        let mut miss = 0;
        for (idx, _, _, _, d) in hm.iter_samples() {
            if (cover.sample(d) > 0.5) != (hm.data[idx] > 0.0) {
                miss += 1;
            }
        }
        assert_eq!(miss, 0, "{miss} samples off the mask");
    }
}

