use crate::commands::Command;
use crate::shown::Shown;
use crate::console::Console;
use crate::exporting::ExportJob;
use crate::worldgen::{GenJob, PeopleJob, Poll};
use crate::ui;
use rg_pipeline::{Equirect, Layer, World, WorldParams};
use crate::tiles::TileFeeder;
use rg_render::{ClimateImage, EarthCamera, FlatMap, GradientImage, HeightImage, LayerImage, LayerLook, PlanetRenderer, RenderStyle, SelectView, ViewMode};
use rg_terrain::{TerrainSampler, TileGenerator};
use std::sync::Arc;

/// Display resolution of baked layers: about 4 pixels per base-grid cell across the
/// equator, rounded up to a multiple of 256 and kept within a range. The web range is lower
/// because everything runs on one thread there.
fn layer_size(res: u32) -> (u32, u32) {
    #[cfg(not(target_arch = "wasm32"))]
    const RANGE: (u32, u32) = (2048, 4096);
    #[cfg(target_arch = "wasm32")]
    const RANGE: (u32, u32) = (1440, 2048);
    let width = (4 * res).next_multiple_of(256).clamp(RANGE.0, RANGE.1);
    (width, width / 2)
}

/// Size of the river distance field (s08b): 4.9 km per texel on an Earth-sized world,
/// 32 MB on the GPU. The web build takes half.
#[cfg(not(target_arch = "wasm32"))]
pub const RIVER_FIELD_SIZE: (u32, u32) = (8192, 4096);
#[cfg(target_arch = "wasm32")]
pub const RIVER_FIELD_SIZE: (u32, u32) = (4096, 2048);

/// Mountains are drawn at most this many times as high under clouds.
const CLOUDY_EXAGGERATION: f64 = 12.0;

/// Display-only settings (no regeneration needed).
#[derive(Clone, Debug)]
pub struct DisplayParams {
    /// Vertical exaggeration seen from orbit. It fades to [`Self::NEAR_EXAGGERATION`] as
    /// you zoom in, so mountains look right from both orbit and the ground.
    pub exaggeration: f64,
    /// Keep the orbit exaggeration all the way down instead of fading it (Matt, s02).
    pub keep_relief: bool,
    /// Zoom floor: how many screen points one texel of the stored surface may span before
    /// the camera stops descending (s03; the data is finite, so infinite zoom only shows
    /// blur). Higher = closer.
    pub max_px_per_texel: f64,
    /// Show the colour legend for the active layer.
    pub legend: bool,
    /// How strongly the sea floor's relief shows through the water, 0..1.
    pub sea_floor: f32,
    /// Light and shadow on the ground. Off only to see what they cost.
    pub light: bool,
}

impl DisplayParams {
    pub const NEAR_EXAGGERATION: f64 = 1.5;

    /// Exaggeration for a camera `distance_m` from its target, on a planet of `radius_m`.
    /// Driven by distance (not height above terrain) to avoid a feedback loop.
    pub fn effective_exaggeration(&self, distance_m: f64, radius_m: f64) -> f64 {
        if self.keep_relief {
            return self.exaggeration;
        }
        let t = smoothstep(50_000.0, 0.6 * radius_m, distance_m);
        Self::NEAR_EXAGGERATION + (self.exaggeration.max(Self::NEAR_EXAGGERATION) - Self::NEAR_EXAGGERATION) * t
    }
}

fn smoothstep(a: f64, b: f64, x: f64) -> f64 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

impl Default for DisplayParams {
    fn default() -> Self {
        // 35: Matt's pick on the M1 (s02); 20 made network valleys read as flat grooves.
        // 32 px per texel: ~1300 km above an Ultra world on a 1600 px tall view (s03 start
        // value; Matt tunes it).
        Self { exaggeration: 35.0, keep_relief: false, max_px_per_texel: 32.0, legend: true, sea_floor: 0.7, light: true }
    }
}

/// Performance stats for the HUD. Two different things are measured:
///
/// - **FPS**: frames actually presented per second (wall clock). egui only repaints on
///   input or when asked, so an idle app shows "idle", not a misleading low number.
/// - **CPU frame time**: how long our own `ui()` call took (UI + render submission).
/// - **GPU time**: by the card's own clock, where it has one ([`rg_render::timer`]).
#[derive(Default)]
pub struct FrameStats {
    /// Wall-clock start times of recent frames, seconds.
    frame_starts: std::collections::VecDeque<f64>,
    /// (wall-clock time, CPU ms) of recent frames.
    cpu: std::collections::VecDeque<(f64, f32)>,
    pub bake_ms: f64,
    pub frame_time: Option<rg_render::timer::FrameTime>,
    /// The picture of the planet, in pixels, and how many of the screen's that is along a side.
    pub drawn_px: [u32; 2],
    pub drawn_share: f32,
    last_log: f64,
    pub tiles_drawn: usize,
    pub tiles_resident: usize,
    pub tiles_in_flight: usize,
    pub exaggeration: f64,
}

impl FrameStats {
    const WINDOW_S: f64 = 2.0;

    pub fn frame_started(&mut self, now: f64) {
        self.frame_starts.push_back(now);
        while self.frame_starts.front().is_some_and(|&t| now - t > Self::WINDOW_S) {
            self.frame_starts.pop_front();
        }
    }

    pub fn frame_finished(&mut self, now: f64, cpu_ms: f32) {
        self.cpu.push_back((now, cpu_ms));
        while self.cpu.front().is_some_and(|&(t, _)| now - t > Self::WINDOW_S) {
            self.cpu.pop_front();
        }
    }

    /// Between the last two frames.
    fn gap_ms(&self) -> Option<f32> {
        let mut last = self.frame_starts.iter().rev();
        Some(((last.next()? - last.next()?) * 1000.0) as f32)
    }

    /// Presented frames per second over the last second, or None when idle (no frame in
    /// the last 0.5 s, i.e. egui isn't repainting).
    pub fn fps(&self, now: f64) -> Option<f32> {
        let last = *self.frame_starts.back()?;
        if now - last > 0.5 {
            return None;
        }
        let n = self.frame_starts.iter().filter(|&&t| now - t <= 1.0).count();
        Some(n as f32)
    }

    /// True at most once per second (debug logging).
    pub fn log_due(&mut self, now: f64) -> bool {
        if now - self.last_log >= 1.0 {
            self.last_log = now;
            return true;
        }
        false
    }

    pub fn cpu_avg_ms(&self) -> f32 {
        if self.cpu.is_empty() {
            return 0.0;
        }
        self.cpu.iter().map(|c| c.1).sum::<f32>() / self.cpu.len() as f32
    }

    pub fn cpu_last_ms(&self) -> Option<f32> {
        self.cpu.back().map(|c| c.1)
    }

    pub fn cpu_worst_ms(&self) -> f32 {
        self.cpu.iter().map(|c| c.1).fold(0.0, f32::max)
    }
}

/// Seconds on a monotonic clock (works on wasm too).
pub fn now_s() -> f64 {
    thread_local! { static T0: web_time::Instant = web_time::Instant::now(); }
    T0.with(|t0| t0.elapsed().as_secs_f64())
}

/// Something the app is busy with, for the line at the bottom.
pub struct Work {
    pub what: String,
    /// How far it is, 0..1.
    pub share: Option<f32>,
    /// Esc stops it.
    pub stops: bool,
}

/// What the view shows: for the globe a distance, for the map a width.
#[derive(Clone, Copy, Debug)]
struct Pose {
    lat: f64,
    lon: f64,
    distance_m: f64,
    width_rad: f64,
}

/// The view on its way to a place.
pub struct Flight {
    from: Pose,
    to: Pose,
    start_s: f64,
}

impl Flight {
    /// Along the shortest way, slow at both ends, from higher up in the middle if it is far.
    fn at(&self, t: f64) -> Pose {
        let s = smoothstep(0.0, 1.0, t);
        let (p, q) = (rg_pipeline::layers::dir(self.from.lat, self.from.lon), rg_pipeline::layers::dir(self.to.lat, self.to.lon));
        let angle = p.angle_between(q);
        let side = (q - p * p.dot(q)).normalize_or_zero();
        let d = p * (s * angle).cos() + side * (s * angle).sin();
        let up = 1.0 + angle * (std::f64::consts::PI * s).sin();
        let between = |a: f64, b: f64| (a.max(1e-9).ln() * (1.0 - s) + b.max(1e-9).ln() * s).exp() * up;
        if t >= 1.0 {
            return self.to;
        }
        Pose { lat: d.z.clamp(-1.0, 1.0).asin(), lon: d.y.atan2(d.x), distance_m: between(self.from.distance_m, self.to.distance_m), width_rad: between(self.from.width_rad, self.to.width_rad) }
    }
}

pub struct RealmApp {
    pub params: WorldParams,
    pub display: DisplayParams,
    /// Shared with the thread that settles its people again; changes go through `Arc::make_mut`.
    pub world: Option<Arc<World>>,
    /// The file it is in.
    #[cfg(not(target_arch = "wasm32"))]
    pub document: crate::documents::Document,
    #[cfg(not(target_arch = "wasm32"))]
    pub autosave: crate::autosave::Autosave,
    pub layer: Layer,
    pub view: ViewMode,
    pub camera: EarthCamera,
    /// The flat map: which projection, and what is in view.
    pub map: FlatMap,
    pub style: RenderStyle,
    pub stats: FrameStats,
    pub adapter_info: String,
    /// A message shown in the viewport while a long step runs (it runs on the next frame,
    /// so the message gets painted first).
    pub busy: Option<&'static str>,
    pub status: String,
    /// Info under the cursor, for the readout.
    pub hover: Option<String>,
    /// True while tiles are loading or morphing in (keep repainting).
    pub streaming: bool,
    /// True while the orbit point is still easing onto the ground height (keep repainting).
    pub settling: bool,
    /// Whether the controls sidebar is shown. `None` until the first frame, when it
    /// defaults to hidden on narrow (phone-sized) screens.
    pub show_panel: Option<bool>,
    /// What the window remembers: the open tab, the search, the ruler.
    pub shell: ui::shell::Shell,
    pub flight: Option<Flight>,
    /// What the app has been doing (the developer window).
    pub console: Console,
    /// The parameters of the worlds generated this session, oldest first (s06).
    pub world_history: Vec<rg_pipeline::WorldParams>,
    /// Coast source / import / brush UI state (R3).
    pub coasts: crate::ui::coasts::CoastUi,
    /// Mountains by hand.
    pub mountains: crate::ui::mountains::Mountains,
    pub climate: crate::ui::climate::Climate,
    pub climate_jobs: crate::climate_job::ClimateJobs,
    pub layers: crate::ui::layers::Layers,
    pub ores: crate::ui::ores::Ores,
    pub geojson: crate::ui::geojson_in::GeoJsonIn,
    /// Borders, towns and names over the planet.
    pub people: crate::ui::people::PeopleView,
    /// Where the legend was drawn in the last frame.
    pub legend_rect: Option<egui::Rect>,
    /// The surface-gradient bake in flight (per-pixel lighting; see `normals.rs`).
    #[cfg(not(target_arch = "wasm32"))]
    normals_job: Option<crate::normals::NormalsJob>,
    pub clouds: crate::clouds::Clouds,
    pub typhoons: crate::typhoons::Typhoons,
    pub scenery: crate::scenery::Scenery,
    /// Deepest tile level worth drawing: its cells are half a macro cell (finer would only
    /// re-sample the same smooth surface; lighting comes from the gradient texture).
    max_tile_level: u8,
    /// The world's fjords as lines, each with the sea at its mouth. Their colour is the layer's.
    fjords: Vec<(glam::DVec3, Vec<rg_pipeline::fjords::FjordPoint>)>,
    /// Its rivers as they look from afar.
    river_field: Option<rg_render::RiverImage>,
    /// Size of one texel of the stored surface (m), for the zoom floor. 0 = no world yet.
    surface_texel_m: f64,
    /// The zoom floor (camera distance, m) used last frame, for the HUD and settings.
    pub zoom_floor_m: f64,
    /// How far the eye is above the ground and how exaggerated heights are, in the frame drawn last.
    drawn_with: (f64, f64),
    pub sharpness: crate::sharpness::Sharpness,
    pub turning: Option<crate::measure_drawing::Turning>,
    pub measured: Option<crate::measure_drawing::Measured>,
    /// The renderer has this world's climate.
    has_climate: bool,
    /// `RG_MEASURE=1`: measure once everything is there, and quit.
    pub measure_first: bool,
    /// A screenshot to save after the next render: (path, wait until the world, normals and
    /// tiles have all settled). F12, or `RG_SHOT=<path>` at startup for scripted looks.
    pending_shot: Option<(std::path::PathBuf, bool)>,
    /// `RG_QUIT=1`: quit once the first world is there, the way the system does it (⌘Q, the Dock).
    /// `RG_SHOT` then waits for the question that comes up if work would be lost.
    quit_first: bool,
    /// Quit after the scripted screenshot (`RG_SHOT_EXIT=1`).
    exit_after_shot: bool,
    /// `RG_SHOT_UI=1`: the scripted screenshot is the whole window (panels, overlays and all)
    /// instead of just the planet view. macOS blocks `screencapture` here, so this is how a
    /// session checks the UI.
    shot_ui: bool,
    /// A screenshot of the window to request this frame (the part to keep: all or just the
    /// planet view), and the flag its callback sets.
    ui_shot_due: Option<(std::path::PathBuf, ShotPart)>,
    /// F12 is taking the planet view: no buttons and legend until the picture is in (egui takes
    /// it a frame or two after the request).
    pub bare_view: bool,
    /// Width of the planet view against its height.
    pub view_aspect: f64,
    /// The planet view on screen, points.
    pub view_rect: egui::Rect,
    ui_shot_done: std::sync::Arc<std::sync::atomic::AtomicBool>,
    /// It has been asked for and isn't there yet.
    ui_shot_waits: bool,
    pub close_requested: bool,
    /// World generation running on a background thread (native only; see `worldgen.rs`).
    gen_job: Option<GenJob>,
    /// The shown world's own settings, while one with others is being made.
    pub before: Option<Box<crate::before::Before>>,
    pub close_ups: crate::close_ups::CloseUps,
    pub close_up_tool: crate::ui::close_ups::CloseUpTool,
    /// The people being settled again after a change of their settings.
    pub people_job: Option<PeopleJob>,
    /// The settings that job works with.
    people_params: rg_pipeline::alive::AliveParams,
    pub people_history: crate::people_edits::PeopleHistory,
    /// Maps being written on a background thread (native only; see `exporting.rs`).
    pub(crate) export_job: Option<ExportJob>,
    pub finished_maps: crate::finished_maps::FinishedMaps,
    pub symbols: crate::ui::symbols::Symbols,
    /// The look of a drawn map that the planet wears; the layer is [`Layer::Plain`] then.
    pub map_look: Option<rg_pipeline::looks::Look>,
    pub my_looks: crate::my_looks::MyLooks,
    pub game: crate::ui::game::Game,
    renderer: Option<PlanetRenderer>,
    feeder: TileFeeder,
    /// Terrain sampler for the current world (camera clearance, hover heights).
    pub(crate) terrain: Option<TerrainSampler>,
    equirect: Option<Equirect>,
    texture_id: Option<egui::TextureId>,
    pending: Vec<Command>,
    deferred: Vec<Command>,
}

/// How much the view shows from north to south at the least, m: it stops where a texel of the stored
/// surface is `most` screen points wide. Not pixels: a Retina screen has twice as many, and there the
/// view stopped before it was near enough for detail to come. Where that comes, it may always get
/// near enough.
fn zoom_floor_m(texel_m: f64, view_points: f64, most: f64, detail_comes: bool) -> f64 {
    let sharp = texel_m * view_points.max(1.0) / most.max(1.0);
    if detail_comes { sharp.min(crate::detail::BARE_KM * 1000.0) } else { sharp }
}

impl RealmApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let no_fonts = crate::my_fonts::load();
        ui::theme::apply(&cc.egui_ctx);
        let mut app = Self {
            params: WorldParams::default(),
            display: DisplayParams::default(),
            world: None,
            #[cfg(not(target_arch = "wasm32"))]
            document: Default::default(),
            #[cfg(not(target_arch = "wasm32"))]
            autosave: Default::default(),
            layer: Layer::Satellite,
            view: ViewMode::Globe,
            camera: EarthCamera::new(6_371_000.0),
            map: FlatMap::new(ui::view_bar::last_projection(&cc.egui_ctx)),
            style: RenderStyle { graticule: false, photo: true, background: { let bg = ui::theme::BG; [bg.r(), bg.g(), bg.b()] }, ..Default::default() },
            stats: FrameStats::default(),
            adapter_info: String::new(),
            busy: None,
            status: String::new(),
            hover: None,
            streaming: false,
            settling: false,
            show_panel: None,
            console: Console::new(),
            shell: Default::default(),
            flight: None,
            coasts: Default::default(),
            mountains: Default::default(),
            climate: Default::default(),
            climate_jobs: Default::default(),
            layers: Default::default(),
            ores: Default::default(),
            geojson: Default::default(),
            people: Default::default(),
            legend_rect: None,
            world_history: Vec::new(),
            #[cfg(not(target_arch = "wasm32"))]
            normals_job: None,
            clouds: Default::default(),
            typhoons: Default::default(),
            scenery: Default::default(),
            max_tile_level: 4,
            fjords: Vec::new(),
            river_field: None,
            surface_texel_m: 0.0,
            zoom_floor_m: 0.0,
            drawn_with: (1.0, 1.0),
            sharpness: Default::default(),
            turning: None,
            measured: None,
            has_climate: false,
            measure_first: false,
            pending_shot: None,
            exit_after_shot: false,
            close_requested: false,
            shot_ui: false,
            quit_first: false,
            ui_shot_due: None,
            bare_view: false,
            view_aspect: 1.5,
            view_rect: egui::Rect::ZERO,
            ui_shot_done: Default::default(),
            ui_shot_waits: false,
            gen_job: None,
            before: None,
            close_ups: Default::default(),
            close_up_tool: Default::default(),
            people_job: None,
            people_params: Default::default(),
            people_history: Default::default(),
            export_job: None,
            finished_maps: Default::default(),
            symbols: Default::default(),
            map_look: None,
            my_looks: Default::default(),
            game: Default::default(),
            renderer: None,
            feeder: TileFeeder::new(),
            terrain: None,
            equirect: None,
            texture_id: None,
            pending: vec![Command::Regenerate],
            deferred: Vec::new(),
        };
        app.apply_env_overrides();
        // Started by a script or for a file, it goes straight to the world; else it asks what kind.
        // (`RG_WELCOME=1`: ask all the same.)
        #[cfg(not(target_arch = "wasm32"))]
        {
            let set = |k: &str| std::env::var_os(k).is_some();
            let scripted = std::env::vars_os().any(|(k, _)| k.to_string_lossy().starts_with("RG_"));
            let file = matches!(app.pending.first(), Some(Command::OpenWorld(_)));
            if set("RG_WELCOME") || !(scripted || file) {
                app.pending.clear();
                app.shell.welcome = true;
            }
            app.shell.recent = crate::documents::recent();
            app.shell.copies = crate::autosave::copies();
        }
        if let Some(rs) = cc.wgpu_render_state.as_ref() {
            let info = rs.adapter.get_info();
            app.adapter_info = format!("{} · {:?}", info.name, info.backend);
            #[cfg(not(target_arch = "wasm32"))]
            let capacity = 900;
            #[cfg(target_arch = "wasm32")]
            let capacity = 500;
            app.renderer = Some(PlanetRenderer::new(
                &rs.device,
                &rs.queue,
                &rg_terrain::tile_indices(),
                rg_terrain::TILE_CELLS,
                capacity,
            ));
        }
        no_fonts.into_iter().for_each(|e| app.log(format!("⚠ {e}")));
        app
    }

    /// Native-only startup overrides for scripted screenshots and testing:
    /// `RG_SEED=<n>`, `RG_VIEW=globe|map`, `RG_LAYER=<1-9>`, `RG_RES=<cells per face>`,
    /// camera: `RG_LAT`/`RG_LON`/`RG_HEADING`/`RG_TILT` (degrees), `RG_DIST` (metres);
    /// `RG_PROJECTION=<winkel-tripel, goode, …>` (which flat map);
    /// `RG_MAP_WIDTH=<degrees of longitude>` (2D map zoom, centred on `RG_LAT`/`RG_LON`);
    /// `RG_RIVER_LINES=0` (rivers from the distance field at every zoom, for comparisons);
    /// `RG_EXAG=<×>` and `RG_KEEP_RELIEF=1` (relief); `RG_CONV_SMOOTH=<km>` (uplift blend); `RG_SHOT=<png>` saves the planet view once the
    /// world, normals and tiles have settled (`RG_SHOT_UI=1`: the whole window), and `RG_SHOT_EXIT=1` then quits;
    /// `RG_SAVE=1` saves the first world (`RG_SAVE=ask` with the file dialog), `RG_LOAD=1` starts from the latest saved one, `RG_LOAD=ask` with
    /// the file dialog;
    /// `RG_KIND=<Earthlike, Islands, …>` starts with a kind of world from the first screen;
    /// `RG_QUIT=1` quits once the world is there, as ⌘Q does; `RG_SHOT` then shows the question. With
    /// `RG_QUIT=wait` somebody else quits it;
    /// `RG_CLOUDS=<month, 1-12>` shows clouds, `RG_DRIFT=<0..1>` so far through their drift;
    /// `RG_SCENERY=0` leaves out towns and woods in 3D, `RG_DOWN=<m>,<tilt>` goes so near once `RG_CLOSE_UP` is there;
    /// `RG_BUSY=1` measures (`RG_MEASURE`) while a close-up is in the making;
    /// `RG_CLOSE_UP=<lat>,<lon>,<km>` makes a close-up there first;
    /// `RG_SELECT=<lat>,<lon>` opens the card of the state there.
    fn apply_env_overrides(&mut self) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let var = |k: &str| std::env::var(k).ok();
            use crate::commands::Open;
            // `realmgenesis klerga.rgworld`
            if let Some(file) = std::env::args_os().nth(1).map(std::path::PathBuf::from).filter(|f| f.extension().is_some_and(|x| x == crate::documents::EXTENSION)) {
                self.pending = vec![Command::OpenWorld(Open::File(file))];
            }
            if let Some(which) = var("RG_LOAD") {
                self.pending = vec![Command::OpenWorld(if which == "ask" { Open::Ask } else { Open::Latest })];
            }
            self.quit_first = var("RG_QUIT").is_some_and(|v| v != "wait");
            if let Some(k) = var("RG_KIND").and_then(|v| crate::ui::welcome::Kind::ALL.into_iter().find(|k| format!("{k:?}") == v)) {
                k.set(&mut self.params);
            }
            if let Some(s) = var("RG_SEED").and_then(|v| v.parse().ok()) {
                self.params.tectonics.seed = s;
            }
            if let Some(v) = var("RG_EXAG").and_then(|v| v.parse().ok()) {
                self.display.exaggeration = v;
            }
            if var("RG_KEEP_RELIEF").is_some() {
                self.display.keep_relief = true;
            }
            if let Some(v) = var("RG_PLATEAU").and_then(|v| v.parse().ok()) {
                self.params.erosion.plateau_runoff_mm = v;
            }
            if let Some(v) = var("RG_MATURITY").and_then(|v| v.parse().ok()) {
                self.params.erosion.duration_myr = v;
            }
            if let Some(v) = var("RG_JITTER").and_then(|v| v.parse().ok()) {
                self.params.erosion.node_jitter = v;
            }
            if let Some(v) = var("RG_ROUGH_WL").and_then(|v| v.parse().ok()) {
                self.params.erosion.roughness_wavelength_km = v;
            }
            if let Some(v) = var("RG_CONV_SMOOTH").and_then(|v| v.parse().ok()) {
                self.params.erosion.convergence_smoothing_km = v;
            }
            if let Some(p) = var("RG_SHOT") {
                self.pending_shot = Some((p.into(), true));
                self.exit_after_shot = var("RG_SHOT_EXIT").is_some();
                self.shot_ui = var("RG_SHOT_UI").is_some();
            }
            if let Some(r) = var("RG_RES").and_then(|v| v.parse().ok()) {
                self.params.tectonics.res = r;
            }
            // R3: `RG_ACTIVE_SHARE=<0..1>`, `RG_STRICT=1`, `RG_MASK=<png|svg>` (whole world, or a
            // patch with `RG_MASK_PATCH=lat,lon,km_per_px,rotation`; `RG_MASK_PROJ=equirect`
            // makes the patch plate carrée).
            if let Some(v) = var("RG_ACTIVE_SHARE").and_then(|v| v.parse().ok()) {
                self.params.tectonics.active_share = v;
            }
            if var("RG_STRICT").is_some() {
                self.params.tectonics.conditioning.strict = true;
            }
            if let Some(path) = var("RG_MASK") {
                let place = match var("RG_MASK_PATCH").map(|v| v.split(',').filter_map(|x| x.trim().parse::<f64>().ok()).collect::<Vec<_>>()) {
                    Some(v) if v.len() >= 3 => rg_pipeline::mask::Placement::Patch {
                        center_deg: [v[0], v[1]],
                        km_per_px: v[2],
                        rotation_deg: v.get(3).copied().unwrap_or(0.0),
                        projection: if var("RG_MASK_PROJ").is_some_and(|v| v == "equirect") {
                            rg_pipeline::mask::Projection::Equirect
                        } else {
                            rg_pipeline::mask::Projection::Azimuthal
                        },
                    },
                    _ => rg_pipeline::mask::Placement::WorldEquirect,
                };
                match rg_pipeline::import::load_mask(std::path::Path::new(&path), place.clone()) {
                    Ok(m) => {
                        // Keep the coasts panel in step with the mask.
                        let st = &mut self.coasts;
                        st.file_name = std::path::Path::new(&path).file_name().map_or(path.clone(), |n| n.to_string_lossy().into_owned());
                        if let rg_pipeline::mask::Placement::Patch { center_deg, km_per_px, rotation_deg, projection } = place {
                            (st.patch, st.lat, st.lon, st.km_per_px, st.rotation) = (true, center_deg[0], center_deg[1], km_per_px, rotation_deg);
                            st.projection = projection;
                            // `RG_PLACE=1`: start in "Move patch" (handles shown), for screenshots.
                            st.placing = var("RG_PLACE").is_some();
                        }
                        let mut m = m;
                        // s07: `RG_HEIGHT=max_m,sea_grey[,smooth_px[,freedom[,tolerance]]]` imports
                        // it as a heightmap (exact unless a freedom is given); `RG_BLANK=1` puts
                        // it on a blank ocean.
                        if let Some(v) = var("RG_HEIGHT").map(|v| v.split(',').filter_map(|x| x.trim().parse::<f32>().ok()).collect::<Vec<_>>())
                            && v.len() >= 2
                        {
                            use rg_pipeline::mask::{DEFAULT_TOLERANCE, Elevation, MaskAdjust};
                            let adjust = MaskAdjust { threshold: v[1] / 255.0, invert: false };
                            let mut probe = m.clone();
                            probe.adjust = adjust;
                            let e = Elevation {
                                max_m: v[0],
                                smooth_px: v.get(2).copied().unwrap_or(0.0),
                                freedom: v.get(3).copied().unwrap_or(0.0).clamp(0.0, 1.0),
                                tolerance: v.get(4).copied().unwrap_or(DEFAULT_TOLERANCE),
                                sea_floor: rg_pipeline::import::has_bathymetry(&probe),
                                ..Default::default()
                            };
                            let user = rg_pipeline::import::user_placement(&m);
                            match rg_pipeline::import::layer_from_bytes((*m.source).clone(), &m.source_kind, user, m.decode.clone(), adjust, Some(e), None) {
                                Ok(h) => m = h,
                                Err(err) => eprintln!("RG_HEIGHT: {err}"),
                            }
                        }
                        if var("RG_BLANK").is_some() {
                            self.params.tectonics.conditioning.outside_procedural = false;
                            self.params.tectonics.conditioning.islands = false;
                        }
                        m.name = st.file_name.clone();
                        self.params.tectonics.conditioning.masks = vec![std::sync::Arc::new(m)];
                        self.params.tectonics.conditioning.strict = true;
                    }
                    Err(e) => eprintln!("RG_MASK: {e}"),
                }
            }
            let deg = |k: &str| var(k).and_then(|v| v.parse::<f64>().ok()).map(f64::to_radians);
            if let Some(v) = deg("RG_LAT") {
                self.camera.lat = v;
            }
            if let Some(v) = deg("RG_LON") {
                self.camera.lon = v;
            }
            if let Some(v) = var("RG_DIST").and_then(|v| v.parse::<f64>().ok()) {
                self.camera.distance_m = v;
            }
            if let Some(v) = deg("RG_HEADING") {
                self.camera.heading = v;
            }
            if let Some(v) = deg("RG_TILT") {
                self.camera.tilt = v.min(self.camera.max_tilt());
            }
            if var("RG_VIEW").as_deref() == Some("map") {
                self.view = ViewMode::Map;
            }
            if let Some(kind) = var("RG_PROJECTION").and_then(|v| rg_geo::ProjectionKind::from_key(&v)) {
                self.map = FlatMap::of(rg_geo::MapProjection { middle_deg: [self.camera.lat.to_degrees(), self.camera.lon.to_degrees()], ..rg_geo::MapProjection::new(kind) });
            }
            if let Some(v) = deg("RG_MAP_WIDTH") {
                self.map.look_at(self.camera.lat, self.camera.lon, v, 1.6);
            }
            if let Some((lat, lon)) = var("RG_SELECT").and_then(|v| v.split_once(',').and_then(|(a, b)| Some((a.trim().parse::<f64>().ok()?, b.trim().parse::<f64>().ok()?)))) {
                self.people.select_at = Some((lat.to_radians(), lon.to_radians()));
            }
            if let Some(v) = var("RG_CLOSE_UP").map(|v| v.split(',').filter_map(|x| x.trim().parse::<f64>().ok()).collect::<Vec<_>>())
                && let [lat, lon, km] = v[..] {
                    self.close_ups.at_start = Some(crate::close_ups::window(lat, lon, km, self.params.tectonics.radius_m));
                }
            if let Some(month) = var("RG_CLOUDS") {
                self.clouds.on = true;
                self.clouds.held = var("RG_DRIFT").and_then(|t| t.parse().ok());
                if let Some(m) = month.parse::<u8>().ok().filter(|m| (1..=12).contains(m)) {
                    self.layers.when = rg_pipeline::layers::When::Month(m - 1);
                }
            }
            self.measure_first = var("RG_MEASURE").is_some();
            self.shell.developer = var("RG_PERFORMANCE").is_some();
            // 1 to 4: light, slopes, triangles, detail.
            use rg_render::Xray;
            if let Some(x) = var("RG_XRAY").and_then(|v| v.parse::<usize>().ok()).and_then(|k| [Xray::Off, Xray::Light, Xray::Slopes, Xray::Triangles, Xray::Detail].get(k).copied()) {
                self.style.xray = x;
            }
            if let Some(v) = var("RG_PEOPLE") {
                self.people.shown = v != "0";
            }
            if var("RG_RIVER_LINES").as_deref() == Some("0") {
                self.style.river_lines = false;
            }
            if let Some(n) = var("RG_LAYER").and_then(|v| v.parse::<usize>().ok())
                && let Some(l) = Layer::ALL.get(n.saturating_sub(1)) {
                    self.layer = *l;
                }
            if let Some(look) = var("RG_LOOK").and_then(|v| rg_pipeline::looks::Look::built_in().into_iter().find(|l| l.name.replace(' ', "").eq_ignore_ascii_case(&v))) {
                (self.layer, self.map_look) = (Layer::Plain, Some(look));
            }
        }
    }

    /// Whether background tile generation is stopped (the red button).
    pub fn tiles_paused(&self) -> bool {
        self.feeder.paused()
    }

    /// Add a line to the console (and stderr natively).
    pub fn log(&mut self, msg: impl Into<String>) {
        self.console.log(now_s(), msg);
    }

    /// True while a world is being generated in the background (native).
    pub fn generating(&self) -> bool {
        self.gen_job.is_some()
    }

    /// True while maps are being written in the background (native).
    pub fn exporting(&self) -> bool {
        self.export_job.is_some()
    }

    /// Latitude and longitude in the middle of the view, whole degrees.
    pub fn looking_at(&self) -> [f64; 2] {
        let (lat, lon) = match self.view {
            ViewMode::Globe => (self.camera.lat, self.camera.lon),
            ViewMode::Map => self.map_middle(),
        };
        let lon = lon - (lon / std::f64::consts::TAU).round() * std::f64::consts::TAU;
        [lat.to_degrees().round(), lon.to_degrees().round()]
    }

    /// Latitude and longitude in the middle of the flat map's view.
    pub fn map_middle(&self) -> (f64, f64) {
        let d = self.map.on(self.view_aspect).middle();
        (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x))
    }

    /// What the view shows, for a flat map. `None` when that is more than about a continent.
    pub fn shown_region(&self) -> Option<rg_pipeline::vector::RegionalMap> {
        const LARGEST_KM: f64 = 8000.0;
        let radius_km = self.camera.radius_m / 1000.0;
        let (lat, lon, width, height) = match self.view {
            ViewMode::Globe => {
                let height = 2.0 * (0.5 * self.camera.fov_y).tan() * self.camera.distance_m / 1000.0;
                (self.camera.lat, self.camera.lon, height * self.view_aspect, height)
            }
            ViewMode::Map => {
                let (lat, lon) = self.map_middle();
                if self.map.plain().is_some() {
                    // It is stretched from west to east.
                    let across = self.map.width_rad() * radius_km;
                    (lat, lon, across * lat.cos().max(0.05), across / self.view_aspect)
                } else {
                    let across = self.map.width_rad() / self.map.scale_at(rg_pipeline::layers::dir(lat, lon)) * radius_km;
                    (lat, lon, across, across / self.view_aspect)
                }
            }
        };
        let fits = width.max(height) <= LARGEST_KM.min(1.25 * radius_km);
        let lon = lon - (lon / std::f64::consts::TAU).round() * std::f64::consts::TAU;
        fits.then(|| rg_pipeline::vector::RegionalMap { centre_deg: [lat.to_degrees(), lon.to_degrees()], size_km: [width.round().max(1.0), height.round().max(1.0)] })
    }

    /// What is being worked on, or `None` when idle.
    pub fn work(&self, now_s: f64) -> Option<Work> {
        use rg_pipeline::Stage;
        /// The steps in words, and how far the whole is when each begins (measured at Normal; a
        /// finer world stays longer in the later ones).
        fn step(s: Stage) -> (&'static str, f32, f32) {
            match s {
                Stage::Tectonics => ("Continents and mountains", 0.0, 0.12),
                Stage::ClimatePre => ("The first winds and rain", 0.12, 0.28),
                Stage::Erosion => ("Rivers carve the land", 0.28, 0.68),
                Stage::Refine => ("Finer valleys and ridges", 0.68, 0.72),
                Stage::Climate => ("Climate, currents and biomes", 0.72, 0.85),
                Stage::Towns => ("People settle", 0.85, 0.9),
                Stage::Realms => ("Cultures and states", 0.9, 0.95),
                Stage::Names => ("Names", 0.95, 0.96),
                Stage::Roads => ("Roads and trade", 0.96, 1.0),
                Stage::CloseUp => ("Close-up", 0.0, 1.0),
            }
        }
        if let Some(job) = &self.gen_job {
            let Some(p) = job.latest else { return Some(Work { what: "Starting".into(), share: Some(0.0), stops: true }) };
            let (what, from, to) = step(p.stage);
            if job.cancelling() {
                return Some(Work { what: "Stopping…".into(), share: Some(from), stops: false });
            }
            let part = if p.steps > 0 { p.step as f32 / p.steps as f32 } else { 0.0 };
            return Some(Work { what: what.into(), share: Some(from + (to - from) * part), stops: true });
        }
        if self.climate_jobs.running() {
            return Some(Work { what: "Wind and rain".into(), share: None, stops: false });
        }
        if self.clouds.busy() {
            return Some(Work { what: "Clouds".into(), share: None, stops: false });
        }
        if let Some(job) = &self.people_job {
            let (what, from, _) = job.latest.map_or(("People settle", 0.85, 0.9), |p| step(p.stage));
            return Some(Work { what: what.into(), share: Some(((from - 0.85) / 0.15).max(0.0)), stops: true });
        }
        if let Some(job) = &self.close_ups.job {
            let (what, share) = crate::close_ups::progress(job);
            if self.close_ups.passing {
                let what = if self.close_ups.passing_place().is_some() { "Adding detail here" } else { "Getting ready for detail" };
                return Some(Work { what: what.into(), share: Some(share), stops: true });
            }
            return Some(Work { what: format!("Close-up: {what} · {:.0} s", now_s - job.started_s), share: Some(share), stops: true });
        }
        if self.finished_maps.drawing() {
            return Some(Work { what: "Drawing the map".into(), share: None, stops: false });
        }
        if let Some(job) = &self.export_job {
            return Some(Work { what: "Exporting".into(), share: Some(job.percent() as f32 / 100.0), stops: false });
        }
        None
    }

    /// Turn the view to a place, showing about `km` around it (0: as much as now).
    pub fn fly_to(&mut self, to: glam::DVec3, km: f64) {
        self.finished_maps.close(); // it covers the view
        let (lat, lon) = (to.z.clamp(-1.0, 1.0).asin().clamp(-1.5, 1.5), to.y.atan2(to.x));
        let radius_km = self.camera.radius_m / 1000.0;
        let aspect = self.view_aspect.max(0.2);
        let distance_m = if km > 0.0 { km * 1000.0 / (2.0 * (0.5 * self.camera.fov_y).tan()) } else { self.camera.distance_m };
        let width_rad = if km > 0.0 { self.map.width_for(lat, lon, km / radius_km * aspect) } else { self.map.width_rad() };
        let to = Pose { lat, lon, distance_m: distance_m.min(self.camera.max_distance()), width_rad: width_rad.min(std::f64::consts::TAU) };
        self.flight = Some(Flight { from: self.pose(), to, start_s: now_s() });
    }

    fn pose(&self) -> Pose {
        let (lat, lon) = if self.view == ViewMode::Globe { (self.camera.lat, self.camera.lon) } else { self.map_middle() };
        Pose { lat, lon, distance_m: self.camera.distance_m, width_rad: self.map.width_rad() }
    }

    /// The next step of a flight. Call before the view is drawn.
    pub fn fly(&mut self, now_s: f64) {
        const SECONDS: f64 = 0.9;
        let Some(f) = &self.flight else { return };
        let t = ((now_s - f.start_s) / SECONDS).clamp(0.0, 1.0);
        let p = f.at(t);
        (self.camera.lat, self.camera.lon, self.camera.distance_m) = (p.lat, p.lon, p.distance_m.min(self.camera.max_distance()));
        self.camera.tilt = self.camera.tilt.min(self.camera.max_tilt());
        self.map.look_at(p.lat, p.lon, p.width_rad, self.view_aspect);
        if t >= 1.0 {
            self.flight = None;
        }
    }

    /// Say in the status bar and the console how something went.
    pub fn tell(&mut self, result: Result<String, String>) {
        let msg = result.unwrap_or_else(|e| format!("⚠ {e}"));
        if !msg.is_empty() {
            self.log(msg.clone());
            self.status = msg;
        }
    }

    pub fn push(&mut self, c: Command) {
        self.pending.push(c);
    }

    fn apply(&mut self, c: Command, rs: &egui_wgpu::RenderState) {
        match c {
            // Enforced here, not only by disabled buttons: the G/R shortcuts bypass buttons.
            Command::Regenerate | Command::RandomizeSeed | Command::OpenWorld(_) | Command::NewWorld(_)
                if self.generating() =>
            {
                self.log("Busy generating a world; that will have to wait until it's done.");
            }
            #[cfg(not(target_arch = "wasm32"))]
            Command::Regenerate | Command::RandomizeSeed if crate::documents::ask_before(self, &c) => {}
            Command::Regenerate | Command::RandomizeSeed => self.start_generation(c),
            Command::SetLayer(l) => {
                self.layer = l;
                self.map_look = None;
                self.bake_layer(rs);
            }
            Command::SetMapLook(look) => {
                self.layer = Layer::Plain;
                self.map_look = Some(*look);
                self.bake_layer(rs);
            }
            Command::SetView(v) => self.view = v,
            Command::TogglePanel => self.show_panel = Some(!self.show_panel.unwrap_or(true)),
            Command::ToggleTileStreaming => {
                self.feeder.set_paused(!self.feeder.paused());
                self.log(if self.feeder.paused() { "Background rendering stopped." } else { "Background rendering resumed." });
            }
            Command::TogglePeople => self.people.shown = !self.people.shown,
            Command::Select(thing) => crate::ui::people::select(self, thing),
            Command::Rename { .. } | Command::NewName(_) | Command::SetSound { .. } | Command::WriteNote { .. } | Command::SetRelation { .. } | Command::SetArms { .. } | Command::SetBuildings { .. } | Command::NewArms(_) | Command::EditArmy(_) => crate::people_edits::apply(self, c),
            Command::EditPeople(e) => crate::people_edits::edit(self, e),
            Command::EditLandmark(e) => crate::people_edits::edit_landmark(self, e),
            Command::TakeTool(t) => crate::ui::people_tools::take(self, t),
            Command::UpdatePeople if self.generating() => {}
            Command::UpdatePeople => self.update_people(rs),
            Command::MakeCloseUp(window) => crate::close_ups::start(self, window),
            Command::RemakeCloseUp(id) => crate::close_ups::remake(self, id),
            Command::KeepCloseUp(id) => crate::close_ups::keep(self, id),
            Command::StopCloseUp => {
                if let Some(job) = &self.close_ups.job {
                    job.cancel();
                }
            }
            Command::RemoveCloseUp(id) => crate::close_ups::remove(self, id),
            Command::MeasureDrawing => self.measure_drawing(rs),
            Command::ToggleConsole => self.shell.developer = !self.shell.developer,
            Command::Welcome(on) => {
                self.shell.welcome = on && !self.generating();
                #[cfg(not(target_arch = "wasm32"))]
                {
                    self.shell.copies = crate::autosave::copies();
                }
            }
            #[cfg(not(target_arch = "wasm32"))]
            Command::NewWorld(kind) if crate::documents::ask_before_new(self, kind) => {}
            Command::NewWorld(kind) => ui::welcome::begin(self, kind),
            Command::ShowFolder => {
                #[cfg(not(target_arch = "wasm32"))]
                crate::files::show_folder(self);
            }
            Command::CancelGeneration => {
                if let Some(job) = &self.close_ups.job {
                    job.cancel();
                }
                if let Some(job) = &self.people_job {
                    job.cancel();
                }
                if let Some(job) = self.gen_job.as_ref().filter(|j| !j.cancelling()) {
                    job.cancel();
                    self.log("Cancelling: generation stops at the next step.");
                }
            }
            Command::ResetCamera => {
                self.flight = None;
                self.camera = EarthCamera::new(self.camera.radius_m);
                self.map = FlatMap::new(self.map.kind());
            }
            Command::DrawMap => {
                let started = crate::finished_maps::draw(self);
                self.tell(started);
            }
            Command::CloseMap => self.finished_maps.close(),
            Command::SaveScreenshot => {
                #[cfg(not(target_arch = "wasm32"))]
                match crate::files::shot_path() {
                    Ok(p) => self.pending_shot = Some((p, false)),
                    Err(e) => self.log(format!("⚠ {e}")),
                }
            }
            Command::SaveWorld | Command::SaveWorldAs | Command::OpenWorld(_) | Command::ExportMaps | Command::ExportView | Command::ExportFlat | Command::SaveMap | Command::ExportCloseUp(_) | Command::ExportGame | Command::ExportGazetteer(_) | Command::ExportTown(_) | Command::ExportArms(_) => {
                crate::files::handle(self, c, rs);
            }
        }
    }

    /// Start generating a world from the current parameters. Native: on a background thread,
    /// with progress in the status bar (`poll_generation` picks the result up). Web: no
    /// threads, so the old path (busy message this frame, generate next frame).
    pub fn start_generation(&mut self, c: Command) {
        if matches!(c, Command::RandomizeSeed) {
            self.params.tectonics.seed = random_seed();
        }
        let (seed, res) = (self.params.tectonics.seed, self.params.tectonics.res);
        // The list to go back to.
        self.world_history.push(self.params.clone());
        if self.world_history.len() > 30 {
            self.world_history.remove(0);
        }
        #[cfg(not(target_arch = "wasm32"))]
        let old = self.world.as_ref().filter(|w| w.params.tectonics.seed == seed).and_then(|w| Some((w.alive.clone()?, w.params.alive.edits.clone())));
        #[cfg(not(target_arch = "wasm32"))]
        match GenJob::generate(self.params.clone(), old, now_s()) {
            Ok(job) => {
                // What they work on is about to be replaced.
                self.people_job = None;
                self.climate_jobs.forget();
                self.log(format!("Generating world: seed {seed}, {res} cells per face"));
                self.gen_job = Some(job);
            }
            Err(e) => {
                self.log(format!("⚠ Couldn't start generation: {e}"));
                crate::before::put_back(self);
            }
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.log(format!("Generating world: seed {seed}, {res} cells per face"));
            if self.busy.is_none() {
                self.busy = Some("Generating world…");
            }
            self.deferred.push(Command::Regenerate);
        }
    }

    /// Pick up progress and the finished world from the background job (native).
    fn poll_generation(&mut self, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
        let Some(job) = self.gen_job.as_mut() else { return };
        let (stages, state) = job.poll();
        let started = job.started_s;
        for p in stages {
            self.log(format!("  {} (+{:.1} s)", p.stage.label(), now_s() - started));
        }
        match state {
            // Tick the status line at 10 Hz, not 60: nothing else changes meanwhile.
            Poll::Working => ctx.request_repaint_after(std::time::Duration::from_millis(100)),
            Poll::Done(world) => {
                self.gen_job = None;
                self.before = None;
                self.coasts.history.generated = Some(world.params.tectonics.clone());
                #[cfg(not(target_arch = "wasm32"))]
                if let Some(how) = std::env::var_os("RG_SAVE") {
                    self.push(if how == "ask" { Command::SaveWorldAs } else { Command::SaveWorld });
                }
                let t = world.timings.clone();
                let mut world = *world;
                if world.params.alive.edits != self.params.alive.edits {
                    // Something was renamed while this world was being made.
                    rg_pipeline::alive::set_names(&mut world, &self.params.alive.edits);
                }
                // The new world shows the imported land itself now, unless it is being moved.
                self.coasts.show_mask &= self.coasts.placing;
                self.shell.measure = None;
                #[cfg(not(target_arch = "wasm32"))]
                self.document.new_world(self.world.as_ref().map(|w| &w.params), &world.params);
                self.people_job = None;
                self.world = Some(Arc::new(world));
                self.after_world_changed(rs, true);
                self.log(format!(
                    "World ready in {:.1} s (tectonics {:.0} ms, erosion {:.0} ms, climate {:.0} ms)",
                    now_s() - started,
                    t.tectonics_ms,
                    t.erosion_ms,
                    t.climate_ms
                ));
                if self.world.as_ref().is_some_and(|w| w.alive.is_none() && rg_pipeline::alive::can_populate(w)) {
                    self.log("⚠ Its people couldn't settle. That is a bug. \"Settle people\" under Peoples tries again.");
                }
            }
            Poll::Cancelled => {
                self.gen_job = None;
                crate::before::put_back(self);
                self.log(format!("Generation cancelled after {:.1} s. The previous world is still shown.", now_s() - started));
                self.people_catch_up();
            }
            Poll::Failed(why) => {
                self.gen_job = None;
                crate::before::put_back(self);
                self.log(format!("⚠ World generation failed ({why}). That is a bug. The previous world is still shown."));
                self.people_catch_up();
            }
        }
    }

    /// The generation that stopped the people's own work didn't come to an end.
    fn people_catch_up(&mut self) {
        if self.world.as_ref().is_some_and(|w| w.alive.as_ref().is_some_and(|a| a.behind)) {
            self.push(Command::UpdatePeople);
        }
    }

    /// Settle the shown world again with the current settings.
    fn update_people(&mut self, _rs: &egui_wgpu::RenderState) {
        let Some(world) = &self.world else { return };
        self.people_params = self.params.alive.clone();
        #[cfg(not(target_arch = "wasm32"))]
        match PeopleJob::settle(Arc::clone(world), self.people_params.clone(), now_s()) {
            Ok(job) => self.people_job = Some(job),
            Err(e) => self.log(format!("⚠ Couldn't settle the people: {e}")),
        }
        #[cfg(target_arch = "wasm32")]
        {
            let made = rg_pipeline::alive::settle_again(world, &self.people_params, &|_| true);
            self.take_people(_rs, made);
        }
    }

    fn take_people(&mut self, rs: &egui_wgpu::RenderState, made: Option<rg_pipeline::alive::Alive>) {
        let (Some(world), Some(alive)) = (&mut self.world, made) else { return };
        let w = Arc::make_mut(world);
        w.alive = Some(alive);
        w.params.alive = self.people_params.clone();
        // Something was renamed meanwhile.
        rg_pipeline::alive::set_names(w, &self.params.alive.edits);
        crate::ui::people::rebuild(self);
        self.finished_maps.draw_again();
        if self.layer.is_people() || self.layers.over.iter().any(|o| o.layer.is_people()) {
            self.bake_layer(rs);
        }
    }

    fn poll_people(&mut self, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
        let Some(job) = &mut self.people_job else { return };
        let started = job.started_s;
        let (made, text) = match job.poll().1 {
            Poll::Working => return ctx.request_repaint_after(std::time::Duration::from_millis(100)),
            Poll::Done(alive) => (Some(*alive), format!("People settled in {:.1} s", now_s() - started)),
            Poll::Cancelled => (None, "The people stay as they were.".into()),
            Poll::Failed(why) => (None, format!("⚠ Settling the people failed ({why}). That is a bug. They stay as they were.")),
        };
        self.people_job = None;
        self.log(text);
        self.take_people(rs, made);
    }

    /// Report a finished export (native).
    fn poll_export(&mut self, ctx: &egui::Context) {
        let Some(job) = &self.export_job else { return };
        let Some(result) = job.poll() else {
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
            return;
        };
        let msg = match result {
            Ok(1) => format!("Exported 1 file to {}", job.folder.display()),
            Ok(files) => format!("Exported {files} files to {}", job.folder.display()),
            Err(e) => format!("⚠ {e}"),
        };
        self.export_job = None;
        self.log(msg.clone());
        self.status = msg;
    }

    fn run_deferred(&mut self, c: Command, rs: &egui_wgpu::RenderState) {
        if let Command::Regenerate = c {
            self.regenerate(rs);
        }
    }

    pub fn world_mut(&mut self, change: impl FnOnce(&mut World)) {
        self.finished_maps.forget_ground();
        if let Some(w) = &mut self.world {
            change(Arc::make_mut(w));
        }
    }

    /// The shown world has another climate now. People follow it, a few seconds later.
    pub fn climate_changed(&mut self, rs: &egui_wgpu::RenderState) {
        self.people_job = None;
        self.after_world_changed(rs, false);
        if self.world.as_ref().is_some_and(|w| rg_pipeline::alive::can_populate(w)) {
            self.update_people(rs);
        }
    }

    fn regenerate(&mut self, rs: &egui_wgpu::RenderState) {
        let mut world = rg_pipeline::generate(&self.params);
        repopulate(&mut world);
        self.world = Some(Arc::new(world));
        self.after_world_changed(rs, true);
    }

    /// Re-derive everything shown from the current world.
    pub fn after_world_changed(&mut self, rs: &egui_wgpu::RenderState, heights_changed: bool) {
        let Some(world) = self.world.as_ref() else { return };
        self.finished_maps.close(); // it shows the world as it was
        self.ores.forget();
        self.style.radius_m = world.params.tectonics.radius_m;
        if heights_changed || self.equirect.is_none() {
            self.climate_jobs.forget();
            self.climate.came_out.clear();
            self.layers.lines = Default::default(); // they go round the land
            let t0 = web_time::Instant::now();
            let (lw, lh) = layer_size(world.tectonics.height_m.res);
            let eq = Equirect::new(world, lw, lh);
            if let Some(r) = self.renderer.as_mut() {
                r.set_heights(
                    &rs.device,
                    &rs.queue,
                    &HeightImage { width: eq.width, height: eq.height, metres: eq.heights.clone(), snow_noise: eq.ragged.clone() },
                );
            }
            if let Some(r) = self.renderer.as_mut() {
                let (res, field) = rg_pipeline::layers::bake_coast(world);
                r.set_coast(&rs.device, &rs.queue, &rg_render::CoastImage { res, field });
            }
            self.equirect = Some(eq);
            self.stats.bake_ms = t0.elapsed().as_secs_f64() * 1000.0;
            self.symbols.forget();
            if self.close_ups.new_world() {
                self.log("The close-up in the making belonged to the last world.");
            }
            self.start_tiles(rs);
            if let Some(world) = &self.world {
                let shown = Shown::of(world, self.max_tile_level);
                self.take_shown(rs, shown);
            }
        } else {
            crate::ui::people::rebuild(self);
        }
        self.close_ups.repaint();
        self.has_climate = false;
        self.bake_layer(rs);
        let w = self.world.as_ref().unwrap();
        self.status = format!(
            "Seed {} · land {:.1}% · {} plates",
            w.params.tectonics.seed,
            w.tectonics.land_fraction * 100.0,
            w.tectonics.plates.len()
        );
    }

    /// The same after a close-up came or went. The planet itself didn't change, so only what shows
    /// the close-up is made again.
    pub fn after_close_ups_changed(&mut self, rs: &egui_wgpu::RenderState, shown: Shown) {
        let Some(r) = self.renderer.as_mut() else { return };
        self.feeder.change_patches(TileGenerator { sampler: shown.terrain.clone(), planet_level: self.max_tile_level }, &mut r.tiles);
        self.take_shown(rs, shown);
        // Borders and roads bend to the finer land, so the layers that show them are made again, too.
        if self.layer.is_people() || self.layers.over.iter().any(|o| o.layer.is_people()) {
            self.bake_layer(rs);
        } else {
            // The planet's own picture is the same: painting it again froze the window for a second.
            self.paint_close_ups(rs);
            self.paint_waters(rs);
        }
    }

    /// The finest level of tiles outside close-ups.
    pub fn planet_level(&self) -> u8 {
        self.max_tile_level
    }

    /// Hand over all but the colours (`bake_layer`).
    fn take_shown(&mut self, rs: &egui_wgpu::RenderState, shown: Shown) {
        let Some(r) = self.renderer.as_mut() else { return };
        let radius_m = shown.terrain.radius_m;
        let planet_cell_m = rg_terrain::tile::cell_size_m(self.max_tile_level, radius_m) * 2.0;
        r.set_close_ups(&rs.device, &rs.queue, &shown.images, &shown.close_rivers, radius_m, planet_cell_m);
        r.set_river_lines(&rs.device, &shown.rivers, radius_m);
        (self.terrain, self.fjords, self.river_field) = (Some(shown.terrain), shown.fjords, shown.river_field);
        crate::ui::people::take_drawn(self, shown.people);
    }

    /// Point the tile streamer at the current world (clears the tile cache).
    fn start_tiles(&mut self, rs: &egui_wgpu::RenderState) {
        let Some(world) = self.world.as_ref() else { return };
        let radius = world.params.tectonics.radius_m;
        // R2 (s03): the display is the committed macro surface (smooth bicubic), lit per
        // pixel from the baked gradient. The streamed detail network is gone from the app.
        let sampler = rg_pipeline::close_up::display_sampler(world);
        let macro_res = world.tectonics.height_m.res;
        // Tile cells of half a macro cell: 64 · 2^L ≥ 2 · res.
        self.max_tile_level = ((2.0 * macro_res as f64 / rg_terrain::TILE_CELLS as f64).log2().ceil().max(2.0)) as u8;
        self.surface_texel_m =
            std::f64::consts::FRAC_PI_2 * radius / rg_terrain::gradient::gradient_res(macro_res) as f64;
        if (self.camera.radius_m - radius).abs() > 1.0 {
            let scale = radius / self.camera.radius_m;
            self.camera.radius_m = radius;
            self.camera.distance_m *= scale;
        }
        if let Some(r) = self.renderer.as_mut() {
            self.feeder.set_world(TileGenerator { sampler: sampler.clone(), planet_level: self.max_tile_level }, &mut r.tiles, &rs.device, now_s());
        }
        // The planet's own: a close-up brings its slopes along.
        self.start_normals(rs, &sampler.bare());
        self.terrain = Some(sampler);
    }

    /// Reset the lighting gradient to flat and bake the new world's (in the background
    /// natively).
    fn start_normals(&mut self, rs: &egui_wgpu::RenderState, sampler: &TerrainSampler) {
        if let Some(r) = self.renderer.as_mut() {
            r.set_gradient(&rs.device, &rs.queue, &GradientImage { res: 1, data: vec![[0.0; 2]; 24] });
        }
        #[cfg(not(target_arch = "wasm32"))]
        match crate::normals::NormalsJob::spawn(sampler.clone()) {
            Ok(job) => {
                self.normals_job = Some(job);
                self.log("  Baking surface normals…");
            }
            Err(e) => self.log(format!("⚠ Couldn't start the normals bake: {e}")),
        }
        #[cfg(target_arch = "wasm32")]
        {
            let img = crate::normals::bake(sampler);
            if let Some(r) = self.renderer.as_mut() {
                r.set_gradient(&rs.device, &rs.queue, &img);
            }
        }
    }

    /// Upload the gradient once its bake finishes (native).
    #[cfg(not(target_arch = "wasm32"))]
    fn poll_normals(&mut self, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
        use crate::normals::NormalsPoll;
        let Some(job) = self.normals_job.as_ref() else { return };
        match job.poll() {
            NormalsPoll::Working => ctx.request_repaint_after(std::time::Duration::from_millis(100)),
            NormalsPoll::Done(img, secs) => {
                self.normals_job = None;
                if let Some(r) = self.renderer.as_mut() {
                    r.set_gradient(&rs.device, &rs.queue, &img);
                }
                self.log(format!("  Surface normals baked in {secs:.1} s ({} per face)", img.res));
                ctx.request_repaint();
            }
            NormalsPoll::Failed => {
                self.normals_job = None;
                self.log("⚠ The normals bake stopped (its thread ended). Lighting stays flat.");
            }
        }
    }

    fn poll_clouds(&mut self, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
        if let Some(image) = self.clouds.poll(self.world.as_ref(), self.layers.when)
            && let Some(r) = self.renderer.as_mut()
        {
            r.set_clouds(&rs.device, &rs.queue, &image);
            ctx.request_repaint();
        }
        if self.clouds.busy() {
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
        // They were drifting in the last picture. 30 pictures a second are enough for clouds.
        if self.style.drift.is_some() && self.clouds.held.is_none() {
            ctx.request_repaint_after(std::time::Duration::from_millis(33));
        }
    }

    /// The layer's picture. If the people changed, call `ui::people::rebuild` first.
    fn bake_layer(&mut self, rs: &egui_wgpu::RenderState) {
        let (Some(world), Some(eq), Some(r)) = (self.world.as_ref(), self.equirect.as_ref(), self.renderer.as_mut()) else {
            return;
        };
        let t0 = web_time::Instant::now();
        // Areas have sharp borders, so they need a finer picture.
        let (w, h) = RIVER_FIELD_SIZE;
        let image = match rg_pipeline::layers::bake_areas(self.people.drawn.as_ref(), self.layer, w, h) {
            Some(rgba) => LayerImage { width: w, height: h, rgba },
            None => LayerImage { width: eq.width, height: eq.height, rgba: eq.bake(world, self.layer) },
        };
        r.set_layer(&rs.device, &rs.queue, &image);
        let over: Vec<(LayerImage, rg_render::OverlayKind)> = self
            .layers
            .over
            .iter()
            .filter(|o| !o.layer.is_people() || self.people.drawn.is_some())
            .map(|o| {
                let image = match rg_pipeline::layers::bake_areas(self.people.drawn.as_ref(), o.layer, w, h) {
                    Some(rgba) => LayerImage { width: w, height: h, rgba },
                    None => LayerImage { width: eq.width, height: eq.height, rgba: eq.bake(world, o.layer) },
                };
                (image, crate::ui::layers::kind(o.layer))
            })
            .collect();
        let over: Vec<rg_render::Overlay> = over.iter().map(|(image, kind)| rg_render::Overlay { image, kind: *kind }).collect();
        r.set_overlays(&rs.device, &rs.queue, &over);
        let look = match self.layer {
            l if l.is_people() => LayerLook::Areas { sea: rg_pipeline::layers::PEOPLE_SEA, lake: rg_pipeline::layers::lake_color(l) },
            Layer::Koppen | Layer::Satellite => {
                // It takes as long as all the rest, and is the same on both layers.
                if !self.has_climate {
                    let c = &world.climate;
                    let image = ClimateImage {
                        width: c.width,
                        height: c.height,
                        data: rg_pipeline::layers::climate_images(world),
                        rule: rg_pipeline::layers::CLIMATE_RULE,
                        colours: rg_pipeline::layers::koppen_colours(),
                        ground: rg_pipeline::layers::ground_colours(),
                    };
                    r.set_climate(&rs.device, &rs.queue, &image);
                    self.has_climate = true;
                }
                if self.layer == Layer::Koppen { LayerLook::ClimateZones } else { LayerLook::Satellite { lake: rg_pipeline::layers::lake_color(Layer::Satellite) } }
            }
            _ => self.map_look.as_ref().map_or(LayerLook::Picture, |l| LayerLook::Drawn(Box::new(crate::drawn_view::for_renderer(l)))),
        };
        r.set_look(look);
        self.paint_close_ups(rs);
        self.paint_waters(rs);
        self.stats.bake_ms = t0.elapsed().as_secs_f64() * 1000.0;
        // Data layers read better without strong relief shading or glare.
        self.style.relief_shading = match self.layer {
            Layer::Satellite | Layer::Elevation => 1.0,
            _ => 0.35,
        };
        self.style.ocean_specular = self.layer == Layer::Satellite;
        self.style.river_rgb = rg_pipeline::layers::river_color(self.layer);
        if let Some(l) = &self.map_look {
            self.style.relief_shading = l.shading as f32;
            self.style.river_rgb = l.river.color;
        }
    }

    /// The colours of the layer for the close-ups.
    fn paint_close_ups(&mut self, rs: &egui_wgpu::RenderState) {
        let (Some(world), Some(r)) = (self.world.as_ref(), self.renderer.as_mut()) else { return };
        for (k, c) in world.close_ups.iter().enumerate() {
            let colours = match &self.map_look {
                Some(l) => Arc::new(rg_render::CloseUpColours::new(&crate::drawn_view::colours_of(c, l))),
                None => self.close_ups.colours(world, c, self.layer, self.people.drawn.as_ref()),
            };
            r.set_close_up_colours(&rs.queue, k, &colours);
        }
    }

    /// The planet's rivers and fjords, in the colours of the layer.
    fn paint_waters(&mut self, rs: &egui_wgpu::RenderState) {
        let (Some(world), Some(r)) = (self.world.as_ref(), self.renderer.as_mut()) else { return };
        // Rivers: their own distance-field texture, finer than the layer (s08b).
        let rivers = match &world.hydrology {
            Some(_) if rg_pipeline::layers::layer_has_rivers(self.layer) => self.river_field.as_ref(),
            _ => None,
        };
        let none = rg_render::RiverImage { width: 1, height: 1, field: vec![255] };
        r.set_rivers(&rs.device, &rs.queue, rivers.unwrap_or(&none));
        // Fjords have the colour of the sea at their mouth, so they follow the layer.
        if let Some(terrain) = &self.terrain {
            // None on layers without water.
            let colours = rg_pipeline::fjords::colours(world, self.layer, &self.fjords).unwrap_or_default();
            let ribbon = |((_, line), rgb): (&(_, Vec<rg_pipeline::fjords::FjordPoint>), _)| -> Vec<rg_render::RiverPoint> {
                line.iter().map(|p| rg_render::RiverPoint { dir: p.dir, height_m: p.height_m as f32, bonus: 0.0, water: Some(rg_render::WideWater { half_m: p.half_m as f32, rgb, fades: p.fades }), close: None }).collect()
            };
            r.set_fjords(&rs.device, &self.fjords.iter().zip(colours).map(ribbon).collect::<Vec<_>>(), terrain.radius_m);
        }
    }

    /// Render the planet into its offscreen texture at `size_px` and return the egui id.
    pub fn planet_texture(&mut self, rs: &egui_wgpu::RenderState, size_px: [u32; 2]) -> Option<egui::TextureId> {
        let now = now_s();
        // `RG_PX=2560x1600`: as many pixels as another screen has, for measuring.
        #[cfg(not(target_arch = "wasm32"))]
        let size_px = std::env::var("RG_PX").ok().and_then(|v| v.split_once('x').and_then(|(a, b)| Some([a.parse().ok()?, b.parse().ok()?]))).unwrap_or(size_px);
        self.stats.frame_time = self.gpu_time();
        // A card that doesn't tell: long gaps between frames that the processor didn't fill were its own.
        let guess = || self.stats.gap_ms().filter(|gap| *gap > 25.0 && self.stats.cpu_avg_ms() < 0.5 * gap).map(|gap| (gap, self.stats.drawn_share));
        let took = self.stats.frame_time.map(|t| (t.total(), t.size[0] as f32 / size_px[0].max(1) as f32)).or_else(guess);
        let share = self.sharpness.now(now, took);
        self.style.px_per_point = size_px[1] as f32 * share / self.view_rect.height().max(1.0);
        let size_px = size_px.map(|n| ((n as f32 * share).round() as u32).max(1));
        (self.stats.drawn_px, self.stats.drawn_share) = (size_px, share);
        self.view_aspect = size_px[0].max(1) as f64 / size_px[1].max(1) as f64;
        let radius = self.camera.radius_m;
        let shows_floor = matches!(self.layer, Layer::Satellite | Layer::Elevation);
        // Those without people have no areas to show (`bake_layer`).
        let shown = self.layers.over.iter().filter(|o| !o.layer.is_people() || self.people.drawn.is_some());
        self.style.overlays = Default::default();
        self.style.overlays.iter_mut().zip(shown).for_each(|(s, o)| *s = o.strength);
        // Over the planet as a photo; over a map of something they would be in the way.
        self.style.clouds = if self.layer == Layer::Satellite && self.clouds.ready() { 1.0 } else { 0.0 };
        self.style.drift = self.clouds.drift(now_s()).filter(|_| self.style.clouds > 0.0);
        self.style.sea_floor = if shows_floor { self.display.sea_floor } else { 0.0 };
        let mut exag = self.display.effective_exaggeration(self.camera.distance_m, radius);
        if self.style.clouds > 0.0 {
            // Higher mountains would stand out through the clouds.
            exag = exag.min(CLOUDY_EXAGGERATION);
        }
        if self.map_look.is_some() {
            exag = 1.0; // Paper is flat.
        }
        self.stats.exaggeration = exag;
        let ground_at = |t: &TerrainSampler, dir: glam::DVec3| t.macro_height(dir).max(0.0) * exag;
        // Orbit a point on the ground: track the displayed height under the target
        // (smoothed, so panning over ridges doesn't jolt the view).
        if let Some(t) = self.terrain.as_ref() {
            let target_dir = rg_render::earth_camera::dir(self.camera.lat, self.camera.lon);
            // As coarse as it looks from here, or every ridge of a close-up would lift the view.
            let h = t.height_at(target_dir, self.camera.distance_m / 50.0).max(0.0) * exag;
            let k = if self.camera.target_height_m == 0.0 { 1.0 } else { 0.25 };
            self.camera.target_height_m += (h - self.camera.target_height_m) * k;
            self.settling = (h - self.camera.target_height_m).abs() > 0.5;
        }
        // Keep the eye above the displayed terrain (checked under the eye; good enough
        // for M1a, which has no flight-through).
        let eye = self.camera.eye();
        let ground = self.terrain.as_ref().map(|t| ground_at(t, eye.normalize())).unwrap_or(0.0);
        let min_clear = 20.0;
        let clearance = eye.length() - radius - ground;
        if clearance < min_clear {
            self.camera.distance_m += min_clear - clearance;
        }
        let clearance = (self.camera.eye().length() - radius - ground).max(1.0);
        // How near the eye may come to its target (tilt doesn't change it).
        if self.surface_texel_m > 0.0 {
            let points = self.view_rect.height() as f64;
            let target = rg_render::earth_camera::dir(self.camera.lat, self.camera.lon);
            let texel_m = self.world.as_ref().map_or(self.surface_texel_m, |w| crate::close_ups::texel_m(w, target, self.surface_texel_m));
            let detail_comes = self.world.as_ref().is_some_and(|w| self.close_ups.detail.comes_to(w));
            let floor_m = zoom_floor_m(texel_m, points, self.display.max_px_per_texel, detail_comes) / (2.0 * (0.5 * self.camera.fov_y).tan());
            // Among houses and trees there is something to see nearer still.
            let on_foot = self.scenery.on && self.view == ViewMode::Globe && self.world.as_ref().is_some_and(|w| crate::scenery::fine_at(w, target));
            let floor_m = if on_foot { floor_m.min(crate::scenery::FLOOR_M) } else { floor_m };
            if on_foot && let Some((distance_m, tilt)) = self.scenery.down.take() {
                (self.camera.distance_m, self.camera.tilt) = (distance_m, tilt);
                self.settling = true;
            }
            // It can jump up when a close-up is removed: then the view backs off over a few frames.
            let rising = self.zoom_floor_m > 0.0 && floor_m > 1.2 * self.zoom_floor_m;
            self.zoom_floor_m = if rising { 1.2 * self.zoom_floor_m } else { floor_m };
            self.settling |= rising;
            if self.camera.distance_m < self.zoom_floor_m {
                self.camera.distance_m = self.zoom_floor_m;
                self.camera.tilt = self.camera.tilt.min(self.camera.max_tilt());
            }
        }
        self.map.fit(self.view_aspect);
        let r = self.renderer.as_mut()?;
        let recreated = r.resize(&rs.device, size_px);
        if self.view == ViewMode::Globe {
            let aspect = size_px[0] as f64 / size_px[1].max(1) as f64;
            let sel = r.tiles.select(&SelectView {
                eye: self.camera.eye(),
                view_proj: self.camera.view_proj_f64(aspect, clearance),
                radius_m: radius,
                exaggeration: exag,
                viewport_h_px: size_px[1] as f64,
                fov_y: self.camera.fov_y,
                tau_px: 3.0,
                max_cell_px: r.max_cell_px,
                max_level: self.feeder.max_level(),
                planet_cell_m: rg_terrain::tile::cell_size_m(self.max_tile_level, radius),
                now_s: now,
            });
            // While a new world is generating, the old one's tiles wait (CPU for generation).
            let generating = self.gen_job.is_some();
            if !generating {
                self.feeder.update(&sel.wanted, &mut r.tiles, &rs.device, now);
            }
            self.stats.tiles_drawn = sel.drawn;
            self.stats.tiles_resident = r.tiles.len();
            self.stats.tiles_in_flight = self.feeder.in_flight();
            // While stopped, wanted tiles never arrive: repainting for them would keep a
            // 60 fps loop running, so only morph-ins of resident tiles count then.
            let loading =
                !generating && !self.feeder.paused() && (!sel.wanted.is_empty() || self.feeder.in_flight() > 0);
            self.streaming = sel.animating || loading;
            #[cfg(not(target_arch = "wasm32"))]
            if std::env::var_os("RG_LOG_TILES").is_some() && self.stats.log_due(now) {
                eprintln!(
                    "[tiles] drawn {} cached {} wanted {} in-flight {} alt {:.0} m exag {:.2} gen {}",
                    sel.drawn,
                    r.tiles.len(),
                    sel.wanted.len(),
                    self.feeder.in_flight(),
                    self.camera.altitude_m(),
                    exag,
                    self.feeder.last_generated
                );
            }
        } else {
            self.streaming = false;
        }
        let cam = (self.view == ViewMode::Globe).then_some(&self.camera);
        self.scenery.follow(self.world.as_ref(), self.terrain.as_ref(), cam, self.view_aspect, &rs.device, &mut r.scenery);
        self.streaming |= self.scenery.busy();
        if let (Some(world), Some((id, share))) = (&self.world, self.close_ups.detail.fading(now)) {
            if let Some(k) = world.close_ups.iter().position(|c| c.id == id) {
                r.fade_close_up(&rs.queue, k, share);
            }
            self.settling = true; // the next frame
        }
        self.drawn_with = (clearance, exag);
        let mut style = self.style;
        if !self.display.light {
            style.relief_shading = 0.0;
        }
        r.render(&rs.device, &rs.queue, self.view, &self.camera, clearance, exag, &self.map, &style);
        #[cfg(not(target_arch = "wasm32"))]
        if self.measure_first && self.measured.is_none() && self.world.is_some() && self.gen_job.is_none() && !self.close_ups.busy() && self.normals_job.is_none() && !self.clouds.busy() && !self.streaming {
            self.pending.push(Command::MeasureDrawing);
        }
        let r = self.renderer.as_mut()?;
        #[cfg(not(target_arch = "wasm32"))]
        if let Some((path, wait)) = self.pending_shot.clone() {
            let asked = std::env::var_os("RG_QUIT").is_none() || self.document.asks();
            let settled = asked && self.world.is_some() && self.gen_job.is_none() && !self.close_ups.busy() && self.normals_job.is_none() && !self.clouds.busy() && !self.streaming;
            // Borders and names are drawn over the planet by egui, so they are only in a picture
            // of the window.
            let people = self.people.shown && self.world.as_ref().is_some_and(|w| w.alive.is_some());
            if (!wait || settled) && (self.shot_ui || people) {
                self.pending_shot = None;
                self.bare_view = !self.shot_ui;
                self.ui_shot_due = Some((path, if self.shot_ui { ShotPart::Window } else { ShotPart::View }));
            } else if !wait || settled {
                self.pending_shot = None;
                let msg = match r.read_output(&rs.device, &rs.queue) {
                    Some((w, h, rgba)) => match crate::files::write_png_rgba(&path, w, h, &rgba) {
                        Ok(()) => format!("Screenshot saved: {}", path.display()),
                        Err(e) => format!("⚠ screenshot: {e}"),
                    },
                    None => "⚠ screenshot: nothing rendered yet".into(),
                };
                eprintln!("{msg}");
                // (`self.log` would borrow all of self while `r` holds the renderer.)
                self.console.log(now_s(), msg);
                self.close_requested = self.exit_after_shot;
            }
        }
        let view = r.output_view()?;
        let mut egui_r = rs.renderer.write();
        match self.texture_id {
            Some(id) if recreated => {
                egui_r.update_egui_texture_from_wgpu_texture(&rs.device, view, wgpu::FilterMode::Linear, id)
            }
            Some(_) => {}
            None => self.texture_id = Some(egui_r.register_native_texture(&rs.device, view, wgpu::FilterMode::Linear)),
        }
        self.texture_id
    }

    /// The planet view's size on the graphics card.
    pub fn drawn_px(&self) -> Option<[u32; 2]> {
        self.renderer.as_ref()?.size()
    }

    /// What the graphics card's clock says of it, if it has one.
    pub(crate) fn gpu_time(&mut self) -> Option<rg_render::timer::FrameTime> {
        self.renderer.as_mut()?.frame_time()
    }

    /// Once more what was drawn last, perhaps in another way.
    pub(crate) fn draw_planet(&mut self, rs: &egui_wgpu::RenderState, view: ViewMode, style: &RenderStyle) {
        let (clearance, exag) = self.drawn_with;
        if let Some(r) = self.renderer.as_mut() {
            r.redraw();
            r.render(&rs.device, &rs.queue, view, &self.camera, clearance, exag, &self.map, style);
        }
    }

    pub(crate) fn show_layer_now(&mut self, rs: &egui_wgpu::RenderState, layer: Layer) {
        self.layer = layer;
        self.map_look = None;
        self.bake_layer(rs);
    }

    /// Describe the point under the cursor (lat/lon radians).
    pub fn describe(&self, lat: f64, lon: f64) -> Option<String> {
        let w = self.world.as_ref()?;
        let d = rg_pipeline::layers::dir(lat, lon);
        let h = self.terrain.as_ref()?.macro_height(d) as f32;
        let s = rg_pipeline::layers::ClimateSample::at(w, lat, lon, h);
        let ns = if lat >= 0.0 { 'N' } else { 'S' };
        let ew = if lon >= 0.0 { 'E' } else { 'W' };
        let mut out = format!(
            "{:.2}°{ns} {:.2}°{ew} · {} {:.0} m",
            lat.to_degrees().abs(),
            lon.to_degrees().abs(),
            if h >= 0.0 { "elev" } else { "depth" },
            h.abs()
        );
        let mean_t = s.t.iter().sum::<f32>() / 12.0;
        let p: f32 = s.p.iter().sum();
        out += &format!(" · {mean_t:.1} °C · {p:.0} mm/yr");
        if h >= 0.0 {
            out += &format!(" · {}", s.koppen(lat).code());
        }
        if let Some(who) = crate::ui::people::describe(self, d) {
            out += &format!(" · {who}");
        }
        Some(out)
    }
}

impl eframe::App for RealmApp {
    fn ui(&mut self, ui: &mut egui::Ui, frame: &mut eframe::Frame) {
        let frame_t0 = now_s();
        self.stats.frame_started(frame_t0);
        crate::my_fonts::frame_starts();
        let Some(rs) = frame.wgpu_render_state().cloned() else {
            ui.label("RealmGenesis needs a GPU (wgpu) renderer.");
            return;
        };
        self.poll_generation(&rs, ui.ctx());
        self.poll_export(ui.ctx());
        crate::my_looks::poll(self, ui.ctx());
        crate::finished_maps::poll(self, ui.ctx());
        self.poll_people(&rs, ui.ctx());
        crate::close_ups::poll(self, &rs, ui.ctx());
        crate::detail::follow(self, ui.ctx());
        if self.world.is_some() && let Some(window) = self.close_ups.at_start.take() {
            self.push(Command::MakeCloseUp(window));
        }
        #[cfg(not(target_arch = "wasm32"))]
        self.poll_normals(&rs, ui.ctx());
        self.poll_clouds(&rs, ui.ctx());
        self.typhoons.poll(self.world.as_ref());
        if self.typhoons.busy() {
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(100));
        }
        // Deferred (slow) commands queued last frame run now, after their busy message
        // has been painted once.
        let deferred = std::mem::take(&mut self.deferred);
        let had_deferred = !deferred.is_empty();
        for c in deferred {
            self.run_deferred(c, &rs);
        }
        if had_deferred {
            self.busy = None;
        }
        for c in std::mem::take(&mut self.pending) {
            self.apply(c, &rs);
        }
        if !self.deferred.is_empty() {
            ui.ctx().request_repaint();
        }
        self.turn_view(ui.ctx());
        // Presentation light: the cartographic convention, from the north-west of the point
        // the camera orbits, 40° above the horizon. Tied to the ground, not the camera, so
        // turning the view doesn't relight the relief (Matt, s03: the old camera-relative,
        // mostly overhead light shifted as he rotated and flattened the contrast). Real
        // seasonal sun comes with climate.
        let (up, east, north) = self.camera.frame();
        let north_west = (north - east).normalize();
        let elevation = 40f64.to_radians();
        self.style.sun_dir = up * elevation.sin() + north_west * elevation.cos();
        // Coast edits made this frame (panel or viewport) become one undo entry per gesture.
        let before = crate::history::Snapshot::of(&self.params, &self.coasts.file_name);
        ui::draw(self, ui, &rs);
        #[cfg(not(target_arch = "wasm32"))]
        if !self.close_requested {
            crate::documents::ask(self, ui.ctx(), &rs);
            crate::autosave::poll(self, ui.ctx());
        }
        #[cfg(not(target_arch = "wasm32"))]
        if self.quit_first && self.world.is_some() && self.gen_job.is_none() && !self.close_ups.busy() && self.pending.is_empty() {
            self.quit_first = false;
            eprintln!("Quitting…");
            #[cfg(target_os = "macos")]
            crate::mac::quit();
            #[cfg(not(target_os = "macos"))]
            ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
        }
        let pointer_down = ui.input(|i| i.pointer.any_down());
        if !self.pending.is_empty() {
            ui.ctx().request_repaint(); // commands run at the start of a frame
        }
        self.coasts.history.track(&before, &self.params, pointer_down);
        let typing = ui.ctx().memory(|m| m.focused().is_some());
        crate::climate_job::follow(self, &rs, ui.ctx(), !pointer_down && !typing);
        crate::land_shape::follow(self, ui.ctx(), !pointer_down && !typing);
        self.people_history.see_coast_edit(self.coasts.history.undo_at());
        #[cfg(not(target_arch = "wasm32"))]
        if let Some((path, part)) = self.ui_shot_due.take() {
            let (done, ctx) = (self.ui_shot_done.clone(), ui.ctx().clone());
            let view = self.view_rect;
            self.log(format!("Screenshot: {}", path.display()));
            ui.ctx().send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::ScreenshotCallback::new(move |img| {
                let img = match part {
                    ShotPart::Window => (*img).clone(),
                    ShotPart::View => img.region(&view, Some(ctx.pixels_per_point())),
                };
                let [w, h] = img.size;
                match crate::files::write_png_rgba(&path, w as u32, h as u32, img.as_raw()) {
                    Ok(()) => eprintln!("Screenshot saved: {}", path.display()),
                    Err(e) => eprintln!("⚠ screenshot: {e}"),
                }
                done.store(true, std::sync::atomic::Ordering::Relaxed);
                ctx.request_repaint();
            })));
            self.ui_shot_waits = true;
        }
        // The picture comes with the frames drawn after it, and nothing is drawn while another
        // window covers this one: ask the GPU for it.
        if self.ui_shot_waits {
            let _ = rs.device.poll(eframe::wgpu::PollType::Poll);
            ui.ctx().request_repaint();
        }
        if self.ui_shot_done.swap(false, std::sync::atomic::Ordering::Relaxed) {
            self.ui_shot_waits = false;
            self.bare_view = false;
            ui.ctx().request_repaint();
            self.close_requested = self.exit_after_shot;
        }
        if self.close_requested {
            ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
        }
        let end = now_s();
        self.stats.frame_finished(end, ((end - frame_t0) * 1000.0) as f32);
    }
}

/// What a screenshot of the window keeps.
#[derive(Clone, Copy, PartialEq)]
enum ShotPart {
    Window,
    /// The planet with borders and names, without panels and buttons.
    View,
}

/// People follow the climate: settle the world again, on this thread.
fn repopulate(w: &mut World) {
    w.alive = if rg_pipeline::alive::can_populate(w) { rg_pipeline::alive::populate(w, &|_| true) } else { None };
}

fn random_seed() -> u64 {
    // Time-based on purpose: this only picks a new seed. Generation itself is deterministic.
    let t = web_time::SystemTime::now().duration_since(web_time::UNIX_EPOCH).unwrap_or_default();
    (t.as_nanos() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) % 1_000_000
}

#[cfg(test)]
mod tests {
    use super::*;

    /// On a Retina screen the view once stopped at 800 km, and detail comes from 700 km on.
    #[test]
    fn the_view_gets_near_enough_for_detail() {
        for texel_m in [7_800.0, 15_600.0, 31_000.0] {
            for points in [500.0, 834.0, 1_400.0, 2_100.0] {
                assert!(zoom_floor_m(texel_m, points, 32.0, true) <= 250_000.0, "{texel_m} m on {points} points");
            }
        }
        assert_eq!(zoom_floor_m(290.0, 1_000.0, 32.0, true), zoom_floor_m(290.0, 1_000.0, 32.0, false), "detail that is there may be seen as near as before");
    }
}
