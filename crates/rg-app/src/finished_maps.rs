//! Finished maps (`docs/design/map-looks.md`): drawn on a thread of their own and shown in place of
//! the planet; written only when the user likes them. Native only (the module compiles everywhere).

use crate::app::RealmApp;
use rg_geo::{MapProjection, ProjectionKind};
use rg_pipeline::grid::{Cells, Grid};
use rg_pipeline::looks::{self, Extent, Look, MapPlan, Paper};
use std::path::Path;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

/// Pixels along the longer side of the map as it is shown.
const SHOWN: u32 = 2600;

/// What the next map will be.
pub struct Wishes {
    /// Empty: a title that fits.
    pub title: String,
    /// Place in `Look::built_in()`.
    pub look: usize,
    pub whole_world: bool,
    /// How the whole world is flattened.
    pub kind: ProjectionKind,
    /// The place in the middle of the view goes into the middle of the map.
    pub centred: bool,
    pub paper: Paper,
    pub upright: bool,
    pub compass: bool,
    pub scale: bool,
    pub legend: bool,
    pub grid: Option<Cells>,
    /// None: a size that fits the map.
    pub cell_km: Option<f64>,
    pub numbers: bool,
}

/// Cells of a grid from side to side.
pub const MOST_ACROSS: f64 = 150.0;

pub const SCREEN: Paper = Paper::Pixels { width: 3840, height: 2160 };

impl Default for Wishes {
    fn default() -> Self {
        Self { title: String::new(), look: 0, whole_world: false, kind: ProjectionKind::WinkelTripel, centred: false, paper: Paper::A3, upright: false, compass: true, scale: true, legend: true, grid: None, cell_km: None, numbers: true }
    }
}

/// A map that is drawn.
pub struct Drawn {
    pub plan: MapPlan,
    pub svg: Arc<str>,
    pub picture: egui::TextureHandle,
    /// The part of the sheet that is shown.
    pub seen: egui::Rect,
}

impl Drawn {
    /// Along the longer side: 300 to the inch on paper, 4K for the screen.
    pub fn pixels(&self) -> u32 {
        (self.plan.paper.size(self.plan.upright).max_element() * self.plan.paper.pixels_per_point(300.0)).round() as u32
    }

    /// A name for its folder in `dir` that isn't taken: somebody may have worked on the last one.
    pub fn free_name(&self, dir: &Path) -> String {
        let clean: String = format!("{} - {}", self.plan.title, self.plan.look.name).chars().map(|c| if c.is_alphanumeric() || " -'".contains(c) { c } else { '_' }).collect();
        let name = clean.trim();
        let mut free = name.to_owned();
        let mut n = 2;
        while dir.join(&free).exists() {
            free = format!("{name} {n}");
            n += 1;
        }
        free
    }
}

type Job = Receiver<Result<(MapPlan, String, egui::ColorImage), String>>;

#[derive(Default)]
pub struct FinishedMaps {
    pub wishes: Wishes,
    pub drawn: Option<Drawn>,
    job: Option<Job>,
}

impl FinishedMaps {
    pub fn drawing(&self) -> bool {
        self.job.is_some()
    }

    /// Back to the planet. A map that is being drawn is dropped when it is ready.
    pub fn close(&mut self) {
        (self.drawn, self.job) = (None, None);
    }
}

/// How a map of the whole world is flattened now. Maps of one side of the planet always show the
/// side that is in view; on the others only the longitude moves, so that the equator stays level.
pub fn projection(app: &RealmApp) -> MapProjection {
    let w = &app.finished_maps.wishes;
    let [lat, lon] = app.looking_at();
    let middle_deg = if one_side(w.kind) { [lat, lon] } else { [0.0, if w.centred { lon } else { 0.0 }] };
    MapProjection { kind: w.kind, middle_deg, turn_deg: 0.0 }
}

/// Made for one side of the planet, or a part of it.
pub fn one_side(kind: ProjectionKind) -> bool {
    matches!(kind, ProjectionKind::Orthographic | ProjectionKind::AzimuthalEqualArea | ProjectionKind::ConformalConic)
}

/// The map as it is asked for now. `None`: the view shows too much for one flat map.
pub fn plan(app: &RealmApp) -> Option<MapPlan> {
    let w = &app.finished_maps.wishes;
    let look = Look::built_in().into_iter().nth(w.look)?;
    let extent = if w.whole_world {
        Extent::World
    } else {
        let view = app.shown_region()?;
        // As much as the view shows, both ways.
        let page = w.paper.size(w.upright);
        Extent::Region { middle_deg: view.centre_deg, width_km: view.size_km[0].max(view.size_km[1] * page.x / page.y) }
    };
    let title = match w.title.trim() {
        "" if w.whole_world => "The World",
        "" => "The Known Lands",
        t => t,
    };
    let mut plan = MapPlan::new(title, extent, look);
    (plan.paper, plan.upright, plan.compass, plan.scale, plan.legend) = (w.paper, w.upright, w.compass, w.scale, w.legend);
    match extent {
        Extent::World => plan.projection = projection(app),
        Extent::Region { width_km, .. } => {
            plan.grid = w.grid.map(|cells| {
                let fits = Grid::fitting(cells, width_km);
                // Cells that are far too small for this map would only be a gray veil.
                let size_km = w.cell_km.filter(|s| width_km / s <= MOST_ACROSS).unwrap_or(fits.size_km);
                Grid { size_km, numbers: w.numbers, ..fits }
            });
        }
    }
    Some(plan)
}

/// Start drawing.
pub fn draw(app: &mut RealmApp) -> Result<String, String> {
    if app.finished_maps.drawing() {
        return Err("the last map is still being drawn".into());
    }
    let world = app.world.clone().ok_or("there is no world yet")?;
    let plan = plan(app).ok_or("zoom in first: the view shows too much for one flat map")?;
    let (tx, rx) = channel();
    let work = move || {
        let svg = looks::svg(&world, &plan)?;
        let mut png = Vec::new();
        looks::png(&svg, SHOWN, &mut png)?;
        let picture = crate::ui::widgets::decode_png(&png).ok_or("the picture of the map is broken")?;
        Ok((plan, svg, picture))
    };
    let thread = std::thread::Builder::new().name("finished-map".into());
    thread.spawn(move || drop(tx.send(work()))).map_err(|e| e.to_string())?;
    app.finished_maps.job = Some(rx);
    Ok("Drawing the map, about 10 seconds".into())
}

/// Show the map once it is ready.
pub fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    let Some(job) = &app.finished_maps.job else { return };
    let result = match job.try_recv() {
        Ok(r) => r,
        Err(TryRecvError::Empty) => return ctx.request_repaint_after(std::time::Duration::from_millis(100)),
        Err(TryRecvError::Disconnected) => Err("drawing the map stopped. That is a bug".into()),
    };
    app.finished_maps.job = None;
    let told = result.map(|(plan, svg, picture)| {
        let options = egui::TextureOptions { mipmap_mode: Some(egui::TextureFilter::Linear), ..egui::TextureOptions::LINEAR };
        // The same part of the sheet as before, if the sheet has the same shape.
        let seen = app.finished_maps.drawn.take().filter(|d| d.picture.size() == picture.size).map_or(egui::Rect::ZERO, |d| d.seen);
        let picture = ctx.load_texture("finished map", picture, options);
        app.finished_maps.drawn = Some(Drawn { plan, svg: svg.into(), picture, seen });
        "The map is drawn. It isn't saved yet.".into()
    });
    app.tell(told);
}
