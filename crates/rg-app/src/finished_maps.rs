//! Finished maps (`docs/design/map-looks.md`): drawn on a thread of their own and shown in place of
//! the planet; written only when the user likes them. Native only (the module compiles everywhere).

use crate::app::RealmApp;
use rg_geo::{MapProjection, ProjectionKind};
use rg_pipeline::grid::{Cells, Grid};
use rg_pipeline::looks::by_hand::{Change, Name, NameId};
use rg_pipeline::looks::{self, ByHand, Extent, Look, MapPlan, Paper, Sheet};
use rg_pipeline::World;
use std::path::Path;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

/// Pixels along the longer side of the map as it is shown.
const SHOWN: u32 = 2600;

/// What the next map shows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shows {
    View,
    World,
    /// The place of a kept map, wherever the user looks.
    Place { middle_deg: [f64; 2], width_km: f64 },
}

/// What the next map will be.
pub struct Wishes {
    /// Empty: a title that fits.
    pub title: String,
    /// Place in `Look::built_in()`.
    pub look: usize,
    pub shows: Shows,
    /// How the whole world is flattened.
    pub kind: ProjectionKind,
    /// The place in the middle of the view goes into the middle of the map.
    pub centred: bool,
    /// The middle of a kept map of the whole world. `None`: from the view.
    pub middle_deg: Option<[f64; 2]>,
    pub paper: Paper,
    pub upright: bool,
    pub compass: bool,
    pub scale: bool,
    pub legend: bool,
    pub grid: Option<Cells>,
    /// None: a size that fits the map.
    pub cell_km: Option<f64>,
    pub numbers: bool,
    /// Names that the user moved, and own words.
    pub names: ByHand,
}

/// Cells of a grid from side to side.
pub const MOST_ACROSS: f64 = 150.0;

pub const SCREEN: Paper = Paper::Pixels { width: 3840, height: 2160 };

impl Default for Wishes {
    fn default() -> Self {
        Self { title: String::new(), look: 0, shows: Shows::View, kind: ProjectionKind::WinkelTripel, centred: false, middle_deg: None, paper: Paper::A3, upright: false, compass: true, scale: true, legend: true, grid: None, cell_km: None, numbers: true, names: ByHand::default() }
    }
}

/// A map that is drawn.
pub struct Drawn {
    pub plan: MapPlan,
    pub sheet: Arc<Sheet>,
    /// Without the names: those lie on it one by one, so that they can be moved.
    pub picture: egui::TextureHandle,
    pub names: Vec<(Name, egui::TextureHandle)>,
    /// The part of the sheet that is shown.
    pub seen: egui::Rect,
}

impl Drawn {
    /// Pixels of `picture` for a point of the page.
    fn scale(&self) -> f64 {
        self.picture.size_vec2().max_elem() as f64 / self.sheet.page.size.max_element()
    }

    /// Show a name as `by_hand` has it now.
    fn show_again(&mut self, id: NameId, by_hand: &ByHand, ctx: &egui::Context) {
        let at = self.names.iter().position(|n| n.0.id == id);
        let new = self.sheet.name_of(id, by_hand).and_then(|n| {
            let picture = picture_of(&n, self.scale()).ok()?;
            Some((n, ctx.load_texture("name on the map", picture, egui::TextureOptions::LINEAR)))
        });
        match (at, new) {
            (Some(k), Some(new)) => self.names[k] = new,
            (Some(k), None) => drop(self.names.remove(k)),
            (None, Some(new)) => self.names.push(new),
            (None, None) => {}
        }
    }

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

fn picture_of(name: &Name, scale: f64) -> Result<egui::ColorImage, String> {
    let p = name.picture(scale)?;
    let width = p.width as usize;
    Ok(egui::ColorImage::from_rgba_unmultiplied([width, p.pixels.len() / 4 / width], &p.pixels))
}

struct Done {
    plan: MapPlan,
    sheet: Sheet,
    picture: egui::ColorImage,
    names: Vec<(Name, egui::ColorImage)>,
}

type Job = Receiver<Result<Done, String>>;

#[derive(Default)]
pub struct FinishedMaps {
    pub wishes: Wishes,
    pub drawn: Option<Drawn>,
    job: Option<Job>,
    /// The name whose card is open.
    pub chosen: Option<NameId>,
    /// The name under the pointer. While a button is down it stays the one that was pressed.
    pub under: Option<NameId>,
    /// The name in the hand, and how far it was moved, in points of the page.
    pub held: Option<(NameId, glam::DVec2)>,
    /// Own words were just made: all of them are selected, ready to be typed over.
    pub new_words: bool,
    /// `wishes.names` after the last finished change, and before each of them.
    settled: ByHand,
    undo: Vec<ByHand>,
    redo: Vec<ByHand>,
    /// When a name was last changed, seconds.
    changed_at: f64,
    /// The kept map (`my_maps.rs`) that is worked on.
    pub kept: Option<u32>,
    /// Something was finished that a kept map should have.
    pub(crate) to_keep: bool,
    /// A map that was just taken off the list.
    pub removed: Option<looks::KeptMap>,
    /// The world changed under the map.
    stale: bool,
    /// Drawing these names failed: not again until they change.
    gave_up: bool,
}

impl FinishedMaps {
    pub fn drawing(&self) -> bool {
        self.job.is_some()
    }

    /// Back to the planet. A map that is being drawn is dropped when it is ready.
    pub fn close(&mut self) {
        (self.drawn, self.job, self.chosen, self.held) = (None, None, None, None);
    }

    /// Whether names were changed that the drawn map doesn't have yet.
    pub fn changed(&self) -> bool {
        self.drawn.as_ref().is_some_and(|d| d.plan.names != self.wishes.names)
    }

    /// Give a name a new place, shape or size. `done`: this is one step to undo.
    pub fn change(&mut self, id: NameId, change: Change, done: bool, ctx: &egui::Context) {
        self.wishes.names.set(id, change);
        self.follow(&[id], done, ctx);
    }

    /// Own words, in the middle of what is seen of the map.
    pub fn write(&mut self, ctx: &egui::Context) -> Result<(), String> {
        let d = self.drawn.as_ref().ok_or("draw the map first")?;
        let page = d.sheet.page.size;
        let middle = d.seen.center();
        let at = if d.seen.is_positive() { glam::DVec2::new(middle.x as f64, middle.y as f64) / d.scale() } else { page * 0.5 };
        let at = d.sheet.degrees(at).or_else(|| d.sheet.degrees(page * 0.5)).ok_or("there is no map to write on")?;
        let id = self.wishes.names.write("New words", looks::by_hand::Style::Sea, at)?;
        self.chosen = Some(id);
        self.new_words = true;
        self.follow(&[id], true, ctx);
        Ok(())
    }

    /// After `wishes.names` was changed: show it, and remember it.
    pub fn follow(&mut self, ids: &[NameId], done: bool, ctx: &egui::Context) {
        if let Some(d) = &mut self.drawn {
            ids.iter().for_each(|&id| d.show_again(id, &self.wishes.names, ctx));
        }
        self.changed_at = ctx.input(|i| i.time);
        self.gave_up = false;
        if done {
            self.finish_step();
        }
    }

    pub fn can_step(&self, back: bool) -> bool {
        !if back { &self.undo } else { &self.redo }.is_empty()
    }

    /// Undo or redo the last change of a name.
    pub fn step(&mut self, back: bool, ctx: &egui::Context) {
        self.finish_step(); // words that were being typed
        let (from, to) = if back { (&mut self.undo, &mut self.redo) } else { (&mut self.redo, &mut self.undo) };
        let Some(names) = from.pop() else { return };
        to.push(std::mem::replace(&mut self.settled, names.clone()));
        let ids = differ(&self.wishes.names, &names);
        self.wishes.names = names;
        self.follow(&ids, false, ctx);
        self.to_keep = true;
        if self.drawn.as_ref().is_none_or(|d| !d.names.iter().any(|n| Some(n.0.id) == self.chosen)) {
            self.chosen = None;
        }
    }

    /// The people changed while the map is shown or drawn: it needs drawing again.
    pub fn draw_again(&mut self) {
        self.stale = self.drawn.is_some() || self.drawing();
    }

    /// What was changed since the last finished step becomes a step to undo.
    fn finish_step(&mut self) {
        if self.settled != self.wishes.names {
            self.undo.push(std::mem::replace(&mut self.settled, self.wishes.names.clone()));
            self.redo.clear();
            self.to_keep = true;
        }
    }

    /// Names of another map: the steps back belong to the last one.
    pub(crate) fn begin_names(&mut self, names: ByHand) {
        (self.undo, self.redo) = (Vec::new(), Vec::new());
        self.settled = names.clone();
        self.wishes.names = names;
        self.chosen = None;
    }

    /// All names as the map found them, and no own words.
    pub fn forget_names(&mut self, ctx: &egui::Context) {
        let ids = differ(&self.wishes.names, &ByHand::default());
        self.wishes.names = ByHand::default();
        self.chosen = None;
        self.follow(&ids, true, ctx);
    }
}

/// The names that aren't the same in both.
fn differ(a: &ByHand, b: &ByHand) -> Vec<NameId> {
    let own = 0..a.words.len().max(b.words.len());
    let words = own.filter(|&k| a.words.get(k) != b.words.get(k)).map(|k| NameId::Own(k as u32));
    let mut out: Vec<NameId> = a.changes.iter().chain(&b.changes).map(|c| c.0).filter(|&id| a.of(id) != b.of(id)).chain(words).collect();
    out.sort();
    out.dedup();
    out
}

/// How a map of the whole world is flattened now. Maps of one side of the planet always show the
/// side that is in view; on the others only the longitude moves, so that the equator stays level.
pub fn projection(app: &RealmApp) -> MapProjection {
    let w = &app.finished_maps.wishes;
    let [lat, lon] = app.looking_at();
    let seen = if one_side(w.kind) { [lat, lon] } else { [0.0, if w.centred { lon } else { 0.0 }] };
    let middle_deg = w.middle_deg.unwrap_or(seen);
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
    let extent = match w.shows {
        Shows::World => Extent::World,
        Shows::Place { middle_deg, width_km } => Extent::Region { middle_deg, width_km },
        Shows::View => {
            let view = app.shown_region()?;
            // As much as the view shows, both ways.
            let page = w.paper.size(w.upright);
            Extent::Region { middle_deg: view.centre_deg, width_km: view.size_km[0].max(view.size_km[1] * page.x / page.y) }
        }
    };
    let title = match w.title.trim() {
        "" if w.shows == Shows::World => "The World",
        "" => "The Known Lands",
        t => t,
    };
    let mut plan = MapPlan::new(title, extent, look);
    plan.names = w.names.clone();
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
    if app.finished_maps.kept.is_some() && crate::my_maps::current(app).is_none() {
        crate::my_maps::begin_another(app); // it was a map of another world
    }
    let plan = plan(app).ok_or("zoom in first: the view shows too much for one flat map")?;
    start(app, world, plan)
}

pub(crate) fn start(app: &mut RealmApp, world: Arc<World>, plan: MapPlan) -> Result<String, String> {
    let (tx, rx) = channel();
    let work = move || {
        let sheet = looks::sheet(&world, &plan)?;
        let mut png = Vec::new();
        looks::png(&sheet.bare(), SHOWN, &mut png)?;
        let picture = crate::ui::widgets::decode_png(&png).ok_or("the picture of the map is broken")?;
        let scale = SHOWN as f64 / sheet.page.size.max_element();
        let names = sheet.names(&plan.names).into_iter().map(|n| picture_of(&n, scale).map(|p| (n, p))).collect::<Result<_, _>>()?;
        Ok(Done { plan, sheet, picture, names })
    };
    let thread = std::thread::Builder::new().name("finished-map".into());
    thread.spawn(move || drop(tx.send(work()))).map_err(|e| e.to_string())?;
    (app.finished_maps.job, app.finished_maps.stale) = (Some(rx), false);
    Ok("Drawing the map, about 10 seconds".into())
}

/// Show the map once it is ready.
pub fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    crate::my_maps::follow(app);
    // Words whose field was left by a click that closed their card.
    if app.finished_maps.held.is_none() && !ctx.egui_wants_keyboard_input() && !ctx.input(|i| i.pointer.any_down()) {
        app.finished_maps.finish_step();
    }
    let m = &app.finished_maps;
    if (m.changed() || m.stale && m.drawn.is_some()) && !m.gave_up && !m.drawing() && m.held.is_none() {
        // Mountains and woods make room for the names, once the user pauses.
        const PAUSE_S: f64 = 2.5;
        let waited = ctx.input(|i| i.time) - app.finished_maps.changed_at;
        if waited < PAUSE_S || ctx.egui_wants_keyboard_input() {
            return ctx.request_repaint_after(std::time::Duration::from_secs_f64((PAUSE_S - waited).max(0.3)));
        }
        if let (Some(world), Some(d)) = (app.world.clone(), &app.finished_maps.drawn) {
            let plan = MapPlan { names: app.finished_maps.wishes.names.clone(), ..d.plan.clone() };
            if let Err(e) = start(app, world, plan) {
                app.tell(Err(e));
            }
        }
    }
    let Some(job) = &app.finished_maps.job else { return };
    let result = match job.try_recv() {
        Ok(r) => r,
        Err(TryRecvError::Empty) => return ctx.request_repaint_after(std::time::Duration::from_millis(100)),
        Err(TryRecvError::Disconnected) => Err("drawing the map stopped. That is a bug".into()),
    };
    app.finished_maps.job = None;
    app.finished_maps.gave_up = result.is_err();
    let told = result.map(|Done { plan, sheet, picture, names }| {
        let options = egui::TextureOptions { mipmap_mode: Some(egui::TextureFilter::Linear), ..egui::TextureOptions::LINEAR };
        // The same part of the sheet as before, if the sheet has the same shape.
        let seen = app.finished_maps.drawn.take().filter(|d| d.picture.size() == picture.size).map_or(egui::Rect::ZERO, |d| d.seen);
        let picture = ctx.load_texture("finished map", picture, options);
        let names = names.into_iter().map(|(n, p)| (n, ctx.load_texture("name on the map", p, egui::TextureOptions::LINEAR))).collect();
        let mut drawn = Drawn { plan, sheet: Arc::new(sheet), picture, names, seen };
        // What was changed while it was drawn.
        let now = &app.finished_maps.wishes.names;
        differ(&drawn.plan.names, now).into_iter().for_each(|id| drawn.show_again(id, now, ctx));
        app.finished_maps.drawn = Some(drawn);
        app.finished_maps.to_keep |= app.finished_maps.kept.is_some();
        "The map is drawn. It isn't saved yet.".into()
    });
    app.tell(told);
}
