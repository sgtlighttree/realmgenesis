//! Finished maps (`docs/design/map-looks.md`): drawn on a thread of their own and shown in place of
//! the planet; written only when the user likes them. Native only (the module compiles everywhere).

use crate::app::RealmApp;
use rg_geo::{MapProjection, ProjectionKind};
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::grid::{Cells, Grid};
use rg_pipeline::looks::by_hand::{Change, Name, NameId};
use rg_pipeline::looks::{self, ByHand, Extent, Ground, Layout, Look, MapPlan, Paper, Sheet};
use rg_pipeline::World;
use std::path::Path;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

/// Pixels along the longer side of the map as it is shown.
const SHOWN: u32 = 2600;
/// The same while its look is being changed: quick, and drawn again in full after a pause.
const DRAFT: u32 = 1100;
/// In so many places each way it is asked whose land it is, for a title.
const ASKED: usize = 24;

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
    pub look: Look,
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
        Self { title: String::new(), look: Look::parchment(), shows: Shows::View, kind: ProjectionKind::WinkelTripel, centred: false, middle_deg: None, paper: Paper::A3, upright: false, compass: true, scale: true, legend: true, grid: None, cell_km: None, numbers: true, names: ByHand::default() }
    }
}

/// A map that is drawn.
pub struct Drawn {
    pub plan: MapPlan,
    pub sheet: Arc<Sheet>,
    /// To draw another look on: which world they come from, and the ground and places in it.
    parts: Option<Parts>,
    draft: bool,
    /// Without the names: those lie on it one by one, so that they can be moved.
    pub picture: egui::TextureHandle,
    pub names: Vec<(Name, egui::TextureHandle)>,
    /// The part of the sheet that is shown.
    pub seen: egui::Rect,
}

impl Drawn {
    /// How large the map is shown, whatever its picture has.
    pub fn size(&self) -> egui::Vec2 {
        shown_size(&self.sheet)
    }

    /// Units of [`Self::size`] for a point of the page.
    fn scale(&self) -> f64 {
        SHOWN as f64 / self.sheet.page.size.max_element()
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

fn shown_size(sheet: &Sheet) -> egui::Vec2 {
    let page = sheet.page.size * (SHOWN as f64 / sheet.page.size.max_element());
    egui::vec2(page.x as f32, page.y as f32)
}

/// What a second look at the same map needs. The number is the address of the world: holding the
/// world itself would keep others from changing it.
type Parts = (usize, Arc<Ground>, Arc<Layout>);

struct Done {
    plan: MapPlan,
    parts: Parts,
    draft: bool,
    quiet: bool,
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
    /// `wishes.look` in the last frame, and when it changed, seconds.
    look: Option<Look>,
    look_changed_at: f64,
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

    /// Whether names or the look were changed, and the drawn map doesn't have it yet.
    pub fn changed(&self) -> bool {
        self.drawn.as_ref().is_some_and(|d| d.plan.names != self.wishes.names) || self.look_changed()
    }

    fn look_changed(&self) -> bool {
        self.drawn.as_ref().is_some_and(|d| d.plan.look != self.wishes.look)
    }

    /// The map with this plan, with the names and the look as they are now.
    pub fn wanted(&self, plan: &MapPlan) -> MapPlan {
        MapPlan { names: self.wishes.names.clone(), look: self.wishes.look.clone(), ..plan.clone() }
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

    /// The world changed, so what is known of it no longer serves for another drawing.
    pub fn forget_ground(&mut self) {
        if let Some(d) = &mut self.drawn {
            d.parts = None;
        }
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

/// For a map that got none: a state that takes up a good part of it, otherwise the water that fills half.
fn own_title(app: &RealmApp, extent: Extent) -> String {
    let Extent::Region { middle_deg: [lat, lon], width_km } = extent else { return "The World".into() };
    let found = app.world.as_ref().and_then(|world| {
        let w = &app.finished_maps.wishes;
        let page = w.paper.size(w.upright);
        // A point every so many km, across and down.
        let (step_km, down) = (width_km / ASKED as f64, ((ASKED as f64 * page.y / page.x) as usize).max(1));
        let long = ASKED.max(down);
        let window = rg_geo::Window::new(lat, lon, long as f64 * step_km * 1000.0, long, world.params.tectonics.radius_m);
        let (left, top) = ((long - ASKED) / 2, (long - down) / 2);
        let places = (0..ASKED * down).map(|i| window.dir((left + i % ASKED) as f64, (top + i / ASKED) as f64));
        let (people, land) = (world.alive.as_ref()?, app.terrain.as_ref()?);
        let (mut states, mut waters) = (Vec::new(), Vec::new());
        for d in places {
            let on_land = land.macro_height(d) > 0.0;
            states.push(people.state_at(d).filter(|_| on_land).and_then(|s| people.name(Kind::State, s.id.0)).map(|n| n.text.clone()));
            waters.push(people.water_at(d).filter(|_| !on_land).and_then(|w| Some(w.what.title(&people.name(w.what.kind(), w.id)?.text))));
        }
        largest(states, 0.25).or_else(|| largest(waters, 0.5))
    });
    found.unwrap_or("The Known Lands".into())
}

/// The one that is there most often, if that is at least so large a part of all.
fn largest(all: Vec<Option<String>>, part: f64) -> Option<String> {
    let least = part * all.len() as f64;
    let mut count = std::collections::BTreeMap::new();
    all.into_iter().flatten().for_each(|name| *count.entry(name).or_insert(0) += 1);
    count.into_iter().max_by_key(|x| x.1).filter(|x| x.1 as f64 >= least).map(|x| x.0)
}

/// The map as it is asked for now. `None`: the view shows too much for one flat map.
pub fn plan(app: &RealmApp) -> Option<MapPlan> {
    let w = &app.finished_maps.wishes;
    let look = w.look.clone();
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
        "" => own_title(app, extent),
        t => t.into(),
    };
    let mut plan = MapPlan::new(&title, extent, look);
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
    start(app, world, plan, None, false)
}

/// Draw on a thread. `known`: parts of the map that is shown, if this one differs only in what
/// `MapPlan` holds besides its place and paper. `draft`: quick and coarse.
pub(crate) fn start(app: &mut RealmApp, world: Arc<World>, plan: MapPlan, known: Option<Parts>, draft: bool) -> Result<String, String> {
    let (tx, rx) = channel();
    let quiet = known.is_some();
    let work = move || {
        let address = Arc::as_ptr(&world) as usize;
        let world = rg_pipeline::close_up::only_kept(world);
        let (ground, layout) = match known.filter(|k| k.0 == address) {
            Some((_, ground, layout)) => (ground, Some(layout)),
            None => (Arc::new(Ground::new(&world, &plan)?), None),
        };
        let layout = layout.filter(|l| l.fits(&plan)).unwrap_or_else(|| Arc::new(Layout::new(&world, &ground, &plan)));
        let sheet = looks::sheet_on(&world, &ground, &layout, &plan)?;
        let pixels = if draft { DRAFT } else { SHOWN };
        let mut png = Vec::new();
        looks::png(&sheet.bare(), pixels, &mut png)?;
        let picture = crate::ui::widgets::decode_png(&png).ok_or("the picture of the map is broken")?;
        let scale = pixels as f64 / sheet.page.size.max_element();
        let names = sheet.names(&plan.names).into_iter().map(|n| picture_of(&n, scale).map(|p| (n, p))).collect::<Result<_, _>>()?;
        Ok(Done { plan, parts: (address, ground, layout), draft, quiet, sheet, picture, names })
    };
    let thread = std::thread::Builder::new().name("finished-map".into());
    let work = move || {
        rg_geo::lower_priority();
        drop(tx.send(work()));
    };
    thread.spawn(work).map_err(|e| e.to_string())?;
    (app.finished_maps.job, app.finished_maps.stale) = (Some(rx), false);
    Ok("Drawing the map, about 10 seconds".into())
}

/// A change of the look shows at once, first coarse and after a pause in full.
fn follow_look(app: &mut RealmApp, ctx: &egui::Context) {
    const PAUSE_S: f64 = 0.7;
    let now = ctx.input(|i| i.time);
    let m = &mut app.finished_maps;
    // Another name alone needs no drawing.
    if let Some(d) = &mut m.drawn {
        let other = Look { name: d.plan.look.name.clone(), ..m.wishes.look.clone() };
        if other == d.plan.look && d.plan.look.name != m.wishes.look.name {
            d.plan.look.name = m.wishes.look.name.clone();
            m.to_keep |= m.kept.is_some();
        }
    }
    if m.look.as_ref() != Some(&m.wishes.look) {
        m.look = Some(m.wishes.look.clone());
        (m.look_changed_at, m.gave_up) = (now, false);
    }
    // A stale map is drawn from the beginning anyway.
    if m.drawing() || m.gave_up || m.stale || m.held.is_some() {
        return;
    }
    let Some(d) = &m.drawn else { return };
    let draft = m.look_changed();
    if !draft && !d.draft {
        return;
    }
    if !draft && now - m.look_changed_at < PAUSE_S {
        return ctx.request_repaint_after(std::time::Duration::from_secs_f64(PAUSE_S));
    }
    let (plan, parts) = (m.wanted(&d.plan), d.parts.clone());
    if let Some(world) = app.world.clone()
        && let Err(e) = start(app, world, plan, parts, draft)
    {
        app.tell(Err(e));
    }
}

/// Show the map once it is ready.
pub fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    crate::my_maps::follow(app);
    // Words whose field was left by a click that closed their card.
    if app.finished_maps.held.is_none() && !ctx.egui_wants_keyboard_input() && !ctx.input(|i| i.pointer.any_down()) {
        app.finished_maps.finish_step();
    }
    follow_look(app, ctx);
    let m = &app.finished_maps;
    if (m.changed() || m.stale && m.drawn.is_some()) && !m.gave_up && !m.drawing() && m.held.is_none() {
        // Mountains and woods make room for the names, once the user pauses.
        const PAUSE_S: f64 = 2.5;
        let waited = ctx.input(|i| i.time) - app.finished_maps.changed_at;
        if waited < PAUSE_S || ctx.egui_wants_keyboard_input() {
            return ctx.request_repaint_after(std::time::Duration::from_secs_f64((PAUSE_S - waited).max(0.3)));
        }
        if let (Some(world), Some(d)) = (app.world.clone(), &app.finished_maps.drawn) {
            let plan = app.finished_maps.wanted(&d.plan);
            if let Err(e) = start(app, world, plan, None, false) {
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
    let told = result.map(|Done { plan, parts, draft, quiet, sheet, picture, names }| {
        let options = egui::TextureOptions { mipmap_mode: Some(egui::TextureFilter::Linear), ..egui::TextureOptions::LINEAR };
        // The same part of the sheet as before, if the sheet has the same shape.
        let seen = app.finished_maps.drawn.take().filter(|d| d.size() == shown_size(&sheet)).map_or(egui::Rect::ZERO, |d| d.seen);
        let picture = ctx.load_texture("finished map", picture, options);
        let names = names.into_iter().map(|(n, p)| (n, ctx.load_texture("name on the map", p, egui::TextureOptions::LINEAR))).collect();
        let mut drawn = Drawn { plan, parts: Some(parts), draft, sheet: Arc::new(sheet), picture, names, seen };
        // What was changed while it was drawn.
        let now = &app.finished_maps.wishes.names;
        differ(&drawn.plan.names, now).into_iter().for_each(|id| drawn.show_again(id, now, ctx));
        app.finished_maps.drawn = Some(drawn);
        app.finished_maps.to_keep |= app.finished_maps.kept.is_some();
        // Nobody asked for a drawing that follows a change of the look.
        if quiet { String::new() } else { "The map is drawn. It isn't saved yet.".into() }
    });
    app.tell(told);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_map_is_called_after_what_fills_much_of_it() {
        let title = |names: &str| largest(names.split(' ').map(|n| (n != "-").then(|| n.to_string())).collect(), 0.3);
        assert_eq!(title("a b b - c b"), Some("b".into()));
        assert_eq!(title("a b - c d -"), None);
        assert_eq!(title("- - -"), None);
    }
}
