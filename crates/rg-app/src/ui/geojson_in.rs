//! Features from a GeoJSON file (`docs/design/geojson-import.md`): what was found, with a tick for
//! each kind, and "Bring in".

use super::theme;
use super::widgets::{main_button, note};
use crate::app::RealmApp;
use egui::RichText;
use rg_pipeline::geojson_in::{Choice, Found, LeftOut, Report};
use std::path::PathBuf;

pub struct GeoJsonIn {
    /// Still to be read.
    #[cfg(not(target_arch = "wasm32"))]
    waiting: Vec<PathBuf>,
    #[cfg(not(target_arch = "wasm32"))]
    job: Option<crate::worldgen::Job<Result<Found, String>>>,
    /// Those that were read.
    files: Vec<String>,
    found: Found,
    /// The ticks. One without such things in the file does nothing.
    choice: Choice,
    /// What went wrong, one line for each file.
    wrong: Vec<String>,
    report: Option<Report>,
}

impl Default for GeoJsonIn {
    fn default() -> Self {
        Self {
            #[cfg(not(target_arch = "wasm32"))]
            waiting: Vec::new(),
            #[cfg(not(target_arch = "wasm32"))]
            job: None,
            files: Vec::new(),
            found: Found::default(),
            choice: Choice::ALL,
            wrong: Vec::new(),
            report: None,
        }
    }
}

/// Does a file with this name belong here, not among the pictures?
pub fn is_mine(path: &std::path::Path) -> bool {
    path.extension().is_some_and(|x| x.eq_ignore_ascii_case("geojson") || x.eq_ignore_ascii_case("json"))
}

impl GeoJsonIn {
    /// Read these files too, beside those that are open already.
    pub fn open(&mut self, paths: Vec<PathBuf>) {
        if self.report.is_some() {
            *self = Self::default(); // those were brought in
        }
        #[cfg(not(target_arch = "wasm32"))]
        self.waiting.extend(paths);
        #[cfg(target_arch = "wasm32")]
        if !paths.is_empty() {
            self.wrong.push("GeoJSON files can't be read in the browser yet.".into());
        }
    }

    fn is_open(&self) -> bool {
        self.is_reading() || !self.files.is_empty() || !self.wrong.is_empty() || self.report.is_some()
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn is_reading(&self) -> bool {
        !self.waiting.is_empty() || self.job.is_some()
    }

    #[cfg(target_arch = "wasm32")]
    fn is_reading(&self) -> bool {
        false
    }

    /// One file after the other, in the background: 100 MB take seconds.
    #[cfg(not(target_arch = "wasm32"))]
    fn go_on(&mut self, ctx: &egui::Context) {
        use crate::worldgen::{Job, Poll};
        if let Some(job) = &mut self.job {
            let name = self.waiting.first().map_or(String::new(), |p| file_name(p));
            let wrong = match job.poll().1 {
                Poll::Working => return ctx.request_repaint_after(std::time::Duration::from_millis(100)),
                Poll::Done(made) => match *made {
                    Ok(f) => {
                        self.found.add(f);
                        self.files.push(name.clone());
                        None
                    }
                    Err(why) => Some(why),
                },
                Poll::Cancelled => None,
                Poll::Failed(why) => Some(format!("Reading it failed ({why}). That is a bug.")),
            };
            self.wrong.extend(wrong.map(|w| format!("{name}: {w}")));
            self.job = None;
            self.waiting.remove(0);
        }
        if let Some(path) = self.waiting.first().cloned() {
            let read = move || {
                let bytes = std::fs::read(&path).map_err(|e| format!("It can't be read ({e})."))?;
                rg_pipeline::geojson_in::read(&bytes, &file_name(&path))
            };
            match Job::spawn("geojson", crate::app::now_s(), move |_| Some(read())) {
                Ok(job) => self.job = Some(job),
                Err(why) => {
                    self.wrong.push(why);
                    self.waiting.clear();
                }
            }
            ctx.request_repaint();
        }
    }
}

fn file_name(path: &std::path::Path) -> String {
    path.file_name().map_or_else(String::new, |n| n.to_string_lossy().into_owned())
}

/// The panel, while there is something to bring in.
pub fn window(app: &mut RealmApp, ui: &egui::Ui) {
    let ctx = ui.ctx();
    #[cfg(not(target_arch = "wasm32"))]
    app.geojson.go_on(ctx);
    if !app.geojson.is_open() {
        return;
    }
    let (mut open, mut bring, mut close) = (true, false, false);
    let (has_world, can) = (app.world.is_some(), app.world.is_some() && !app.generating());
    let g = &mut app.geojson;
    egui::Window::new("Bring in a map (GeoJSON)").open(&mut open).resizable(false).collapsible(false).pivot(egui::Align2::CENTER_CENTER).default_pos(ctx.content_rect().center()).show(ctx, |ui| {
        ui.set_width(380.0);
        for name in &g.files {
            ui.label(note(name.as_str()));
        }
        for w in &g.wrong {
            ui.label(RichText::new(w).color(theme::BAD));
        }
        if g.is_reading() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Reading…");
            });
        }
        if let Some(r) = &g.report {
            came_in(ui, r);
            close = main_button(ui, "Done", ui.available_width(), true).clicked();
            return;
        }
        if g.files.is_empty() {
            return;
        }
        ui.add_space(4.0);
        ticks(ui, &g.found, &mut g.choice);
        stays_out(ui, "Can't come in", &g.found.left_out);
        ui.add_space(8.0);
        let chosen = g.choice.of(&g.found);
        if g.found.is_empty() {
            ui.label("There is nothing in it that a world can take.");
        } else {
            bring = main_button(ui, "Bring in", ui.available_width(), can && !chosen.is_empty() && !g.is_reading()).clicked();
            ui.label(note(if !has_world {
                "Make or open a world first: these things go into it."
            } else if chosen.land || chosen.lakes || chosen.rivers {
                "The world is made again with them. One undo takes all of it back."
            } else {
                "The people are settled again with them. One undo takes all of it back."
            }));
        }
        ui.label(note("More files of the same map can be dropped on the window."));
    });
    if bring {
        let (found, choice) = (std::mem::take(&mut app.geojson.found), app.geojson.choice);
        match crate::people_edits::bring_in(app, &found, choice) {
            Ok(report) => app.geojson.report = Some(report),
            Err(why) => {
                app.geojson.found = found;
                app.geojson.wrong = vec![why];
            }
        }
    }
    if !open || close {
        app.geojson = GeoJsonIn::default();
    }
}

fn ticks(ui: &mut egui::Ui, f: &Found, c: &mut Choice) {
    let guessed = if f.guessed_land > 0 { " The file doesn't say what these areas are, so they are taken as land." } else { "" };
    let rows: [(&mut bool, usize, &str, String); 7] = [
        (&mut c.land, f.land.len(), "Land", format!("The coasts of the whole planet. Everything else becomes sea.{guessed}")),
        (&mut c.lakes, f.lakes.len(), "Lakes", "Those over 80 km across, as simple shapes.".into()),
        (&mut c.rivers, f.rivers.len(), "Rivers", "The 200 longest over 100 km; the world adds small ones.".into()),
        (&mut c.towns, f.towns.len(), "Towns", "With their names and numbers of people.".into()),
        (&mut c.states, f.states.len(), "States", "Each needs a town inside it as its seat.".into()),
        (&mut c.landmarks, f.landmarks.len(), "Landmarks", "With their names and notes.".into()),
        (&mut c.names, f.names.len(), "Names", "Of seas, lakes, ranges and rivers. Each goes to the nearest one.".into()),
    ];
    for (on, n, what, how) in rows.into_iter().filter(|r| r.1 > 0) {
        ui.checkbox(on, format!("{what}: {n}"));
        ui.indent(what, |ui| ui.label(note(how)));
    }
}

fn came_in(ui: &mut egui::Ui, r: &Report) {
    for line in &r.done {
        ui.label(format!("• {line}"));
    }
    if r.done.is_empty() {
        ui.label("Nothing came in.");
    }
    for line in &r.notes {
        ui.label(RichText::new(line).color(theme::ACCENT));
    }
    stays_out(ui, "Didn't come in", &r.left_out);
    ui.add_space(8.0);
}

fn stays_out(ui: &mut egui::Ui, title: &str, list: &[LeftOut]) {
    if list.is_empty() {
        return;
    }
    ui.add_space(6.0);
    ui.label(RichText::new(title).strong());
    egui::ScrollArea::vertical().id_salt(title).max_height(160.0).show(ui, |ui| {
        for l in list {
            ui.label(note(l.to_string()));
        }
    });
}
