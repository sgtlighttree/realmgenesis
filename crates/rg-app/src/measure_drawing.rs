//! How long the graphics card takes for the planet, and for each part of it: the button in the
//! developer window, or `RG_MEASURE=1` for scripts (prints it and quits).
//!
//! Each case is drawn a few times into the picture the view uses, waiting for the card every time.
//! That is the card's own time, whatever else holds the window up. Then the view turns for some
//! seconds, as if dragged: what comes out of everything together.

use crate::app::{now_s, RealmApp};
use rg_pipeline::layers::Layer;
use rg_render::{RenderStyle, ViewMode};

/// Frames that don't count: the card speeds up when it gets work.
const WARM_UP: usize = 2;
const FRAMES: usize = 12;
/// Slow cases get fewer frames.
const AT_MOST_S: f64 = 0.7;

/// One way of drawing the planet.
#[derive(Clone)]
pub struct Case {
    pub what: String,
    pub ms: f64,
    /// By the card's own clock: the globe's shape, and the colours.
    pub own: Option<[f32; 2]>,
}

#[derive(Clone, Default)]
pub struct Measured {
    pub size: [u32; 2],
    pub cases: Vec<Case>,
    /// The whole window while the view moves.
    pub moving: String,
}

/// The view turns by itself, to see how smoothly it moves.
pub struct Turning {
    since: f64,
    frames: Vec<f64>,
    processor_ms: Vec<f32>,
    camera: rg_render::EarthCamera,
    map: rg_render::FlatMap,
    softer: bool,
}

const TURNS_S: f64 = 4.0;
/// Doesn't count: the app has just stood still.
const FIRST_S: f64 = 0.5;

impl Measured {
    pub fn text(&self, card: &str) -> String {
        let mut out = format!("{card}, {} x {} pixels\n", self.size[0], self.size[1]);
        for Case { what, ms, own } in &self.cases {
            let own = own.map_or(String::new(), |[shape, colours]| format!("  (shape {shape:.1}, colors {colours:.1})"));
            out += &format!("{ms:8.1} ms  {:5.0} fps  {what}{own}\n", 1000.0 / ms.max(0.01));
        }
        out + &self.moving
    }
}

impl RealmApp {
    /// Takes some seconds, in which the app stands still.
    pub fn measure_drawing(&mut self, rs: &egui_wgpu::RenderState) {
        let Some(size) = self.drawn_px() else { return };
        let (layer, view, style) = (self.layer, self.view, self.style);
        let mut cases = Vec::new();
        // The view as it is, then without one thing after another.
        let name = |view| if view == ViewMode::Globe { "Globe" } else { "Map" };
        cases.push(self.time_frames(rs, view, &style, format!("{}, {}, as now", name(view), layer.label())));
        type Without = fn(&mut RenderStyle);
        let without: [(&str, Without); 4] = [
            ("without clouds", |s| s.clouds = 0.0),
            ("without rivers up close", |s| s.river_lines = false),
            ("without light and shadow", |s| s.relief_shading = 0.0),
            ("without the sea floor", |s| s.sea_floor = 0.0),
        ];
        for (what, change) in without {
            let mut other = style;
            change(&mut other);
            cases.push(self.time_frames(rs, view, &other, format!("  {what}")));
        }
        for other in [Layer::Satellite, Layer::Koppen, Layer::Elevation, Layer::States] {
            self.show_layer_now(rs, other);
            let mut style = self.style;
            style.clouds = 0.0;
            // In the map view the globe's tiles aren't chosen.
            for v in [ViewMode::Globe, ViewMode::Map].into_iter().filter(|v| *v == view || *v == ViewMode::Map) {
                cases.push(self.time_frames(rs, v, &style, format!("{}, {}", name(v), other.label())));
            }
        }
        self.show_layer_now(rs, layer);
        self.style = style;
        self.measured = Some(Measured { size, cases, moving: String::new() });
        if std::env::var_os("RG_BUSY").is_some() {
            // As after a stop: finer ground is being made when the view moves on.
            let [lat, lon] = [self.camera.lat, self.camera.lon].map(f64::to_degrees);
            self.close_ups.at_start = Some(crate::close_ups::window(lat, lon, 200.0, self.camera.radius_m));
        }
        self.turning = Some(Turning {
            since: now_s(),
            frames: Vec::new(),
            processor_ms: Vec::new(),
            camera: self.camera,
            map: self.map.clone(),
            // As sharp as at rest, or it would hide how slow it is.
            softer: std::mem::replace(&mut self.sharpness.softer_moving, false),
        });
    }

    /// Once per frame, before it is drawn.
    pub fn turn_view(&mut self, ctx: &egui::Context) {
        let Some(mut t) = self.turning.take() else { return };
        let now = now_s();
        let at = now - t.since;
        if at > FIRST_S {
            t.frames.push(now);
            t.processor_ms.extend(self.stats.cpu_last_ms());
        }
        ctx.request_repaint();
        if at < TURNS_S {
            // A tenth of the view per second.
            let step = 0.1 * at;
            self.camera.lon = t.camera.lon + step * t.camera.distance_m / t.camera.radius_m;
            self.map = t.map.clone();
            self.map.drag([0.5, 0.5], [0.5 - step, 0.5], self.view_aspect);
            self.turning = Some(t);
            return;
        }
        (self.camera, self.map, self.sharpness.softer_moving) = (t.camera, t.map, t.softer);
        let mut gaps: Vec<f64> = t.frames.windows(2).map(|w| (w[1] - w[0]) * 1000.0).collect();
        gaps.sort_by(f64::total_cmp);
        if let (Some(done), false) = (&mut self.measured, gaps.is_empty()) {
            let mean = gaps.iter().sum::<f64>() / gaps.len() as f64;
            let slow = gaps[gaps.len() * 95 / 100];
            let processor = t.processor_ms.iter().sum::<f32>() / t.processor_ms.len().max(1) as f32;
            let worst = t.processor_ms.iter().copied().fold(0.0, f32::max);
            done.moving = format!("{mean:8.1} ms  {:5.0} fps  The whole window, turning (one frame in 20 takes {slow:.1} ms or more; processor {processor:.1} ms, at worst {worst:.1})\n", 1000.0 / mean);
            let text = done.text(&self.adapter_info);
            for line in text.lines() {
                self.log(line);
            }
        }
        #[cfg(not(target_arch = "wasm32"))]
        if self.measure_first {
            self.close_requested = true;
        }
    }

    fn time_frames(&mut self, rs: &egui_wgpu::RenderState, view: ViewMode, style: &RenderStyle, what: String) -> Case {
        let start = now_s();
        let mut times = Vec::new();
        for k in 0..WARM_UP + FRAMES {
            let t0 = now_s();
            self.draw_planet(rs, view, style);
            let _ = rs.device.poll(eframe::wgpu::PollType::Wait { submission_index: None, timeout: None });
            if k >= WARM_UP {
                times.push((now_s() - t0) * 1000.0);
            }
            if now_s() - start > AT_MOST_S && !times.is_empty() {
                break;
            }
        }
        times.sort_by(f64::total_cmp);
        Case { what, ms: times[times.len() / 2], own: self.gpu_time().map(|t| t.ms) }
    }
}
