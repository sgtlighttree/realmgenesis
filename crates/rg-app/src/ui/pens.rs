//! What names, borders and roads over the planet look like: light on the layers' colors, or as on
//! the drawn map whose look the planet wears (`drawn_view.rs`).

use crate::drawn_view::LARGER;
use egui::{Color32, FontFamily, FontId, Pos2, Shape, Stroke};
use rg_pipeline::looks::{Lettering, Line, Look, fonts};

/// A name on paper has to be a little larger than one in the window's font to be as clear.
const LETTERS: f32 = 1.16;

/// How one kind of name is written.
#[derive(Clone)]
pub struct Letters {
    font: FontFamily,
    pub ink: Color32,
    /// Times the size that fits the thing.
    pub size: f32,
    /// Room between letters, in parts of the size.
    pub spacing: f32,
    /// As on a map in this look: names come in capitals or not. `None`: as they come.
    capitals: Option<bool>,
}

impl Letters {
    fn over_colours(ink: Color32, spacing: f32) -> Self {
        Self { font: FontFamily::Name("map".into()), ink, size: 1.0, spacing, capitals: None }
    }

    fn of(l: &Lettering, look: &Look) -> Self {
        Self { font: drawn_with(&l.font), ink: colour(l.color), size: LETTERS * (l.size * look.names_size) as f32, spacing: l.spacing as f32, capitals: Some(l.capitals) }
    }

    pub fn with(&self, ink: Color32) -> Self {
        Self { ink, ..self.clone() }
    }

    pub fn font(&self, size: f32) -> FontId {
        FontId::new(size * self.size, self.font.clone())
    }

    pub fn text(&self, name: &str) -> String {
        match self.capitals {
            None => name.to_owned(),
            Some(true) => name.to_uppercase(),
            // The names of states come in capitals.
            Some(false) if name.chars().all(|c| !c.is_lowercase()) => titled(name),
            Some(false) => name.to_owned(),
        }
    }
}

/// "THE REALM OF ORRUN" as "The Realm Of Orrun".
fn titled(name: &str) -> String {
    let mut starts = true;
    name.chars()
        .flat_map(|c| {
            let out: Vec<char> = if starts { vec![c] } else { c.to_lowercase().collect() };
            starts = !c.is_alphabetic() && c != '\'' && c != '’';
            out
        })
        .collect()
}

/// The name in egui of the font file number `k` that comes with the looks.
pub fn family(k: usize) -> String {
    format!("look-{k}")
}

/// The font of a look in egui. A new one can't be used at once.
pub fn drawn_with(font: &fonts::Font) -> FontFamily {
    let k = fonts::index_of(font);
    FontFamily::Name(family(if crate::my_fonts::is_ready(k) { k } else { 0 }).into())
}

fn colour(c: [u8; 3]) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

/// A line, and what keeps it clear on what lies under it.
#[derive(Clone)]
pub struct Pen {
    pub ink: Color32,
    pub width: f32,
    /// Lengths of dash, gap, dash, gap…; empty: a full line.
    dash: Vec<f32>,
    /// Color and width of the edge on both sides.
    halo: Option<(Color32, f32)>,
}

impl Pen {
    fn new(ink: Color32, width: f32, dash: &[f32], halo: Option<(Color32, f32)>) -> Self {
        Self { ink, width, dash: dash.to_vec(), halo }
    }

    fn of(l: &Line) -> Self {
        let wide = |points: f64| (points * LARGER) as f32;
        let width = wide(l.width).max(0.7);
        // Dots are as long as they are wide.
        let dash = l.dash.iter().map(|d| wide(*d).max(width)).collect();
        Self { ink: colour(l.color), width, dash, halo: None }
    }

    pub fn with(&self, ink: Color32) -> Self {
        Self { ink, ..self.clone() }
    }

    pub fn wider(&self, times: f32) -> Self {
        Self { width: self.width * times, ..self.clone() }
    }

    fn line(&self, run: &[Pos2], stroke: Stroke) -> Vec<Shape> {
        if self.dash.is_empty() {
            return vec![Shape::line(run.to_vec(), stroke)];
        }
        let every = |first: usize| self.dash.iter().copied().skip(first).step_by(2).collect::<Vec<_>>();
        Shape::dashed_line_with_offset(run, stroke, &every(0), &every(1), 0.0)
    }

    pub fn draw(&self, painter: &egui::Painter, run: &[Pos2]) {
        if let Some((halo, wide)) = self.halo {
            painter.extend(self.line(run, Stroke::new(self.width + wide, halo)));
        }
        painter.extend(self.line(run, Stroke::new(self.width, self.ink)));
    }
}

pub struct Pens {
    pub is_paper: bool,
    pub ink: Color32,
    pub halo: Color32,
    /// The selected thing.
    pub chosen: Color32,
    pub state: Letters,
    pub province: Letters,
    pub sea: Letters,
    /// Lakes, rivers and fjords.
    pub water: Letters,
    pub mountains: Letters,
    pub town: Letters,
    pub seat: Letters,
    pub landmark: Letters,
    pub border: Pen,
    /// Against nobody's land.
    pub frontier: Pen,
    pub province_border: Pen,
    pub main_road: Pen,
    pub side_road: Pen,
    pub trail: Pen,
    pub ship: Pen,
    pub boat: Pen,
    pub ferry: Pen,
    /// The states' own colors along the inside of their borders: how wide, and how strong.
    pub edge: Option<(f32, f32)>,
}

impl Pens {
    pub fn now(look: Option<&Look>) -> Self {
        look.map_or_else(Self::over_colours, Self::on_paper)
    }

    /// Light, with dark edges: they are readable on every layer.
    fn over_colours() -> Self {
        let (rgb, dark) = (Color32::from_rgb, Color32::from_black_alpha);
        let ink = rgb(246, 242, 230);
        let halo = dark(170);
        let water = rgb(190, 222, 246);
        let (road, sea) = (rgb(222, 178, 124), rgb(150, 192, 224));
        let edge = Some((dark(120), 1.4));
        Self {
            is_paper: false,
            ink,
            halo,
            chosen: super::theme::ACCENT,
            state: Letters::over_colours(ink, 0.0),
            province: Letters::over_colours(rgb(206, 200, 188), 0.08),
            sea: Letters::over_colours(water, 0.18),
            water: Letters::over_colours(water, 0.035),
            mountains: Letters::over_colours(rgb(236, 216, 190), 0.12),
            town: Letters::over_colours(ink, 0.0),
            seat: Letters::over_colours(ink, 0.0),
            landmark: Letters::over_colours(rgb(244, 214, 236), 0.0),
            border: Pen::new(ink, 1.6, &[], Some((halo, 1.8))),
            frontier: Pen::new(ink, 1.2, &[5.0, 4.0], Some((halo, 1.4))),
            // Dark, so that nobody takes it for a road.
            province_border: Pen::new(dark(150), 1.3, &[7.0, 3.0], None),
            main_road: Pen::new(rgb(226, 122, 74), 1.9, &[], edge),
            side_road: Pen::new(road, 1.1, &[], edge),
            trail: Pen::new(road, 1.0, &[3.0, 3.0], None),
            ship: Pen::new(sea, 1.0, &[5.0, 4.0], None),
            boat: Pen::new(sea, 1.4, &[1.5, 3.5], None),
            ferry: Pen::new(rgb(230, 238, 244), 1.2, &[2.5, 2.5], None),
            edge: None,
        }
    }

    fn on_paper(l: &Look) -> Self {
        let letters = |x: &Lettering| Letters::of(x, l);
        let border = Pen::of(&l.state_border);
        let (small, sea) = (Pen::of(&l.small_road), Pen::of(&l.sea_route));
        let of = &l.letters;
        Self {
            is_paper: true,
            ink: colour(l.town_ink),
            halo: colour(l.halo.0).gamma_multiply(0.8),
            // No look has it, and it is clear on all of them.
            chosen: Color32::from_rgb(0, 96, 190),
            state: letters(&of.state),
            province: letters(&of.province),
            sea: letters(&of.sea),
            water: letters(&of.water),
            mountains: letters(&of.mountains),
            town: letters(&of.town),
            seat: letters(&of.seat),
            landmark: letters(&of.landmark),
            frontier: border.wider(0.8),
            border,
            province_border: Pen::of(&l.province_border),
            main_road: Pen::of(&l.road),
            trail: Pen { dash: vec![2.0, 2.5], ..small.clone() },
            side_road: small,
            boat: Pen { dash: vec![1.5, 3.0], ..sea.clone() },
            ferry: sea.clone(),
            ship: sea,
            edge: (l.state_edge > 0.0).then_some(((l.state_edge_width * LARGER) as f32, l.state_edge as f32)),
        }
    }

    /// A color made for dark ground, as it is readable here.
    pub fn readable(&self, c: Color32) -> Color32 {
        if !self.is_paper {
            return c;
        }
        let [r, g, b, _] = c.to_array().map(|v| (v as f32 * 0.6) as u8);
        Color32::from_rgb(r, g, b)
    }
}

/// A band on one side of a line, `wide` points: to its left (y runs down), or to its right if that
/// is below 0.
pub fn band(run: &[Pos2], wide: f32, colour: Color32) -> Shape {
    let n = run.len();
    let off = |k: usize| {
        let along = (run[(k + 1).min(n - 1)] - run[k.saturating_sub(1)]).normalized();
        run[k] + egui::vec2(along.y, -along.x) * wide * 0.5
    };
    Shape::line((0..n).map(off).collect(), Stroke::new(wide.abs(), colour))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn capitals_become_words() {
        assert_eq!(titled("THE REALM OF ORRUN"), "The Realm Of Orrun");
        assert_eq!(titled("KHAL'DUR-ĀM"), "Khal'dur-Ām");
    }

    #[test]
    fn every_look_has_pens_and_fonts() {
        for look in Look::built_in() {
            let p = Pens::now(Some(&look));
            assert!(p.is_paper && p.border.width > 0.5);
            assert_eq!(p.state.text("ORRUN"), "ORRUN");
            assert_eq!(p.town.text("Veldrāmar"), "Veldrāmar");
        }
    }
}
