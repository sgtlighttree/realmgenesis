//! What an author does to the names on a finished map: move, turn, bend, resize or hide them, and
//! write words of their own. The names find their places by themselves first; this comes on top, so
//! moving one never makes another one jump.

use super::look::{Lettering, Letterings};
use super::names::{Arc, Label, Role};
use super::out::Out;
use super::page::Page;
use super::{Rgba, draw_tree, tree_of};
use glam::DVec2;
use rg_geo::DetMath;
use rg_tectonics::mask::dir_of;
use serde::{Deserialize, Serialize};
use std::ops::Range;

/// What a name on a map belongs to. The numbers are those of the world's lists.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum NameId {
    State(u32),
    Sea(u32),
    Mountains(u32),
    Lake(u32),
    River(u32),
    Town(u32),
    Volcano(u32),
    /// Words of the author, by their number in [`ByHand::words`].
    Own(u32),
}

/// A new place or shape. What is `None` stays as the map found it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Change {
    /// Where its middle is: latitude and longitude, so that it stays there on another paper.
    pub at_deg: Option<[f64; 2]>,
    /// Clockwise, and how far the letters turn from the first to the last. Both degrees.
    pub turn_and_bend_deg: Option<[f64; 2]>,
    /// Times as large.
    pub size: Option<f64>,
    pub hidden: bool,
}

/// The lettering of own words.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Style {
    Land,
    Sea,
    Mountains,
    Water,
    Place,
    Small,
}

impl Style {
    /// All, with a word for each.
    pub const ALL: [(Style, &'static str); 6] = [(Style::Land, "Land"), (Style::Sea, "Sea"), (Style::Mountains, "Mountains"), (Style::Water, "Water"), (Style::Place, "Place"), (Style::Small, "Small")];

    fn of(self, l: &Letterings) -> (&Lettering, f64) {
        match self {
            Style::Land => (&l.state, 15.0),
            Style::Sea => (&l.sea, 15.0),
            Style::Mountains => (&l.mountains, 10.0),
            Style::Water => (&l.water, 8.5),
            Style::Place => (&l.seat, 9.0),
            Style::Small => (&l.small, 7.2),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Words {
    pub text: String,
    pub style: Style,
}

/// All of it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ByHand {
    pub changes: Vec<(NameId, Change)>,
    /// Never removed, only hidden: their numbers are their names.
    pub words: Vec<Words>,
}

/// Sizes and bends beyond these are no use.
pub const SIZES: std::ops::RangeInclusive<f64> = 0.4..=4.0;
pub const MOST_BEND_DEG: f64 = 150.0;
/// Letters in one text, and texts on one map.
const MOST_LETTERS: usize = 80;
const MOST_WORDS: usize = 300;

impl ByHand {
    pub fn is_empty(&self) -> bool {
        self.changes.is_empty()
    }

    pub fn of(&self, id: NameId) -> Change {
        self.changes.iter().find(|c| c.0 == id).map(|c| c.1).unwrap_or_default()
    }

    /// Replace the change of a name; an empty one is taken out.
    pub fn set(&mut self, id: NameId, change: Change) {
        self.changes.retain(|c| c.0 != id);
        if change != Change::default() {
            self.changes.push((id, change));
        }
    }

    /// Own words with their middle at a place.
    pub fn write(&mut self, text: &str, style: Style, at_deg: [f64; 2]) -> Result<NameId, String> {
        if self.words.len() >= MOST_WORDS {
            return Err(format!("a map can have {MOST_WORDS} texts of your own"));
        }
        let id = NameId::Own(self.words.len() as u32);
        self.words.push(Words { text: text.into(), style });
        self.set(id, Change { at_deg: Some(at_deg), ..Default::default() });
        Ok(id)
    }

    /// The names as they are drawn: `found` with its changes, and the own words.
    pub(super) fn apply(&self, found: &[Label], letters: &Letterings, page: &Page) -> Vec<Label> {
        let own = (0..self.words.len()).filter_map(|k| self.own(k, letters));
        found.iter().cloned().chain(own).filter_map(|l| changed(&l, &self.of(l.id?), page)).collect()
    }

    /// The author's words number `k`, not yet at their place.
    pub(super) fn own(&self, k: usize, letters: &Letterings) -> Option<Label> {
        let w = self.words.get(k).filter(|w| !w.text.trim().is_empty())?;
        let (style, size) = w.style.of(letters);
        let text: String = w.text.trim().chars().filter(|c| !c.is_control()).take(MOST_LETTERS).collect();
        Some(Label::new(Role::Own, &text, style, size).of(NameId::Own(k as u32)).at(DVec2::ZERO))
    }
}

/// `None`: hidden, or its place isn't on this map.
fn changed(l: &Label, c: &Change, page: &Page) -> Option<Label> {
    if c.hidden {
        return None;
    }
    let size = c.size.filter(|s| s.is_finite()).unwrap_or(1.0).clamp(*SIZES.start(), *SIZES.end());
    let old = l.middle();
    let to = match c.at_deg {
        Some([lat, lon]) => page.place(dir_of(lat, lon)).filter(|&p| page.on_map(p))?,
        // Own words without a place are nowhere.
        None if matches!(l.id, Some(NameId::Own(_))) => return None,
        None => old,
    };
    let mut l = Label { size: l.size * size, spacing: l.spacing * size, ..l.clone() };
    l.path = match c.turn_and_bend_deg.filter(|v| v.iter().all(|a| a.is_finite())) {
        Some([turn, bend]) => {
            let width = l.width();
            let bend = bend.clamp(-MOST_BEND_DEG, MOST_BEND_DEG).to_radians() / width.max(1.0);
            Arc { middle: to, angle: turn.to_radians(), bend }.path(width, l.size)
        }
        None => l.path.iter().map(|&p| to + (p - old) * size).collect(),
    };
    Some(l)
}

/// A map and the names on it, which can still be changed.
pub struct Sheet {
    pub svg: String,
    pub page: Page,
    letters: Letterings,
    halo: ([u8; 3], f64),
    /// As the map found them, before the author's changes.
    found: Vec<Label>,
    /// Where each name's text is in `svg`.
    texts: Vec<Range<usize>>,
}

/// A name by itself.
pub struct Name {
    pub id: NameId,
    pub text: String,
    /// Points on the page.
    pub middle: DVec2,
    /// The corners of a box around each letter.
    pub letters: Vec<[DVec2; 4]>,
    /// The part of the page that `picture` covers: upper left corner and size.
    pub from: DVec2,
    pub size: DVec2,
    /// Clockwise turn, and turn from the first letter to the last, degrees.
    pub turn_and_bend_deg: [f64; 2],
    svg: String,
}

impl Sheet {
    pub(super) fn new(svg: String, page: Page, look: &super::Look, found: Vec<Label>, texts: Vec<Range<usize>>) -> Self {
        Self { svg, page, letters: look.letters.clone(), halo: look.halo, found, texts }
    }

    /// The map without any name.
    pub fn bare(&self) -> String {
        let mut out = String::with_capacity(self.svg.len());
        let mut from = 0;
        for t in &self.texts {
            out.push_str(&self.svg[from..t.start]);
            from = t.end;
        }
        out.push_str(&self.svg[from..]);
        out
    }

    /// Every name that `by_hand` leaves on the map.
    pub fn names(&self, by_hand: &ByHand) -> Vec<Name> {
        by_hand.apply(&self.found, &self.letters, &self.page).into_iter().filter_map(|l| self.name(&l)).collect()
    }

    /// One name with its change in `by_hand`.
    pub fn name_of(&self, id: NameId, by_hand: &ByHand) -> Option<Name> {
        let label = match id {
            NameId::Own(k) => by_hand.own(k as usize, &self.letters),
            _ => self.found.iter().find(|l| l.id == Some(id)).cloned(),
        };
        self.name(&changed(&label?, &by_hand.of(id), &self.page)?)
    }

    fn name(&self, l: &Label) -> Option<Name> {
        let boxes = l.boxes();
        let letters: Vec<[DVec2; 4]> = boxes.iter().map(|b| b.corners()).collect();
        let (lo, hi) = letters.iter().flatten().fold((DVec2::INFINITY, DVec2::NEG_INFINITY), |(lo, hi), &p| (lo.min(p), hi.max(p)));
        if !(lo.is_finite() && hi.is_finite()) {
            return None;
        }
        // Tails of letters and the halo stand out.
        let more = l.size * 0.45 + self.halo.1;
        let (from, size) = (lo - more, hi - lo + 2.0 * more);
        let mut out = Out::default();
        out.label(l, Some(self.halo));
        let turn = |k: usize| boxes[k].along.y.atan2_det(boxes[k].along.x).to_degrees();
        let bend = (turn(boxes.len() - 1) - turn(0) + 540.0).rem_euclid(360.0) - 180.0;
        let along = l.path[l.path.len() - 1] - l.path[0];
        let svg = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\" width=\"{}\" height=\"{}\" viewBox=\"{} {} {} {}\">{}</svg>", size.x, size.y, from.x, from.y, size.x, size.y, out.text);
        Some(Name { id: l.id?, text: l.text.clone(), middle: l.middle(), letters, from, size, turn_and_bend_deg: [along.y.atan2_det(along.x).to_degrees(), bend], svg })
    }

    /// Latitude and longitude of a point on the page, for [`Change::at_deg`]. None: beside the map.
    pub fn degrees(&self, p: DVec2) -> Option<[f64; 2]> {
        self.page.on_map(p).then(|| crate::alive::gazetteer::degrees(self.page.unplace(p)).into())
    }
}

impl Name {
    /// Whether a point of the page is on the name, or within `near` of it. The gaps between its
    /// letters belong to it.
    pub fn meets(&self, p: DVec2, near: f64) -> bool {
        // From the front of the first letter to the end of the last, through the middles of all.
        let front = self.letters.first().map(|c| c[0].midpoint(c[3]));
        let end = self.letters.last().map(|c| c[1].midpoint(c[2]));
        let line: Vec<DVec2> = front.into_iter().chain(self.letters.iter().map(|c| c[0].midpoint(c[2]))).chain(end).collect();
        let half = self.letters.first().map_or(0.0, |c| c[0].distance(c[3]) * 0.5);
        line.windows(2).any(|l| {
            let (a, along) = (l[0], l[1] - l[0]);
            let t = ((p - a).dot(along) / along.length_squared().max(1e-12)).clamp(0.0, 1.0);
            p.distance(a + along * t) <= half + near
        })
    }

    /// The name alone, on nothing, with this many pixels for a point.
    pub fn picture(&self, scale: f64) -> Result<Rgba, String> {
        draw_tree(&tree_of(&self.svg)?, scale as f32)
    }
}
