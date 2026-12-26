//! Names that follow what they name: bent over a state or a sea, along a range or a river. Each
//! looks for the place where it hides the least.

use super::by_hand::NameId;
use super::fonts;
use super::look::Lettering;
use super::marks::{self, Box, Marks};
use super::page::Page;
use super::trace::{Grid, calmer, even};
use glam::DVec2;
use rg_geo::DetMath;

/// What a name stands for: its group in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Role {
    Sea,
    Lake,
    River,
    Mountains,
    State,
    Town,
    /// Words of the author.
    Own,
}

impl Role {
    pub const ALL: [Role; 7] = [Role::Sea, Role::Lake, Role::River, Role::Mountains, Role::State, Role::Town, Role::Own];

    pub fn group(self) -> &'static str {
        match self {
            Role::Sea => "Sea names",
            Role::Lake => "Lake names",
            Role::River => "River names",
            Role::Mountains => "Mountain names",
            Role::State => "State names",
            Role::Town => "Town names",
            Role::Own => "Own words",
        }
    }
}

/// A text on the page.
#[derive(Clone, Debug)]
pub struct Label {
    pub role: Role,
    /// None: not a name, but a word in the legend or the like.
    pub id: Option<NameId>,
    pub text: String,
    pub style: Lettering,
    /// Height of the font, points.
    pub size: f64,
    /// Extra room between letters, points.
    pub spacing: f64,
    /// The line the letters stand on, a little longer than the text, which is in its middle.
    pub path: Vec<DVec2>,
}

/// From the line letters stand on to the middle of a capital, in parts of the size.
const MIDDLE: f64 = 0.33;

impl Label {
    pub fn new(role: Role, text: &str, style: &Lettering, size: f64) -> Self {
        let text = if style.capitals { text.to_uppercase() } else { text.to_string() };
        let size = size * style.size;
        Self { role, id: None, text, style: style.clone(), size, spacing: size * style.spacing, path: Vec::new() }
    }

    pub fn of(mut self, id: NameId) -> Self {
        self.id = Some(id);
        self
    }

    /// The middle of its letters.
    pub fn middle(&self) -> DVec2 {
        let line = &self.path;
        let half = line.windows(2).map(|p| p[0].distance(p[1])).sum::<f64>() * 0.5;
        let mut gone = 0.0;
        for p in line.windows(2) {
            let long = p[0].distance(p[1]);
            if long > 0.0 && gone + long >= half {
                return p[0].lerp(p[1], (half - gone) / long) - (p[1] - p[0]).normalize().perp() * self.size * MIDDLE;
            }
            gone += long;
        }
        line.first().copied().unwrap_or(DVec2::ZERO)
    }

    /// Length of the text in points.
    pub fn width(&self) -> f64 {
        let letters = self.text.chars().count() as f64;
        fonts::width(&self.text, &self.style.font) * self.size + self.spacing * (letters - 1.0).max(0.0)
    }

    /// Straight, with its middle here.
    pub fn at(mut self, middle: DVec2) -> Self {
        self.path = Arc { middle, angle: 0.0, bend: 0.0 }.path(self.width(), self.size);
        self
    }

    pub fn is_straight(&self) -> bool {
        self.path.len() == 2 && self.path[0].y == self.path[1].y
    }

    /// A box around every letter that shows.
    pub fn boxes(&self) -> Vec<Box> {
        let line = even(&self.path, 1.0);
        let length: f64 = line.windows(2).map(|p| p[0].distance(p[1])).sum();
        let mut x = (length - self.width()) * 0.5;
        let mut out = Vec::new();
        for c in self.text.chars() {
            let w = fonts::width(c.encode_utf8(&mut [0; 4]), &self.style.font) * self.size;
            if !c.is_whitespace() && line.len() > 1 {
                let last = (line.len() - 1) as f64;
                let k = ((x + w * 0.5) / length * last).clamp(0.0, last);
                let i = (k as usize).min(line.len() - 2);
                let along = (line[(i + 2).min(line.len() - 1)] - line[i.saturating_sub(1)]).normalize_or(DVec2::X);
                let p = line[i].lerp(line[i + 1], k - i as f64);
                // Small letters stand lower, some hang below the line.
                let (up, high) = if self.style.capitals { (0.33, 0.74) } else { (0.25, 0.86) };
                out.push(Box { middle: p - along.perp() * self.size * up, half: DVec2::new(w, self.size * high) * 0.5, along });
            }
            x += w + self.spacing;
        }
        out
    }

    pub fn mark(&self, marks: &mut Marks) {
        for b in self.boxes() {
            marks.fill(&b.wider(1.2), marks::NAME);
        }
    }
}

/// A part of a circle. Angles in radians, clockwise (y runs down).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    pub middle: DVec2,
    pub angle: f64,
    /// How much it turns per point of its length.
    pub bend: f64,
}

impl Arc {
    /// `s` points along from its middle, and `down` points beside it.
    pub fn point(&self, s: f64, down: f64) -> DVec2 {
        let turn = self.bend * s;
        let (sin, cos) = turn.sin_cos_det();
        let p = if turn.abs() < 1e-6 { DVec2::new(s, 0.0) } else { DVec2::new(sin / self.bend, (1.0 - cos) / self.bend) };
        let p = p + DVec2::new(-sin, cos) * down;
        let (sin, cos) = self.angle.sin_cos_det();
        self.middle + DVec2::new(p.x * cos - p.y * sin, p.x * sin + p.y * cos)
    }

    /// The line for letters of this size to stand on when their middles follow the arc.
    pub fn path(&self, width: f64, size: f64) -> Vec<DVec2> {
        let count = if self.bend == 0.0 { 1 } else { 12 };
        let long = width * 1.04;
        (0..=count).map(|k| self.point(long * (k as f64 / count as f64 - 0.5), size * MIDDLE)).collect()
    }
}

/// How much a text hides, 0 = nothing. `None` when it would hide something it must not.
fn clash(marks: &Marks, page: &Page, label: &Label) -> Option<f64> {
    const NEVER: u16 = marks::NAME | marks::BOX | marks::TOWN;
    const COSTS: [(u16, f64); 5] = [(marks::PEAK, 1.4), (marks::COAST | marks::BORDER, 1.2), (marks::RIVER, 0.7), (marks::HILL, 0.7), (marks::ROAD, 0.4)];
    let (mut sum, mut all) = (0.0, 0.0);
    for b in label.boxes() {
        if !b.wider(3.0).corners().iter().all(|&c| page.on_map(c)) {
            return None;
        }
        for p in b.points() {
            let m = marks.at(p);
            if m & NEVER != 0 {
                return None;
            }
            all += 1.0;
            sum += COSTS.iter().filter(|c| m & c.0 != 0).map(|c| c.1).sum::<f64>();
        }
    }
    let middles: Vec<DVec2> = label.boxes().iter().map(|b| b.middle).collect();
    if page.over_a_gap(&middles) {
        return None;
    }
    Some(sum / f64::max(all, 1.0))
}

/// Put a name inside an area: as large as `label.size` if that fits, otherwise smaller, but not under
/// `least`. `inside`: how far each place is from the area's edge, points. `cost`: what else speaks
/// against a place, 0..1.
pub fn in_area(mut label: Label, least: f64, inside: &Grid, marks: &Marks, page: &Page, cost: &dyn Fn(DVec2) -> f64) -> Option<Label> {
    let (full, spacing) = (label.size, label.spacing / label.size);
    let every = (7.0 / inside.step).max(1.0) as usize;
    let on = |k: &usize| (k % inside.cols).is_multiple_of(every) && (k / inside.cols).is_multiple_of(every) && inside.data[*k] > 0.0;
    let mut centres: Vec<(f64, DVec2)> = (0..inside.data.len()).filter(on).map(|k| (inside.data[k] as f64, inside.at(k))).collect();
    centres.sort_by(|a, b| b.0.total_cmp(&a.0));
    centres.truncate(160); // the roomiest
    let widest = centres.first()?.0;
    let letters = label.text.chars().count() as f64;
    for shrink in [1.0, 0.84, 0.7, 0.58, 0.48, 0.4, 0.33] {
        let size = (full * shrink).max(least);
        label.size = size;
        label.spacing = size * spacing;
        let natural = label.width();
        let mut best: Option<(f64, Label)> = None;
        for &(room, middle) in centres.iter().filter(|c| c.0 > size * 0.56) {
            for angle in [0.0, -9.0, 9.0, -20.0, 20.0, -34.0, 34.0f64] {
                for turn in [0.0, 0.35, -0.35, 0.7, -0.7] {
                    let arc = Arc { middle, angle: angle.to_radians(), bend: turn / natural };
                    // How far the text could go on both sides.
                    let mut reach = 0.0;
                    while reach < natural * 1.1 && [reach, -reach].iter().all(|&s| inside.get(arc.point(s, 0.0)) as f64 > size * 0.56) {
                        reach += 2.0;
                    }
                    if reach * 2.0 < natural * 1.03 {
                        continue;
                    }
                    // Letters stand wider apart when there is room.
                    let wide = (reach * 1.6).clamp(natural, natural + letters * size);
                    let quick = 0.6 * (wide / natural - 1.0) + 0.5 * room / widest - angle.abs() * 0.011 - turn.abs() * 0.2;
                    if best.as_ref().is_some_and(|b| quick <= b.0) {
                        continue; // even without hiding anything it isn't better
                    }
                    let mut l = Label { path: arc.path(wide, size), ..label.clone() };
                    l.spacing += (wide - natural) / (letters - 1.0).max(1.0);
                    let Some(hidden) = clash(marks, page, &l) else { continue };
                    let boxes = l.boxes();
                    let other = boxes.iter().map(|b| cost(b.middle)).sum::<f64>() / boxes.len().max(1) as f64;
                    let score = quick - hidden * 1.8 - other * 0.9;
                    if best.as_ref().is_none_or(|b| score > b.0) {
                        best = Some((score, l));
                    }
                }
            }
        }
        // In a bad place: a smaller text may find a better one.
        if let Some((score, l)) = best
            && (score > -0.15 || size <= least)
        {
            return Some(l);
        }
        if size <= least {
            break;
        }
    }
    None
}

/// Put a name beside a point that takes up `half` around it, and hide at most `worst`.
pub fn beside(label: Label, at: DVec2, half: DVec2, marks: &Marks, page: &Page, worst: f64) -> Option<Label> {
    let (w, h) = (label.width(), label.size * 0.72);
    let (x, y) = (half.x + 2.0 + w * 0.5, half.y + 1.4 + h * 0.5);
    // Right, left, above, below, and between; the first ones are easiest to read.
    let places = [(x, 0.0), (x, -y * 0.6), (x, y * 0.6), (-x, 0.0), (0.0, y), (0.0, -y), (-x, -y * 0.6), (-x, y * 0.6), (w * 0.32, -y), (w * 0.32, y), (-w * 0.32, -y), (-w * 0.32, y)];
    let mut best: Option<(f64, Label)> = None;
    for (k, (dx, dy)) in places.into_iter().enumerate() {
        let l = label.clone().at(at + DVec2::new(dx, dy));
        let Some(c) = clash(marks, page, &l) else { continue };
        let c = c + 0.014 * k as f64;
        if c < best.as_ref().map_or(worst, |b| b.0) {
            best = Some((c, l));
        }
    }
    best.map(|b| b.1)
}

/// Put a name along a line, at most `reach` points beside it, where the line is calm and little is
/// hidden. A `crest` may be written over and gets letters far apart; a river may not.
pub fn along(mut label: Label, line: &[DVec2], reach: f64, crest: bool, marks: &Marks, page: &Page) -> Option<Label> {
    const STEP: f64 = 2.0;
    let calm = calmer(&even(line, STEP), if crest { 40 } else { 10 });
    let length = calm.len() as f64 * STEP;
    let natural = label.width();
    if crest && length > natural {
        let letters = label.text.chars().count() as f64;
        let wide = (length * 0.66).clamp(natural, natural + letters * label.size * 0.5);
        label.spacing += (wide - natural) / (letters - 1.0).max(1.0);
    }
    let count = (label.width() * 1.05 / STEP).ceil() as usize;
    if calm.len() <= count {
        return None;
    }
    // Letters stand on the line above it, or hang below it.
    let near = label.size * 0.22;
    let mut offs = vec![-near, near + label.size * 0.62];
    if crest {
        let n = (reach / (label.size * 0.6)).ceil() as i32;
        offs = (-n..=n).map(|k| label.size * (0.6 * k as f64 + MIDDLE)).collect();
    }
    let mut best: Option<(f64, Label)> = None;
    for start in (0..calm.len() - count).step_by(3) {
        let mut part = calm[start..=start + count].to_vec();
        let chord = part[count] - part[0];
        // Turns, over pieces as long as two letters.
        let far = ((label.size * 1.4 / STEP) as usize).max(2);
        let sharpest = (far..count.saturating_sub(far)).step_by(2).map(|k| (part[k] - part[k - far]).angle_to(part[k + far] - part[k]).abs()).fold(0.0, f64::max);
        if sharpest > 0.42 || chord.length() < count as f64 * STEP * 0.86 {
            continue;
        }
        if chord.x < 0.0 {
            part.reverse();
        }
        for &off in &offs {
            let shifted: Vec<DVec2> = (0..=count).map(|k| part[k] + (part[(k + 1).min(count)] - part[k.saturating_sub(1)]).normalize_or_zero().perp() * off).collect();
            let l = Label { path: calmer(&shifted, 4), ..label.clone() };
            let Some(hidden) = clash(marks, page, &l) else { continue };
            let middle = ((start + count / 2) as f64 / calm.len() as f64 - 0.5).abs();
            let steep = (chord.y / chord.length()).abs();
            let cost = hidden + sharpest * 0.5 + middle * 0.4 + steep * 0.15 + if crest { 0.4 * off.abs() / reach } else { 0.0 };
            if cost < best.as_ref().map_or(1.1, |b| b.0) {
                best = Some((cost, l));
            }
        }
    }
    best.map(|b| b.1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::looks::look::Look;

    #[test]
    fn an_arc_is_as_long_as_it_says() {
        let a = Arc { middle: DVec2::new(5.0, 5.0), angle: 0.3, bend: 0.01 };
        let line: Vec<DVec2> = (-50..=50).map(|s| a.point(s as f64, 0.0)).collect();
        let long: f64 = line.windows(2).map(|p| p[0].distance(p[1])).sum();
        assert!((long - 100.0).abs() < 0.01, "{long}");
        assert!((a.point(0.0, 3.0).distance(a.middle) - 3.0).abs() < 1e-9);
    }

    #[test]
    fn letters_have_their_boxes() {
        let l = Label::new(Role::State, "Or run", &Look::atlas().letters.state, 10.0).at(DVec2::new(100.0, 50.0));
        let boxes = l.boxes();
        assert_eq!((l.text.as_str(), boxes.len()), ("OR RUN", 5));
        let middle = (boxes[0].middle.x - boxes[0].half.x + boxes[4].middle.x + boxes[4].half.x) * 0.5;
        assert!((middle - 100.0).abs() < 0.2 && (boxes[0].middle.y - 50.0).abs() < 0.5, "{middle} {}", boxes[0].middle.y);
    }
}
