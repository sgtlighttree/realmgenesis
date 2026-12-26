//! What makes a page a finished map: title, scale, legend, compass, frame and degrees.

use super::MapPlan;
use super::draw::{Used, town_mark, write_drawing};
use super::look::{Compass, FrameStyle, Lettering, Line, Look, Rgb, Towns};
use super::marks::{self, Box, Marks};
use super::names::{Label, Role};
use super::out::{Out, filled, pen};
use super::page::Page;
use super::pen::{Dice, Path, arc, num};
use super::survey::Survey;
use super::symbols::{Kind, Shape, draw};
use crate::vector::svg_out::color;
use glam::DVec2;
use rg_geo::DetMath;

const PAD: f64 = 11.0;
const ROW: f64 = 13.5;
const COLUMN: f64 = 84.0;
const GRID_ROW: f64 = 12.0;

/// The box with title, scale and legend.
#[derive(Clone)]
pub struct Panel {
    from: DVec2,
    to: DVec2,
    title: Label,
    subtitle: Option<Label>,
    /// The title stands above the map, not in the box.
    title_above: bool,
    columns: usize,
}

fn text(style: &Lettering, text: &str, size: f64) -> Label {
    Label::new(Role::Town, text, style, size)
}

/// A legend has at most this many lines: symbols, borders, roads, towns.
fn most_items(plan: &MapPlan) -> usize {
    if !plan.legend { 0 } else if plan.look.symbols.is_some() { 12 } else { 8 }
}

impl Panel {
    /// With the colors of this look.
    pub fn colored(&self, look: &Look) -> Self {
        let mut p = self.clone();
        p.title.style.color = look.letters.title.color;
        if let Some(s) = &mut p.subtitle {
            s.style.color = look.letters.small.color;
        }
        p
    }

    /// Find the corner where the box hides the least land, and take it.
    pub fn new(plan: &MapPlan, page: &Page, ground: &Survey, marks: &mut Marks) -> Self {
        let letters = &plan.look.letters;
        let world = page.is_world();
        let columns = if world { 5 } else { 2 };
        let mut title = text(&letters.title, &plan.title, if world { 30.0 } else { 23.0 });
        let room = page.map[1].x - page.map[0].x;
        let widest = if world { room * 0.9 } else { room * 0.3 };
        let shrink = (widest / title.width()).min(1.0);
        title.size *= shrink;
        title.spacing *= shrink;
        let subtitle = (!plan.subtitle.is_empty()).then(|| text(&letters.small, &plan.subtitle, 9.5));
        let inside = title.width().max(subtitle.as_ref().map_or(0.0, |s| s.width()));
        let w = if world { columns as f64 * COLUMN } else { inside.max(if plan.legend { columns as f64 * COLUMN } else { 110.0 }) } + 2.0 * PAD;
        let head = if world { 0.0 } else { title.size * 1.05 + if subtitle.is_some() { 13.0 } else { 0.0 } };
        let rows = most_items(plan).div_ceil(columns) as f64;
        let grid = if plan.grid.is_some() && !world { GRID_ROW } else { 0.0 };
        let h = head + grid + if plan.scale { 27.0 } else { 0.0 } + rows * ROW + if rows > 0.0 { 4.0 } else { 0.0 } + 2.0 * PAD;
        let size = DVec2::new(w, h);
        let from = if world {
            DVec2::new((page.size.x - w) * 0.5, (page.map[1].y + 26.0).min(page.size.y - h - 6.0))
        } else {
            let (lo, hi) = (page.map[0] + 13.0, page.map[1] - size - 13.0);
            let corners = [lo, DVec2::new(hi.x, lo.y), DVec2::new(lo.x, hi.y), hi];
            let hides = |c: DVec2| {
                let b = Box::upright(c + size * 0.5, size);
                let (land, all) = b.points().fold((0, 0), |(l, n), p| (l + ground.is_land(p) as u32, n + 1));
                land as f64 / all as f64
            };
            corners.into_iter().map(|c| (hides(c), c)).min_by(|a, b| a.0.total_cmp(&b.0)).map_or(lo, |c| c.1)
        };
        let to = from + size;
        if !world {
            marks.fill(&Box::upright(from + size * 0.5, size).wider(3.0), marks::BOX);
        }
        Self { from, to, title, subtitle, title_above: world, columns }
    }
}

/// A ring moved outwards by `by`, corners kept sharp.
fn grown(ring: &[DVec2], by: f64) -> Vec<DVec2> {
    if by == 0.0 {
        return ring.to_vec();
    }
    // Only the corners: next to one that points inwards, other points on a straight side would
    // move past it.
    let mut points: Vec<DVec2> = Vec::new();
    for (k, &p) in ring.iter().enumerate() {
        let next = ring[(k + 1) % ring.len()];
        let before = points.last().copied().unwrap_or(ring[ring.len() - 1]);
        let turn = (p - before).normalize_or_zero().perp_dot((next - p).normalize_or_zero());
        if turn.abs() > 1e-4 && p.distance(before) > 0.5 {
            points.push(p);
        }
    }
    let n = points.len();
    let around = (0..n).map(|k| points[k].perp_dot(points[(k + 1) % n])).sum::<f64>().signum();
    let outwards = |a: DVec2, b: DVec2| -(b - a).normalize_or_zero().perp() * around;
    (0..n)
        .map(|k| {
            let (before, p, next) = (points[(k + n - 1) % n], points[k], points[(k + 1) % n]);
            let (u, v) = (outwards(before, p), outwards(p, next));
            p + (u + v) * (by / (1.0 + u.dot(v)).max(0.2))
        })
        .collect()
}

fn rectangle(from: DVec2, to: DVec2) -> [DVec2; 4] {
    [from, DVec2::new(to.x, from.y), to, DVec2::new(from.x, to.y)]
}

pub fn finish(plan: &MapPlan, page: &Page, ground: &Survey, mut panel: Panel, used: &Used, marks: &mut Marks, out: &mut Out) -> Result<(), String> {
    let look = &plan.look;
    let ink = look.frame_ink;
    let items = items(plan, page, used);
    // The box was made for the longest legend. Without the empty rows it stays in its corner.
    let empty = ROW * (most_items(plan).div_ceil(panel.columns) - items.len().div_ceil(panel.columns)) as f64;
    if panel.from.y > page.size.y * 0.4 && !panel.title_above { panel.from.y += empty } else { panel.to.y -= empty }
    let panel = &panel;
    let everything = |from: DVec2, to: DVec2, grow: f64| rectangle(from - grow, to + grow);

    if plan.compass && page.north_is_up() && let Some(at) = quiet_place(page, ground, marks) {
        out.layer("Compass");
        compass(plan, at, out);
        out.end();
    }

    // Paper all around covers what reaches over the edge of the map.
    out.layer("Margin");
    let mut cover = Path::default();
    cover.polygon(&everything(DVec2::ZERO, page.size, 0.0));
    match &page.edge {
        Some(edge) => cover.polygon(edge),
        None => cover.polygon(&rectangle(page.map[0], page.map[1])),
    }
    out.path(&cover, &format!("{} fill-rule=\"evenodd\"", filled(look.paper)));
    out.end();

    out.layer("Frame");
    let [a, b] = page.map;
    let boxed = |out: &mut Out, grow: f64, width: f64| {
        let mut p = Path::default();
        match &page.edge {
            // Around the narrow gaps of an interrupted map there is room for one line only.
            Some(_) if grow > 0.0 && page.interrupted() => return,
            Some(edge) => p.polygon(&grown(edge, grow)),
            None => p.polygon(&everything(a, b, grow)),
        }
        out.path(&p, &pen(&Line::new(ink, width)).replace("linejoin=\"round\"", "linejoin=\"miter\"").replace("linecap=\"round\"", "linecap=\"butt\""));
    };
    match look.frame {
        FrameStyle::Lines => {
            boxed(out, 0.0, 0.7);
            boxed(out, 4.6, 2.6);
        }
        FrameStyle::Degrees => {
            boxed(out, 0.0, 0.6);
            boxed(out, 5.0, 0.6);
            if page.edge.is_none() {
                degrees(plan, page, out);
            }
        }
        FrameStyle::Ornate => {
            boxed(out, 0.0, 0.9);
            boxed(out, 3.0, 0.45);
            boxed(out, 9.5, 2.2);
            if page.edge.is_none() {
                ornaments(a, b, ink, out);
            }
        }
    }
    out.end();

    out.layer("Title and legend");
    if panel.title_above {
        let middle = DVec2::new(page.size.x * 0.5, (page.map[0].y - 14.0) * 0.5 + 2.0);
        out.label(&panel.title.clone().at(middle), None);
        if let Some(s) = &panel.subtitle {
            out.label(&s.clone().at(middle + DVec2::new(0.0, panel.title.size * 0.75)), None);
        }
    } else {
        let mut p = Path::default();
        p.polygon(&rectangle(panel.from, panel.to));
        out.path(&p, &format!("{} stroke=\"{}\" stroke-width=\"1.1\"", filled(look.paper), color(ink)));
        let mut p = Path::default();
        p.polygon(&rectangle(panel.from + 3.0, panel.to - 3.0));
        out.path(&p, &pen(&Line::new(ink, 0.4)));
    }
    let middle = (panel.from.x + panel.to.x) * 0.5;
    let mut y = panel.from.y + PAD;
    if !panel.title_above {
        out.label(&panel.title.clone().at(DVec2::new(middle, y + panel.title.size * 0.42)), None);
        y += panel.title.size * 1.05;
        if let Some(s) = &panel.subtitle {
            out.label(&s.clone().at(DVec2::new(middle, y + 4.0)), None);
            y += 13.0;
        }
    }
    if let Some(grid) = plan.grid.filter(|_| !page.is_world()) {
        out.label(&text(&look.letters.small, &grid.legend(), 8.4).at(DVec2::new(middle, y + 5.0)), None);
        y += GRID_ROW;
    }
    if plan.scale {
        scale_bar(plan, page, DVec2::new(middle, y + 13.0), out);
        y += 27.0;
    }
    if plan.legend {
        y += 4.0;
        legend(plan, &items, panel, y, out);
    }
    out.end();
    if look.age > 0.0 {
        out.layer("Old paper");
        old_paper(page, look.age, out)?;
        out.end();
    }
    Ok(())
}

/// Where a compass hides nothing: out at sea if there is room, else on empty land.
fn quiet_place(page: &Page, ground: &Survey, marks: &mut Marks) -> Option<DVec2> {
    let size = DVec2::splat(78.0);
    let (lo, hi) = (page.map[0] + size * 0.5 + 12.0, page.map[1] - size * 0.5 - 12.0);
    let taken = marks::BOX | marks::NAME | marks::TOWN | marks::PEAK | marks::HILL | marks::COAST;
    let mut best: Option<(f64, DVec2)> = None;
    for k in 0..24 * 16 {
        let p = lo + (hi - lo) * DVec2::new((k % 24) as f64 / 23.0, (k / 24) as f64 / 15.0);
        let b = Box::upright(p, size);
        if ground.is_land(p) || marks.meets(&b, taken) {
            continue;
        }
        // Towards the edges, where the eye expects it.
        let edge = ((p - page.map[0]).min(page.map[1] - p)).min_element();
        if best.is_none_or(|b| edge < b.0) {
            best = Some((edge, p));
        }
    }
    let at = best?.1;
    marks.fill(&Box::upright(at, size), marks::BOX);
    Some(at)
}

fn compass(plan: &MapPlan, at: DVec2, out: &mut Out) {
    let look = &plan.look;
    let ink = look.frame_ink;
    let on = |deg: f64, r: f64| {
        let (s, c) = deg.to_radians().sin_cos_det();
        at + DVec2::new(s, -c) * r
    };
    let north = |out: &mut Out, r: f64| out.label(&text(&look.letters.title, "N", 11.0).at(on(0.0, r)), None);
    if look.compass == Compass::Plain {
        let mut dark = Path::default();
        dark.polygon(&[on(0.0, 22.0), on(0.0, -6.0), on(150.0, 16.0)]);
        let mut light = Path::default();
        light.polygon(&[on(0.0, 22.0), on(0.0, -6.0), on(210.0, 16.0)]);
        out.path(&dark, &filled(ink));
        out.path(&light, &format!("fill=\"#ffffff\" stroke=\"{}\" stroke-width=\"0.6\"", color(ink)));
        return north(out, 28.0);
    }
    for (r, w) in [(17.0, 0.5), (18.6, 0.9), (6.5, 0.4)] {
        out.text.push_str(&format!("<circle cx=\"{}\" cy=\"{}\" r=\"{}\" {}/>\n", num(at.x), num(at.y), num(r), pen(&Line::new(ink, w))));
    }
    // The small points first; the four large ones lie on top.
    let (mut dark, mut light) = (Path::default(), Path::default());
    for (first, every, long, waist) in [(22.5, 45.0, 17.0, 4.2), (45.0, 90.0, 21.0, 5.2), (0.0, 90.0, 30.0, 6.6)] {
        let n = (360.0 / every) as usize;
        for k in 0..n {
            let d = first + every * k as f64;
            let tip = on(d, long);
            let turn = if every < 60.0 { 22.5 } else { 45.0 };
            light.polygon(&[at, on(d - turn, waist), tip]);
            dark.polygon(&[at, tip, on(d + turn, waist)]);
        }
        out.path(&light, &format!("{} stroke=\"{}\" stroke-width=\"0.45\" stroke-linejoin=\"round\"", filled(look.land), color(ink)));
        out.path(&dark, &format!("{} stroke=\"{}\" stroke-width=\"0.45\" stroke-linejoin=\"round\"", filled(ink), color(ink)));
        (dark, light) = (Path::default(), Path::default());
    }
    north(out, 36.5);
}

/// A round length: 1, 2 or 5 and noughts.
fn round_km(most: f64) -> f64 {
    let ten = 10f64.powi_det(most.log10_det().floor() as i32);
    [5.0, 2.0, 1.0].map(|k| k * ten).into_iter().find(|&v| v <= most).unwrap_or(ten)
}

fn scale_bar(plan: &MapPlan, page: &Page, middle: DVec2, out: &mut Out) {
    let look = &plan.look;
    let ink = look.frame_ink;
    let km = round_km(110.0 * page.km_per_pt);
    let long = km / page.km_per_pt;
    let from = middle - DVec2::new(long * 0.5, 0.0);
    let (mut dark, mut all) = (Path::default(), Path::default());
    for k in 0..4 {
        let a = from + DVec2::new(long * k as f64 / 4.0, 0.0);
        let piece = rectangle(a, a + DVec2::new(long / 4.0, 3.2));
        if k % 2 == 0 { &mut dark } else { &mut all }.polygon(&piece);
    }
    out.path(&all, &format!("fill=\"#ffffff\" stroke=\"{}\" stroke-width=\"0.5\"", color(ink)));
    out.path(&dark, &format!("{} stroke=\"{}\" stroke-width=\"0.5\"", filled(ink), color(ink)));
    for (share, words) in [(0.0, "0".to_string()), (0.5, num(km * 0.5)), (1.0, format!("{} km", num(km)))] {
        out.label(&text(&look.letters.small, &words, 7.4).at(from + DVec2::new(long * share, -5.4)), None);
    }
    if page.is_world() {
        out.label(&text(&look.letters.small, page.scale_holds(), 6.4).at(middle + DVec2::new(0.0, 9.5)), None);
    }
}

enum Item {
    Symbol(Kind),
    Line(Line, &'static str),
    Mark(u8, bool, &'static str),
}

/// Only what is on this map.
fn items(plan: &MapPlan, page: &Page, used: &Used) -> Vec<Item> {
    let look = &plan.look;
    if !plan.legend {
        return Vec::new();
    }
    let mut items = match look.towns {
        Towns::Drawn => vec![Item::Symbol(Kind::Castle), Item::Symbol(Kind::Town(3)), Item::Symbol(Kind::Town(2)), Item::Symbol(Kind::Town(1))],
        Towns::Marks => vec![Item::Mark(2, true, "Seat of a state"), Item::Mark(3, false, "Great city"), Item::Mark(2, false, "City"), Item::Mark(1, false, "Town")],
    };
    if page.km_per_pt > 4.5 {
        items.pop(); // no small ones
    }
    items.extend(used.symbols.iter().map(|&k| Item::Symbol(k)));
    if used.borders {
        items.push(Item::Line(look.state_border.clone(), "Border"));
    }
    if used.roads {
        items.push(Item::Line(look.road.clone(), "Road"));
    }
    if used.ships {
        items.push(Item::Line(look.sea_route.clone(), "Sea route"));
    }
    items.truncate(most_items(plan));
    items
}

fn legend(plan: &MapPlan, items: &[Item], panel: &Panel, top: f64, out: &mut Out) {
    let look = &plan.look;
    if items.is_empty() {
        return;
    }
    let rows = items.len().div_ceil(panel.columns);
    let left = (panel.from.x + panel.to.x - COLUMN * panel.columns as f64) * 0.5;
    for (k, item) in items.iter().enumerate() {
        let at = DVec2::new(left + COLUMN * (k / rows) as f64, top + ROW * ((k % rows) as f64 + 0.5));
        let middle = at + DVec2::new(10.0, 0.0);
        let words = match item {
            Item::Symbol(kind) => {
                if let Some(style) = &look.symbols {
                    let (w, h) = match kind {
                        Kind::Mountain | Kind::Volcano => (16.0, 11.0),
                        Kind::Hill => (13.0, 5.2),
                        Kind::Broadleaf | Kind::Conifer | Kind::Jungle => (8.5, 10.0),
                        Kind::Swamp => (12.0, 6.0),
                        Kind::Dune => (15.0, 5.0),
                        Kind::Grass => (7.0, 5.0),
                        Kind::Town(3) | Kind::Castle => (15.0, 9.5),
                        Kind::Town(_) => (12.0, 9.0),
                    };
                    let mut dice = Dice::new(4, k as i64, 0);
                    let d = draw(*kind, middle + DVec2::new(0.0, h * 0.5), Shape { size: w, height: h, line: style.pen * 0.75 }, &mut dice);
                    write_drawing(out, &d, *kind, style);
                }
                kind.words()
            }
            Item::Line(line, words) => {
                let mut p = Path::default();
                p.lines(&[middle - DVec2::new(8.5, 0.0), middle + DVec2::new(8.5, 0.0)]);
                out.path(&p, &pen(line));
                words
            }
            Item::Mark(class, seat, words) => {
                out.text.push_str(&town_mark(middle, [1.5, 1.9, 2.4, 3.0][*class as usize], *class, *seat, look.town_ink));
                words
            }
        };
        let l = text(&look.letters.small, words, 7.8);
        let x = at.x + 23.0 + l.width() * 0.5;
        out.label(&l.at(DVec2::new(x, at.y)), None);
    }
}

/// Corners for the frame: a square on its tip in a ring, with leaves along both sides.
fn ornaments(a: DVec2, b: DVec2, ink: Rgb, out: &mut Out) {
    let mut p = Path::default();
    for (corner, dx, dy) in [(a, 1.0, 1.0), (DVec2::new(b.x, a.y), -1.0, 1.0), (b, -1.0, -1.0), (DVec2::new(a.x, b.y), 1.0, -1.0)] {
        // The middle of the band between the lines.
        let c = corner - DVec2::new(dx, dy) * 6.2;
        for r in [2.2, 0.0] {
            if r > 0.0 {
                p.polygon(&[c + DVec2::new(0.0, -r), c + DVec2::new(r, 0.0), c + DVec2::new(0.0, r), c + DVec2::new(-r, 0.0)]);
            }
        }
        for (along, across) in [(DVec2::new(dx, 0.0), DVec2::new(0.0, dy)), (DVec2::new(0.0, dy), DVec2::new(dx, 0.0))] {
            for k in 0..7 {
                let from = c + along * (5.0 + 7.0 * k as f64);
                let size = 1.0 - 0.1 * k as f64;
                for side in [-1.0, 1.0] {
                    let leaf = [from, from + along * 2.6 * size + across * side * 1.9 * size, from + along * 5.6 * size + across * side * 0.6 * size];
                    p.stroke(&leaf, super::pen::both_ends(1.1 * size));
                }
            }
        }
    }
    out.path(&p, &filled(ink));
    // A small quarter ring inside each corner.
    let mut q = Path::default();
    for (corner, from) in [(a, 0.0), (DVec2::new(b.x, a.y), 90.0), (b, 180.0), (DVec2::new(a.x, b.y), 270.0)] {
        q.curve(&arc(corner, DVec2::splat(11.0), from, from + 90.0, 6));
    }
    out.path(&q, &pen(&Line::new(ink, 0.7)));
}

/// Degrees between two lines, so that five to nine of them cross the map.
fn degree_step(page: &Page) -> f64 {
    let across = (page.map[1].x - page.map[0].x) * page.km_per_pt / 111.0;
    [0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 30.0].into_iter().find(|s| across / s < 13.0).unwrap_or(30.0)
}

fn degrees_at(page: &Page, p: DVec2) -> DVec2 {
    let d = page.unbent(p);
    DVec2::new(d.y.atan2_det(d.x).to_degrees(), d.z.clamp(-1.0, 1.0).asin_det().to_degrees())
}

/// The lines of latitude and longitude, as they run on the map.
pub fn degree_lines(page: &Page) -> Vec<Vec<DVec2>> {
    let step = degree_step(page);
    let dir = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
    let mut lines = Vec::new();
    let mut lon = -180.0 + if page.is_world() && page.edge.is_none() { step } else { 0.0 };
    while lon < 180.0 {
        lines.push((0..=170).map(|k| dir(-85.0 + k as f64, lon)).collect::<Vec<_>>());
        lon += step;
    }
    let mut lat = -90.0 + step;
    while lat < 89.9 {
        // (Not exactly on the edge of a map that ends at a round number.)
        let beside = if page.edge.is_some() { 1e-7 } else { 0.0 };
        lines.push((0..=360).map(|k| dir(lat + beside, -179.99 + 359.98 * k as f64 / 360.0)).collect());
        lat += step;
    }
    lines.iter().flat_map(|l| page.sheet.projection.line(l, false).1).map(|l| l.into_iter().map(|p| page.sheet.flat(p) + page.map[0]).collect()).collect()
}

/// Dark and light pieces between the two lines of the frame, and the degrees outside.
fn degrees(plan: &MapPlan, page: &Page, out: &mut Out) {
    let look = &plan.look;
    let step = degree_step(page);
    let [a, b] = page.map;
    let sides = [(a, DVec2::X, b.x - a.x, -DVec2::Y, 0), (DVec2::new(a.x, b.y), DVec2::X, b.x - a.x, DVec2::Y, 0), (a, DVec2::Y, b.y - a.y, -DVec2::X, 1), (DVec2::new(b.x, a.y), DVec2::Y, b.y - a.y, DVec2::X, 1)];
    let mut dark = Path::default();
    let mut labels = Vec::new();
    for (from, along, long, outward, axis) in sides {
        let n = long.ceil() as usize * 2;
        let at = |k: usize| from + along * long * k as f64 / n as f64;
        let value = |k: usize| degrees_at(page, at(k) + outward * -0.01)[axis];
        let cell = |v: f64| (v / step).floor();
        let mut start = 0;
        let mut before = value(0);
        for k in 1..=n {
            let v = value(k);
            // At 180° it jumps to the other side of the world.
            if cell(v) == cell(before) && k < n {
                before = v;
                continue;
            }
            if cell(before).rem_euclid(2.0) == 0.0 {
                dark.polygon(&[at(start) + outward * 1.4, at(k) + outward * 1.4, at(k) + outward * 3.6, at(start) + outward * 3.6]);
            }
            if k < n {
                let line = cell(v).max(cell(before)) * step;
                let line = if (v - before).abs() > 180.0 { 180.0 } else { line };
                let half = if axis == 0 { ["E", "W"] } else { ["N", "S"] };
                let letter = if line == 0.0 || line.abs() == 180.0 && axis == 0 { "" } else if line > 0.0 { half[0] } else { half[1] };
                let l = text(&look.letters.small, &format!("{}°{letter}", num(line.abs())), 6.6);
                let off = if axis == 0 { 11.0 } else { 8.5 + l.width() * 0.5 };
                labels.push(l.at(at(k) + outward * off));
            }
            (start, before) = (k, v);
        }
    }
    out.path(&dark, &filled(look.frame_ink));
    labels.iter().for_each(|l| out.label(l, None));
}

/// Stains, fibres and brown edges, as a picture that lies on the page like a glaze.
fn old_paper(page: &Page, age: f64, out: &mut Out) -> Result<(), String> {
    let [w, h] = (page.size / 1.5).ceil().to_array().map(|v| v as usize);
    let noise = |x: f64, y: f64, long: f64, salt: u32| rg_noise::gradient3(glam::DVec3::new(x / long, y / long, 0.5), salt);
    let mut rgba = Vec::with_capacity(w * h * 4);
    for k in 0..w * h {
        let (x, y) = ((k % w) as f64, (k / w) as f64);
        let edge = x.min(y).min(w as f64 - 1.0 - x).min(h as f64 - 1.0 - y);
        let clouds = noise(x, y, 130.0, 1) + 0.6 * noise(x, y, 47.0, 2) + 0.35 * noise(x, y, 17.0, 3);
        let fibre = 0.5 * noise(x, y * 3.0, 6.0, 4) + 0.5 * noise(x, y, 2.3, 5);
        let burnt = (1.0 - (edge + 9.0 * noise(x, y, 30.0, 6)) / 42.0).clamp(0.0, 1.0);
        let a = 0.09 + 0.15 * clouds + 0.055 * fibre + 0.42 * burnt * burnt;
        rgba.extend([112, 70, 28, ((a * age).clamp(0.0, 0.6) * 255.0) as u8]);
    }
    out.picture("Stains", &rgba, w, DVec2::ZERO, page.size)
}

#[cfg(test)]
mod tests {
    use glam::DVec2;

    #[test]
    fn a_frame_around_a_notch() {
        // A square with a notch in its top, as between two sides of the die, with extra points.
        let ring = [[0.0, 0.0], [50.0, 0.0], [100.0, 0.0], [100.0, 100.0], [51.0, 11.8], [50.0, 10.0], [49.0, 11.8], [0.0, 100.0]].map(DVec2::from);
        let out = super::grown(&ring, 5.0);
        assert!(out.contains(&DVec2::new(-5.0, -5.0)), "{out:?}");
        assert!(out.iter().any(|p| p.x == 50.0 && p.y > 15.0 && p.y < 25.0), "{out:?}");
        assert!(out.iter().all(|p| p.x == 50.0 || (p.x - 50.0).abs() > 45.0), "a point went past the notch: {out:?}");
    }

    #[test]
    fn scales_are_round() {
        assert_eq!([7.0, 23.0, 99.0, 100.0, 0.7].map(super::round_km), [5.0, 20.0, 50.0, 100.0, 0.5]);
    }
}
