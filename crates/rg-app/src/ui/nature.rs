//! Names of seas, lakes, mountain ranges and rivers on the planet (alive-world.md §7), and what
//! their card says.

use super::people::{Label, Names, Screen, Spot, thousands};
use super::people_card::{Card, link};
use crate::people_edits::Thing;
use egui::{Align2, Color32, Pos2, Shape, Stroke, Vec2};
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::{Alive, Place, What};
use rg_terrain::TerrainSampler;

const WATER_INK: Color32 = Color32::from_rgb(190, 222, 246);
const ROCK_INK: Color32 = Color32::from_rgb(236, 216, 190);

pub struct NatureMark {
    pub thing: Thing,
    pub what: What,
    pub name: String,
    at: Spot,
    room_km: f64,
    line: Vec<Spot>,
    basin_km2: f64,
}

pub fn marks(a: &Alive, terrain: &TerrainSampler) -> Vec<NatureMark> {
    let mark = |p: &Place| {
        let thing = Thing { kind: p.what.kind(), id: p.id };
        let line = p.line.iter().map(|&d| Spot::on(terrain, d)).collect();
        NatureMark { thing, what: p.what, name: title(a, p), at: Spot::on(terrain, p.at), room_km: p.room_km, line, basin_km2: p.area_km2 }
    };
    a.nature.iter().map(mark).collect()
}

/// As written on the map.
pub fn title(a: &Alive, p: &Place) -> String {
    match p.what {
        What::Ocean | What::Sea | What::Bay => plain_title(a, p).to_uppercase(),
        _ => plain_title(a, p),
    }
}

/// As written in a sentence: "Vailol Ocean".
pub fn plain_title(a: &Alive, p: &Place) -> String {
    p.what.title(a.name(p.what.kind(), p.id).map_or("", |n| &n.text))
}

/// Seas come before states and towns, the rest after them.
pub fn draw_seas(names: &mut Names, screen: &Screen, marks: &[NatureMark]) {
    for m in marks.iter().filter(|m| m.thing.kind == Kind::Sea) {
        let Some((p, room, strength)) = screen.place(m.thing, m.at, m.room_km).filter(|p| p.1 >= 14.0) else { continue };
        let size = (room * 0.16).clamp(11.0, 22.0);
        let up = Vec2::new(0.0, size * 1.4);
        let places: Vec<_> = [0.0, -1.0, 1.0, -2.0, 2.0].map(|k| (p + up * k, Align2::CENTER_CENTER)).into();
        let label = Label { thing: m.thing, text: &m.name, size, spacing: size * 0.18, ink: WATER_INK, strength };
        names.put(&label, room * 3.2, &places);
    }
}

pub fn draw_rest(names: &mut Names, screen: &Screen, marks: &[NatureMark], km_per_pt: f64) {
    for m in marks {
        let label = |size: f32, spacing, ink| Label { thing: m.thing, text: &m.name, size, spacing, ink, strength: screen.strength(m.at) };
        let room = (m.room_km / km_per_pt) as f32;
        match m.what {
            What::Ocean | What::Sea | What::Bay => {}
            What::Lake => {
                let Some(p) = screen.at(m.at).filter(|_| room >= 7.0) else { continue };
                let below = Vec2::new(0.0, room + 3.0);
                let places = [(p, Align2::CENTER_CENTER), (p + below, Align2::CENTER_TOP), (p - below, Align2::CENTER_BOTTOM)];
                names.put(&label((room * 0.3).clamp(11.0, 16.0), 0.0, WATER_INK), f32::INFINITY, &places);
            }
            What::Mountains => {
                let ends = (screen.at(m.line[0]), screen.at(m.line[1]), screen.at(m.at));
                let (Some(a), Some(b), Some(p)) = ends else { continue };
                let size = (room * 0.09).clamp(11.0, 17.0);
                let label = label(size, size * 0.12, ROCK_INK);
                let side = (b - a).normalized().rot90() * size * 1.4;
                names.put_turned(&label, a.distance(b), b - a, &[p, p + side, p - side, p + side * 2.0, p - side * 2.0]);
            }
            // Large rivers from far away, small ones from close by.
            What::River if km_per_pt < m.basin_km2.sqrt() / 150.0 => along_river(names, screen, m, &label(11.0, 0.4, WATER_INK)),
            What::River => {}
        }
    }
}

/// Written beside the straightest stretch that is long enough for the name.
fn along_river(names: &mut Names, screen: &Screen, m: &NatureMark, label: &Label) {
    let width = names.width(label) * 1.15;
    let mut found: Vec<(f32, Pos2, Vec2)> = Vec::new();
    let course: Vec<Option<Pos2>> = m.line.iter().map(|&s| screen.at(s).filter(|p| screen.rect.contains(*p) && screen.strength(s) > 0.3)).collect();
    for run in course.split(|p| p.is_none()) {
        let run: Vec<Pos2> = run.iter().flatten().copied().collect();
        let mut end = 0;
        for start in 0..run.len() {
            while end < run.len() && run[start].distance(run[end]) < width {
                end += 1;
            }
            let Some(&b) = run.get(end) else { break };
            let a = run[start];
            // On the map, a river across the seam would jump a whole world.
            if a.distance(b) > width * 2.0 {
                continue;
            }
            let along = (b - a).normalized();
            // The side that is up on the screen.
            let up = if along.x < 0.0 { along.rot90() } else { -along.rot90() };
            let off = run[start..=end].iter().map(|&p| (p - a).dot(up));
            let (low, high) = off.fold((0.0f32, 0.0f32), |(l, h), o| (l.min(o), h.max(o)));
            found.push((high - low, a + (b - a) * 0.5 + up * (high + label.size * 0.75), along));
        }
    }
    found.sort_by(|p, q| p.0.total_cmp(&q.0));
    for (bend, at, along) in found.into_iter().take(6) {
        if bend < label.size * 2.0 && names.put_turned(label, f32::INFINITY, along, &[at]) {
            return;
        }
    }
}

/// The selected river, over its course.
pub fn draw_course(painter: &egui::Painter, screen: &Screen, m: &NatureMark, ink: Color32) {
    if m.what != What::River {
        return;
    }
    let half = screen.rect.width() * 0.5;
    let points: Vec<Option<Pos2>> = m.line.iter().map(|&s| screen.at(s)).collect();
    for pair in points.windows(2) {
        if let [Some(a), Some(b)] = pair
            && (a.x - b.x).abs() < half
        {
            painter.add(Shape::line_segment([*a, *b], Stroke::new(2.2, ink)));
        }
    }
}

/// The lines and links of the card.
pub fn describe(a: &Alive, thing: Thing, radius_km: f64, card: &mut Card) -> Option<()> {
    let at = a.nature.iter().position(|p| p.what.kind() == thing.kind && p.id == thing.id)?;
    let p = &a.nature[at];
    let area = format!("{} km²", thousands(p.area_km2));
    let km = thousands(p.line.windows(2).map(|q| q[0].angle_between(q[1])).sum::<f64>() * radius_km);
    card.lines.push(match p.what {
        What::River => format!("{km} km long · drains {area}"),
        What::Mountains => format!("{km} km long · up to {} m", thousands(p.summit_m)),
        _ => area,
    });
    let link_to = |q: &Place| (plain_title(a, q), Thing { kind: q.what.kind(), id: q.id });
    if let Some(q) = p.into.and_then(|i| a.nature.get(i as usize)) {
        card.links.push(("Flows into", vec![link_to(q)]));
    }
    let rivers = a.nature.iter().filter(|q| q.into == Some(at as u16)).map(link_to).collect();
    card.links.push((if p.what == What::River { "Joined by" } else { "Rivers" }, rivers));
    card.links.push(("Named by the", vec![link(a, Kind::People, p.culture)]));
    Some(())
}

/// Heading of the card.
pub fn word(a: Option<&Alive>, thing: Thing) -> &'static str {
    match a.and_then(|a| a.nature.iter().find(|p| p.what.kind() == thing.kind && p.id == thing.id)).map(|p| p.what) {
        Some(What::Ocean) => "Ocean",
        Some(What::Sea) => "Sea",
        Some(What::Bay) => "Bay",
        Some(What::Lake) => "Lake",
        Some(What::River) => "River",
        Some(What::Mountains) => "Mountains",
        None => "",
    }
}
