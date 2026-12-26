//! Names of seas, lakes, mountain ranges, rivers and fjords on the planet (alive-world.md §7), and what
//! their card says.

use super::people::{Label, Names, Screen, Spot, point_of, pos_of, thousands};
use super::people_card::{Card, link};
use crate::people_edits::Thing;
use egui::{Align2, Color32, Pos2, Shape, Stroke, Vec2};
use glam::DVec2;
use rg_pipeline::alive::labels;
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
        let Some((p, room, strength)) = screen.place(m.thing, m.at, m.room_km) else { continue };
        let Some(size) = labels::sea_size(room as f64, labels::ON_SCREEN).map(|s| s as f32) else { continue };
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
                let (Some(p), Some(size)) = (screen.at(m.at), labels::lake_size(room as f64)) else { continue };
                let below = Vec2::new(0.0, room + 3.0);
                let places = [(p, Align2::CENTER_CENTER), (p + below, Align2::CENTER_TOP), (p - below, Align2::CENTER_BOTTOM)];
                names.put(&label(size as f32, 0.0, WATER_INK), f32::INFINITY, &places);
            }
            What::Mountains => {
                let ends = (screen.at(m.line[0]), screen.at(m.line[1]), screen.at(m.at));
                let (Some(mut a), Some(mut b), Some(p)) = ends else { continue };
                // Cut in two by the map: along the part with the middle.
                match (screen.parted(m.line[0], m.at), screen.parted(m.at, m.line[1])) {
                    (false, false) => {}
                    (true, false) => a = p + (p - b),
                    (false, true) => b = p + (p - a),
                    (true, true) => continue,
                }
                if let Some(around) = screen.around() {
                    b.x = labels::short_way(a.x as f64, b.x as f64, around) as f32;
                }
                let size = labels::range_size(room as f64) as f32;
                let label = label(size, size * 0.12, ROCK_INK);
                let side = (b - a).normalized().rot90() * size * 1.4;
                names.put_turned(&label, a.distance(b), b - a, &[p, p + side, p - side, p + side * 2.0, p - side * 2.0]);
            }
            What::River if labels::river_shows(m.basin_km2, km_per_pt) => along_river(names, screen, m, &label(labels::RIVER_SIZE as f32, 0.4, WATER_INK)),
            What::Fjord if labels::fjord_shows(m.room_km, km_per_pt) => along_river(names, screen, m, &label(labels::RIVER_SIZE as f32, 0.4, WATER_INK)),
            What::River | What::Fjord => {}
        }
    }
}

/// Written beside the straightest stretch that is long enough for the name.
fn along_river(names: &mut Names, screen: &Screen, m: &NatureMark, label: &Label) {
    let width = names.width(label) as f64 * 1.15;
    let shown = |s: Spot| screen.at(s).filter(|p| screen.rect.contains(*p) && screen.strength(s) > 0.3);
    let course: Vec<Option<Pos2>> = (0..m.line.len()).map(|k| shown(m.line[k]).filter(|_| k == 0 || !screen.parted(m.line[k - 1], m.line[k]))).collect();
    for run in course.split(|p| p.is_none()) {
        let run: Vec<DVec2> = run.iter().flatten().map(|&p| point_of(p)).collect();
        for (at, along) in labels::beside(&run, width, label.size as f64) {
            if names.put_turned(label, f32::INFINITY, Vec2::new(along.x as f32, along.y as f32), &[pos_of(at)]) {
                return;
            }
        }
    }
}

/// The selected river or fjord, over its course.
pub fn draw_course(painter: &egui::Painter, screen: &Screen, m: &NatureMark, ink: Color32) {
    if !matches!(m.what, What::River | What::Fjord) {
        return;
    }
    for run in screen.runs(&m.line) {
        painter.add(Shape::line(run, Stroke::new(2.2, ink)));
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
        What::Fjord => format!("{km} km long · {} m deep", thousands(-p.summit_m)),
        _ => area,
    });
    let link_to = |q: &Place| (plain_title(a, q), Thing { kind: q.what.kind(), id: q.id });
    if let Some(q) = p.into.and_then(|i| a.nature.get(i as usize)) {
        card.links.push((if p.what == What::Fjord { "Arm of" } else { "Flows into" }, vec![link_to(q)]));
    }
    let rivers = a.nature.iter().filter(|q| q.into == Some(at as u16)).map(link_to).collect();
    let word = match p.what {
        What::River => "Joined by",
        What::Fjord => "Arms",
        _ => "Rivers",
    };
    card.links.push((word, rivers));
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
        Some(What::Fjord) => "Fjord",
        None => "",
    }
}
