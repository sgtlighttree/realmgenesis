//! People, borders and names as layers for the vector export (alive-world.md §8).

use rg_geo::DetMath;
use super::labels::{self, Boxes, upright};
use super::map::{culture_colours, religion_colours, state_colours};
use super::{Alive, Army, ArmyOf, Landmark, Notes, Place, StateArmy, What, rg_names::Kind, symbols};
use crate::World;
use crate::palette::Rgb;
use crate::vector::extract::Region;
use crate::vector::project::Projection;
use crate::vector::svg_out::Sheet;
use crate::vector::{Feature, MapLayer, Shape, Style};
use glam::{DVec2, DVec3};
use rg_realms::{BorderKind, NOBODY};
use rg_routes::RoadClass;
use rg_routes::travel::WALK_H_PER_DAY;
use rg_settle::SettlementClass;
use serde_json::json;
use std::sync::Arc;

const INK: Rgb = [58, 46, 36];
const WATER_INK: Rgb = [52, 92, 124];
const ROCK_INK: Rgb = [112, 84, 56];
const ROAD_INK: Rgb = [150, 84, 48];
const BORDER_INK: Rgb = [122, 52, 44];
const PROVINCE_INK: Rgb = [112, 102, 96];
const LANDMARK_INK: Rgb = [96, 52, 88];

fn degrees(d: DVec3) -> (f64, f64) {
    let round = |v: f64| (v.to_degrees() * 1000.0).round() / 1000.0;
    (round(d.z.clamp(-1.0, 1.0).asin_det()), round(d.y.atan2_det(d.x)))
}

fn text(a: &Alive, kind: Kind, id: u32) -> String {
    if kind == Kind::Religion {
        return a.religions.iter().find(|r| r.id.0 == id).map_or(String::new(), |r| a.religion_title(r));
    }
    a.name(kind, id).map_or(String::new(), |n| n.text.clone())
}

/// What the user wrote about a thing, as a property.
fn note_of(notes: &Notes, kind: Kind, id: u32) -> Option<(String, serde_json::Value)> {
    notes.get(&(kind, id)).map(|t| ("note".into(), json!(t)))
}

/// The land of every state, culture (`Kind::People`), religion or province (`Kind::Region`), cut at
/// the coast.
pub fn areas(a: &Alive, notes: &Notes, kind: Kind, land: Arc<Vec<Region>>) -> MapLayer {
    let r = &a.realms;
    // Paler than on the globe: names and rivers have to be readable on top.
    let pale = |c: Rgb| Some(c.map(|v| (v as f64 * 0.5 + 250.0 * 0.5).round() as u8));
    let mut features = Vec::new();
    let mut add = |borders: &rg_realms::Borders, owner: usize, id: u32, colour: Rgb, mut props: Vec<(String, serde_json::Value)>| {
        props.extend(note_of(notes, kind, id));
        let rings = borders.rings(owner as u16);
        if !rings.is_empty() {
            let shape = Shape::Area(Region { rings });
            features.push(Feature { fill: pale(colour), props, ..Feature::new(text(a, kind, id), shape) });
        }
    };
    let name = if kind == Kind::Region {
        for (k, p) in r.provinces.iter().enumerate() {
            let state = &r.states[p.state as usize];
            let props = vec![
                ("id".into(), json!(p.id.0)),
                ("seat".into(), json!(text(a, Kind::Settlement, p.id.0))),
                ("state".into(), json!(text(a, Kind::State, state.id.0))),
                ("people".into(), json!(p.people.round())),
                ("land_km2".into(), json!(p.land_km2.round())),
            ];
            add(&r.province_borders, k, p.id.0, [200, 200, 200], props);
        }
        "Provinces"
    } else if kind == Kind::People {
        for (k, (c, colour)) in r.cultures.iter().zip(culture_colours(r)).enumerate() {
            let props = vec![("id".into(), json!(c.id.0)), ("people".into(), json!(c.people.round())), ("land_km2".into(), json!(c.land_km2.round()))];
            add(&r.culture_borders, k, c.id.0, colour, props);
        }
        "Cultures"
    } else if kind == Kind::Religion {
        for (k, (r, colour)) in a.religions.iter().zip(religion_colours(a)).enumerate() {
            let mut props = vec![
                ("id".into(), json!(r.id.0)),
                ("belief".into(), json!(r.belief.words())),
                ("people".into(), json!(r.people.round())),
                ("land_km2".into(), json!(r.land_km2.round())),
            ];
            props.extend(r.id.city().map(|t| ("founded_in".into(), json!(text(a, Kind::Settlement, t)))));
            props.extend(r.parent.map(|p| ("split_from".into(), json!(text(a, kind, a.religions[p as usize].id.0)))));
            add(&a.religion_borders, k, r.id.0, colour, props);
        }
        "Religions"
    } else {
        for (k, (s, colour)) in r.states.iter().zip(state_colours(r)).enumerate() {
            let mut props = vec![
                ("id".into(), json!(s.id.0)),
                ("seat".into(), json!(text(a, Kind::Settlement, s.id.0))),
                ("people".into(), json!(s.people.round())),
                ("land_km2".into(), json!(s.land_km2.round())),
            ];
            if let Some(c) = r.cultures.get(s.culture as usize) {
                props.push(("culture".into(), json!(text(a, Kind::People, c.id.0))));
            }
            if let Some(o) = s.overlord.and_then(|o| r.states.get(o as usize)) {
                props.push(("overlord".into(), json!(text(a, Kind::State, o.id.0))));
            }
            props.extend(a.army(s.id).map(|x| ("soldiers".to_string(), json!(x.soldiers()))));
            props.extend(a.arms(s.id).map(|x| ("arms".to_string(), json!(rg_arms::blazon(&x.shown)))));
            add(&r.state_borders, k, s.id.0, colour, props);
        }
        "States"
    };
    MapLayer { within: Some(land), ..MapLayer::new(name, Style::default(), features) }
}

/// Borders between two owners, and the edges of land nobody holds, as two layers.
pub fn borders(a: &Alive, kind: Kind) -> [MapLayer; 2] {
    let r = &a.realms;
    let (lines, ids): (_, Vec<u32>) = if kind == Kind::People {
        (&r.culture_borders.lines, r.cultures.iter().map(|c| c.id.0).collect())
    } else if kind == Kind::Religion {
        (&a.religion_borders.lines, a.religions.iter().map(|r| r.id.0).collect())
    } else {
        (&r.state_borders.lines, r.states.iter().map(|s| s.id.0).collect())
    };
    let who = |o: u16| if o == NOBODY { None } else { ids.get(o as usize).map(|&id| text(a, kind, id)) };
    let layer = |name: &str, of: BorderKind, dash| {
        let style = Style { fill: None, stroke: Some(BORDER_INK), stroke_width: 1.0, dash };
        let line = |b: &rg_realms::Border| {
            let name = [who(b.left), who(b.right)].into_iter().flatten().collect::<Vec<_>>().join(" / ");
            let mut f = Feature::new(name, Shape::Line { points: b.line.clone(), closed: false });
            let sides = [b.left, b.right].map(|o| r.states.get(o as usize).map(|s| s.id));
            if let (Kind::State, [Some(p), Some(q)]) = (kind, sides) {
                f.props.extend(a.relation(p, q).map(|r| ("stance".to_string(), r.stance.word().into())));
            }
            f
        };
        MapLayer::new(name, style, lines.iter().filter(|b| b.kind == of).map(line).collect())
    };
    let what = match kind {
        Kind::People => "Culture",
        Kind::Religion => "Religion",
        _ => "State",
    };
    [layer(&format!("{what} borders"), BorderKind::Land, None), layer(&format!("{what} frontiers"), BorderKind::Frontier, Some([4.0, 3.0]))]
}

/// The lines between provinces of the same state.
pub fn province_borders(a: &Alive) -> MapLayer {
    let r = &a.realms;
    let style = Style { fill: None, stroke: Some(BORDER_INK), stroke_width: 0.6, dash: Some([0.8, 2.2]) };
    let line = |b: &rg_realms::Border| {
        let name = [b.left, b.right].map(|o| text(a, Kind::Region, r.provinces[o as usize].id.0)).join(" / ");
        Feature::new(name, Shape::Line { points: b.line.clone(), closed: false })
    };
    MapLayer::new("Province borders", style, r.inner_province_borders().map(line).collect())
}

/// Roads, trails, river boats and sea routes. Those with much trade are wider.
pub fn ways(world: &World, a: &Alive) -> [MapLayer; 4] {
    let boats = crate::river_lines::boat_lines(world);
    let r = &a.routes;
    let ends = |ends: [u32; 2]| {
        let town = |e: u32| r.knots[e as usize].town;
        let name = ends.iter().filter_map(|&e| town(e)).map(|t| text(a, Kind::Settlement, t)).collect::<Vec<_>>().join(" – ");
        (name, vec![("from".to_string(), json!(town(ends[0]))), ("to".to_string(), json!(town(ends[1])))])
    };
    let line = |points: &[DVec3], (name, mut props): (String, Vec<_>), more: Vec<(&str, serde_json::Value)>| {
        props.extend(more.into_iter().map(|(k, v)| (k.to_string(), v)));
        Feature { props, ..Feature::new(name, Shape::Line { points: points.to_vec(), closed: false }) }
    };
    let day = |d: f64| json!((d * 10.0).round() / 10.0);
    // 0..1, see `Trade`.
    let busy = |all: &[f32], k: usize| (all.get(k).copied().unwrap_or(0.0) as f64 * 1000.0).round() / 1000.0;
    let roads = |class: RoadClass, group: &str, width: f64| -> Vec<Feature> {
        let road = |(k, r): (usize, &rg_routes::Road)| {
            let busy = busy(&a.trade.roads, k);
            let more = vec![("km", json!(r.km.round())), ("days_on_foot", day(r.walk_h / WALK_H_PER_DAY)), ("trade", json!(busy))];
            Feature { group: group.into(), stroke_width: Some(width * (1.0 + busy)), ..line(&r.line, ends(r.ends), more) }
        };
        r.roads.iter().enumerate().filter(|r| r.1.class == class).map(road).collect()
    };
    let style = |stroke: Rgb, dash| Style { fill: None, stroke: Some(stroke), stroke_width: 0.4, dash };
    let mut built = roads(RoadClass::Side, "Side roads", 0.45);
    built.extend(roads(RoadClass::Main, "Main roads", 1.0));
    let ship = |(k, s): (usize, &rg_routes::SeaRoute)| {
        let busy = busy(&a.trade.sea, k);
        let mut more = vec![("km", json!(s.km.round())), ("days_out", day(s.out_days)), ("days_home", day(s.home_days)), ("trade", json!(busy))];
        more.extend((!s.river).then(|| ("ferry", json!(s.ferry))));
        Feature { stroke_width: Some(0.4 * (1.0 + 2.0 * busy)), ..line(boats.get(k).and_then(|b| b.as_ref()).unwrap_or(&s.line), ends(s.ends), more) }
    };
    let ships = |river: bool| r.sea.iter().enumerate().filter(|s| s.1.river == river).map(ship).collect();
    [
        MapLayer::new("Sea routes", style([92, 134, 166], Some([3.0, 2.5])), ships(false)),
        MapLayer::new("River boats", style([92, 134, 166], Some([1.2, 1.6])), ships(true)),
        MapLayer::new("Trails", style(ROAD_INK, Some([1.5, 1.5])), roads(RoadClass::Trail, "", 0.4)),
        MapLayer::new("Roads", style(ROAD_INK, None), built),
    ]
}

/// Every town, as a symbol. `unit` is the length of a point in units of the SVG.
pub fn towns(a: &Alive, notes: &Notes, unit: f64, km_per_pt: f64) -> MapLayer {
    let mut features: Vec<Feature> = labels::towns(a).into_iter().filter(|t| km_per_pt <= t.1.symbol_km).map(|(t, look)| {
        let state = a.state_at(t.id.cell_centre()).map(|s| text(a, Kind::State, s.id.0));
        let province = a.province_at(t.id.cell_centre()).map(|p| text(a, Kind::Region, p.id.0));
        let shape = Shape::Point { at: t.dir, size: look.size * unit, square: look.square };
        let religion = a.religion_at(t.id.cell_centre()).map(|r| a.religion_title(r));
        let market = a.market(t.id.0);
        let known_for = market.map(|m| m.sells.iter().map(|d| d.good.word()).collect::<Vec<_>>());
        let mut props = vec![
            ("id".into(), json!(t.id.0)),
            ("people".into(), json!(t.population)),
            ("seat".into(), json!(look.square)),
            ("state".into(), json!(state)),
            ("province".into(), json!(province)),
            ("religion".into(), json!(religion)),
            ("known_for".into(), json!(known_for)),
            ("trade_rank".into(), json!(market.map(|m| m.rank))),
        ];
        props.extend(a.garrison(t.id.0).map(|(_, g)| ("garrison".to_string(), json!(g.men))));
        props.extend(note_of(notes, Kind::Settlement, t.id.0));
        let group = match t.class {
            _ if look.square => "Seats",
            SettlementClass::GreatCity => "Great cities",
            SettlementClass::City => "Cities",
            SettlementClass::Town => "Towns",
            SettlementClass::SmallTown => "Small towns",
        };
        Feature { group: group.into(), props, ..Feature::new(text(a, Kind::Settlement, t.id.0), shape) }
    }).collect();
    features.reverse(); // the seats on top
    features.sort_by_key(|f| ["Small towns", "Towns", "Cities", "Great cities", "Seats"].iter().position(|g| *g == f.group));
    MapLayer::new("Towns", Style { fill: Some(INK), stroke: Some([255, 252, 240]), stroke_width: 0.5 * unit, dash: None }, features)
}

/// Landmarks as symbols, for a map of `km_per_pt`: those the app shows at that zoom. 0: all.
pub fn landmarks(a: &Alive, unit: f64, km_per_pt: f64) -> MapLayer {
    let near = |l: &&Landmark| km_per_pt <= labels::landmark(l.kind, l.by_hand).symbol_km;
    let feature = |l: &Landmark| {
        let size = labels::landmark(l.kind, l.by_hand).size * unit;
        let mut f = Feature::new(a.landmark_title(l), Shape::Symbol { at: l.at, size, parts: symbols::symbol(l.kind) });
        f.group = l.kind.word().into();
        f.props = vec![("id".into(), json!(l.key())), ("kind".into(), json!(l.kind))];
        f.props.extend([("why", &l.why), ("note", &l.note)].into_iter().filter(|t| !t.1.is_empty()).map(|(k, t)| (k.to_string(), json!(t))));
        f
    };
    let mut features: Vec<Feature> = a.sights().filter(near).map(feature).collect();
    features.sort_by(|p, q| p.group.cmp(&q.group)); // those by hand come last in the list
    MapLayer::new("Landmarks", Style { fill: Some(LANDMARK_INK), stroke: Some(LANDMARK_INK), stroke_width: 1.1 * unit, dash: None }, features)
}

/// The armies in the field, for tools that place their own symbols.
pub fn armies(a: &Alive) -> MapLayer {
    let of = |s: &StateArmy| {
        let who = text(a, Kind::State, s.state.0);
        let point = |f: &Army| {
            let mut out = Feature::new(format!("Army of {who} {}", a.army_words(f)).trim_end().to_string(), Shape::Point { at: a.army_at(f)?, size: 1.0, square: false });
            out.props = vec![("state".into(), json!(who)), ("men".into(), json!(f.men))];
            if let ArmyOf::Against(e) = f.of {
                out.props.push(("against".into(), json!(text(a, Kind::State, e.0))));
            }
            Some(out)
        };
        s.field.iter().filter_map(point).collect::<Vec<_>>()
    };
    MapLayer::new("Armies", Style::default(), a.armies.iter().flat_map(of).collect())
}

/// Seas, lakes, ranges and rivers as points, for tools that place their own labels.
pub fn places(a: &Alive, notes: &Notes) -> MapLayer {
    let point = |p: &Place| {
        let mut f = Feature::new(p.what.title(&text(a, p.what.kind(), p.id)), Shape::Point { at: p.at, size: 1.0, square: false });
        f.props = vec![("id".into(), json!(p.id)), ("kind".into(), json!(p.what)), ("area_km2".into(), json!(p.area_km2.round()))];
        if p.what == What::Mountains {
            f.props.push(("summit_m".into(), json!(p.summit_m.round())));
        }
        if p.what == What::Fjord {
            f.props.push(("depth_m".into(), json!(-p.summit_m.round())));
        }
        if let Some(q) = p.into.and_then(|i| a.nature.get(i as usize)) {
            f.props.push(("flows_into".into(), json!(q.what.title(&text(a, q.what.kind(), q.id)))));
        }
        f.props.extend(note_of(notes, p.what.kind(), p.id));
        f
    };
    MapLayer::new("Places", Style::default(), a.nature.iter().map(point).collect())
}

/// Rough width of a text in a plain sans-serif font. SVG has no way to measure one.
fn width_of(text: &str, size: f64, spacing: f64) -> f64 {
    let letter = |c: char| match c {
        'i' | 'l' | 'j' | 'I' | '\'' | ' ' | 'í' | 'ī' | 'ï' | 'î' | 't' | 'f' | 'r' => 0.33,
        'm' | 'w' | 'M' | 'W' => 0.88,
        c if c.is_uppercase() => 0.70,
        _ => 0.56,
    };
    text.chars().map(|c| letter(c) * size + spacing).sum()
}

/// One name to put on the sheet; lengths in points.
struct Writing<'a> {
    text: &'a str,
    group: &'a str,
    size: f64,
    spacing: f64,
    ink: Rgb,
}

/// Puts names on a sheet, each where nothing is yet.
struct Writer<'a> {
    sheet: &'a Sheet,
    /// Units of the SVG per point.
    unit: f64,
    km_per_pt: f64,
    boxes: Boxes,
    out: Vec<Feature>,
}

impl Writer<'_> {
    fn at(&self, d: DVec3) -> Option<DVec2> {
        self.sheet.place(d).map(|p| p / self.unit)
    }

    /// Whether the map is under all of a name: on a round or interrupted map a name isn't written
    /// across the edge.
    fn holds(&self, middle: DVec2, size: DVec2, angle: f64) -> bool {
        if !matches!(self.sheet.projection, Projection::World(_)) {
            return true;
        }
        let along = DVec2::from_angle(angle);
        let steps = (4.0 * size.x / size.y).ceil() as i32;
        (0..=steps).all(|k| {
            let on = middle + along * size.x * (k as f64 / steps as f64 - 0.5);
            [-0.5, 0.5].iter().all(|s| self.sheet.unplace((on + along.perp() * size.y * s) * self.unit).is_some())
        })
    }

    /// The stretches of a line on this map, in points.
    fn runs(&self, line: &[DVec3]) -> Vec<Vec<DVec2>> {
        if let Projection::World(_) = self.sheet.projection {
            let pieces = self.sheet.projection.line(line, false).1;
            return pieces.into_iter().map(|l| l.into_iter().map(|p| self.sheet.flat(p) / self.unit).collect()).collect();
        }
        let frame = self.boxes.frame;
        let course: Vec<Option<DVec2>> = line.iter().map(|&d| self.at(d).filter(|p| p.cmpge(frame[0]).all() && p.cmple(frame[1]).all())).collect();
        course.split(|p| p.is_none()).map(|run| run.iter().flatten().copied().collect()).collect()
    }

    /// The first of `centres` that is free.
    fn put(&mut self, w: &Writing, max_width: f64, centres: impl IntoIterator<Item = DVec2>, angle: f64) -> bool {
        let width = width_of(w.text, w.size, w.spacing);
        if w.text.is_empty() || width > max_width {
            return false;
        }
        for c in centres {
            let Some(at) = self.sheet.unplace(c * self.unit).filter(|_| self.holds(c, DVec2::new(width, w.size), angle)) else { continue };
            if self.boxes.take(c, DVec2::new(width, w.size * 1.2), angle).is_some() {
                let shape = Shape::Text { at, size: w.size * self.unit, spacing: w.spacing * self.unit, angle_deg: angle.to_degrees() };
                self.out.push(Feature { group: w.group.into(), fill: Some(w.ink), ..Feature::new(w.text, shape) });
                return true;
            }
        }
        false
    }

    fn stacked(&mut self, w: &Writing, at: DVec3, room: f64) -> bool {
        let Some(p) = self.at(at) else { return false };
        let lines = labels::lines(room, w.size).map(|k| p + DVec2::new(0.0, k * w.size * 1.3));
        self.put(w, room * 3.4, lines, 0.0)
    }
}

/// All names that fit, as on the globe at a zoom of `km_per_pt`: with states and towns, or with
/// cultures (`Kind::People`) or religions. `unit` is the length of a point in units of the SVG.
pub fn names(world: &World, a: &Alive, kind: Kind, sheet: &Sheet, unit: f64) -> MapLayer {
    let radius_km = world.params.tectonics.radius_m / 1000.0;
    let km_per_pt = sheet.km_per_unit(radius_km) * unit;
    let size = sheet.size() / unit;
    let mut w = Writer { sheet, unit, km_per_pt, boxes: Boxes { frame: [DVec2::ZERO, size], taken: Vec::new() }, out: Vec::new() };
    let with_towns = kind == Kind::State;
    let towns: Vec<_> = if with_towns { labels::towns(a) } else { Vec::new() };
    // Names keep off the symbols of towns that are large enough to have one at this scale.
    for (t, look) in towns.iter().filter(|t| km_per_pt <= t.1.symbol_km) {
        if let Some(p) = w.at(t.dir) {
            let half = DVec2::splat(look.size * 0.5 + 1.5);
            w.boxes.taken.push([p - half, p + half]);
        }
    }
    let sights: Vec<_> = a.sights().filter(|_| with_towns).map(|l| (l, labels::landmark(l.kind, l.by_hand))).collect();
    for (l, look) in sights.iter().filter(|l| km_per_pt <= l.1.symbol_km) {
        if let Some(p) = w.at(l.at) {
            let half = DVec2::splat(look.size * 0.5 + 1.0);
            w.boxes.taken.push([p - half, p + half]);
        }
    }
    let on_sheet = |d: DVec3| sheet.projection == Projection::Equirect || sheet.place(d).is_some_and(|p| p.cmpge(DVec2::ZERO).all() && p.cmple(sheet.size()).all());
    let largest = if sheet.projection.is_world() { labels::ON_WORLD_MAP } else { labels::ON_REGIONAL_MAP };
    let title = |p: &Place| p.what.title(&text(a, p.what.kind(), p.id));
    for p in a.nature.iter().filter(|p| p.what.kind() == Kind::Sea) {
        let room = p.room_km / km_per_pt;
        if let Some(size) = labels::sea_size(room, largest) {
            w.stacked(&Writing { text: &title(p).to_uppercase(), group: "Seas", size, spacing: size * 0.18, ink: WATER_INK }, p.at, room);
        }
    }
    let areas = |kind: Kind| {
        const FEW_KM: f64 = 1500.0;
        const ACROSS: f64 = 64.0;
        let long = sheet.size().max_element();
        if sheet.projection.is_world() || long * sheet.km_per_unit(radius_km) > FEW_KM {
            return labels::areas(a, kind, radius_km, on_sheet);
        }
        let step = long / ACROSS;
        let [cols, rows] = (sheet.size() / step).ceil().to_array().map(|v| v as usize + 1);
        let points: Vec<DVec3> = (0..rows * cols).filter_map(|k| sheet.unplace((DVec2::new((k % cols) as f64, (k / cols) as f64) * step).min(sheet.size()))).collect();
        labels::areas_close(a, kind, &points, rows, step * sheet.km_per_unit(radius_km))
    };
    for s in areas(kind) {
        let room = s.room_km / km_per_pt;
        if let Some(size) = labels::area_size(room, largest) {
            let group = match kind {
                Kind::People => "Cultures",
                Kind::Religion => "Religions",
                _ => "States",
            };
            // Smaller where the seat or a neighbour's name is in the way.
            let text = text(a, kind, s.id).to_uppercase();
            [1.0, 0.8, 0.65, 0.5, 0.4].iter().any(|k| w.stacked(&Writing { text: &text, group, size: (size * k).max(12.0), spacing: 0.0, ink: INK }, s.at, room));
        }
    }
    let named_towns = towns.iter().filter(|t| km_per_pt <= t.1.name_km).map(|(t, look)| (t.dir, *look, text(a, Kind::Settlement, t.id.0), "Towns", INK));
    let named_sights = sights.iter().filter(|l| km_per_pt <= l.1.name_km).map(|(l, look)| (l.at, *look, a.landmark_title(l), "Landmarks", LANDMARK_INK));
    for (at, look, name, group, ink) in named_towns.chain(named_sights) {
        let Some(p) = w.at(at) else { continue };
        let x = look.size * 0.5 + 3.0 + width_of(&name, look.font, 0.0) * 0.5;
        let y = look.size * 0.5 + 2.0 + look.font * 0.6;
        let around = [DVec2::new(x, 0.0), DVec2::new(-x, 0.0), DVec2::new(0.0, -y), DVec2::new(0.0, y)].map(|d| p + d);
        w.put(&Writing { text: &name, group, size: look.font, spacing: 0.0, ink }, f64::INFINITY, around, 0.0);
    }
    if with_towns && km_per_pt <= labels::PROVINCE_KM {
        for p in areas(Kind::Region).iter().filter(|p| a.shares_state(p.id)) {
            let room = p.room_km / km_per_pt;
            if let Some(size) = labels::province_size(room) {
                w.stacked(&Writing { text: &text(a, Kind::Region, p.id).to_uppercase(), group: "Provinces", size, spacing: size * 0.08, ink: PROVINCE_INK }, p.at, room);
            }
        }
    }
    for p in &a.nature {
        w.nature(p, &title(p));
    }
    // One group per kind. The order in a group stays.
    w.out.sort_by_key(|f| ["Seas", "Lakes", "Rivers", "Fjords", "Mountains", "Landmarks", "Towns", "Provinces", "States", "Cultures", "Religions"].iter().position(|g| *g == f.group));
    MapLayer::new("Names", Style::default(), w.out)
}

impl Writer<'_> {
    fn nature(&mut self, p: &Place, title: &str) {
        let room = p.room_km / self.km_per_pt;
        match p.what {
            What::Ocean | What::Sea | What::Bay => {}
            What::Lake => {
                let (Some(at), Some(size)) = (self.at(p.at), labels::lake_size(room)) else { return };
                let below = DVec2::new(0.0, room + size * 0.8);
                self.put(&Writing { text: title, group: "Lakes", size, spacing: 0.0, ink: WATER_INK }, f64::INFINITY, [at, at + below, at - below], 0.0);
            }
            What::Mountains => {
                let (Some(mut from), Some(mut to), Some(mut at)) = (self.at(p.line[0]), self.at(p.line[1]), self.at(p.at)) else { return };
                if let Projection::World(_) = self.sheet.projection {
                    // Cut in two by the edge of the map: along the longer part.
                    let runs = self.runs(&p.line);
                    if runs.len() > 1 {
                        let ends = |r: &Vec<DVec2>| [r[0], r[r.len() - 1]];
                        let Some(longest) = runs.iter().map(ends).max_by(|a, b| a[0].distance(a[1]).total_cmp(&b[0].distance(b[1]))) else { return };
                        [from, to] = longest;
                        at = (from + to) * 0.5;
                    }
                }
                if self.sheet.projection == Projection::Equirect {
                    to.x = labels::short_way(from.x, to.x, self.boxes.frame[1].x);
                }
                let size = labels::range_size(room);
                let side = (to - from).normalize_or(DVec2::X).perp() * size * 1.4;
                let places = [0.0, 1.0, -1.0, 2.0, -2.0].map(|k| at + side * k);
                self.put(&Writing { text: title, group: "Mountains", size, spacing: size * 0.12, ink: ROCK_INK }, from.distance(to), places, upright(to - from));
            }
            What::River | What::Fjord => {
                let shows = if p.what == What::River { labels::river_shows(p.area_km2, self.km_per_pt) } else { labels::fjord_shows(p.room_km, self.km_per_pt) };
                if !shows {
                    return;
                }
                let size = labels::RIVER_SIZE;
                let writing = Writing { text: title, group: if p.what == What::River { "Rivers" } else { "Fjords" }, size, spacing: 0.4, ink: WATER_INK };
                for run in self.runs(&p.line) {
                    for (at, along) in labels::beside(&run, width_of(title, size, 0.4) * 1.15, size) {
                        if self.put(&writing, f64::INFINITY, [at], upright(along)) {
                            return;
                        }
                    }
                }
            }
        }
    }
}

/// The name of each river that has one. `rivers`: where it ends, and its basin in km². On a
/// finer world the ends have moved a little.
pub fn river_names(world: &World, rivers: &[(DVec3, f64)]) -> Vec<Option<String>> {
    let mut out = vec![None; rivers.len()];
    let Some(a) = &world.alive else { return out };
    let reach = 120.0e3 / world.params.tectonics.radius_m;
    for p in a.nature.iter().filter(|p| p.what == What::River) {
        let mouth = p.line[p.line.len() - 1];
        let unlike = |k: usize| rivers[k].0.angle_between(mouth) / reach + (rivers[k].1.max(1.0) / p.area_km2).ln_det().abs();
        let near = (0..rivers.len()).filter(|&k| out[k].is_none() && rivers[k].0.angle_between(mouth) < reach);
        if let Some(k) = near.min_by(|&i, &j| unlike(i).total_cmp(&unlike(j))).filter(|&k| unlike(k) < 1.5) {
            out[k] = Some(text(a, Kind::River, p.id));
        }
    }
    out
}

/// The fjords that have a name, each with its mouth.
pub fn fjord_names(world: &World) -> Vec<(DVec3, String)> {
    let Some(a) = &world.alive else { return Vec::new() };
    let named = a.nature.iter().filter(|p| p.what == What::Fjord);
    named.map(|p| (p.line[p.line.len() - 1], p.what.title(&text(a, Kind::Fjord, p.id)))).collect()
}

/// Give the lakes their names.
pub fn name_lakes(a: &Alive, lakes: &mut MapLayer) {
    for p in a.nature.iter().filter(|p| p.what == What::Lake) {
        let here = |f: &&mut Feature| matches!(&f.shape, Shape::Area(r) if r.contains(p.at));
        if let Some(f) = lakes.features.iter_mut().find(here) {
            f.name = p.what.title(&text(a, Kind::Lake, p.id));
        }
    }
}

/// Who is who in the exported images (`<name>_peoples.json`): the grey level of every state,
/// culture and religion in the id maps, its colour, and what there is to know about it.
pub fn key(a: &Alive) -> serde_json::Value {
    let r = &a.realms;
    let hex = |[r, g, b]: Rgb| format!("#{r:02x}{g:02x}{b:02x}");
    let grey = |k: usize| k + 1;
    let row = |k: usize, kind, id, colour, at: DVec3, people: f64, land_km2: f64| {
        let (lat, lon) = degrees(at);
        json!({ "grey": grey(k), "id": id, "name": text(a, kind, id), "color": hex(colour), "lat": lat, "lon": lon, "people": people.round(), "land_km2": land_km2.round() })
    };
    let states: Vec<_> = r.states.iter().zip(state_colours(r)).enumerate().map(|(k, (s, c))| {
        let mut v = row(k, Kind::State, s.id.0, c, s.seat, s.people, s.land_km2);
        v["seat"] = json!(text(a, Kind::Settlement, s.id.0));
        v["culture_grey"] = json!(r.cultures.get(s.culture as usize).map(|_| grey(s.culture as usize)));
        v["overlord_grey"] = json!(s.overlord.map(|o| grey(o as usize)));
        v
    }).collect();
    let cultures: Vec<_> = r.cultures.iter().zip(culture_colours(r)).enumerate().map(|(k, (c, colour))| row(k, Kind::People, c.id.0, colour, c.hearth, c.people, c.land_km2)).collect();
    let religions: Vec<_> = a.religions.iter().zip(religion_colours(a)).enumerate().map(|(k, (r, c))| {
        let mut v = row(k, Kind::Religion, r.id.0, c, r.at, r.people, r.land_km2);
        v["belief"] = json!(r.belief.words());
        v["founded_in"] = json!(r.id.city().map(|t| text(a, Kind::Settlement, t)));
        v["split_from_grey"] = json!(r.parent.map(|p| grey(p as usize)));
        v
    }).collect();
    json!({
        "format": "realmgenesis-peoples",
        "version": 1,
        "grey": "level in the 16-bit id maps (_states_id.png, _cultures_id.png, _religions_id.png); 0 = sea or nobody's land",
        "color": "sRGB, in _states.png, _cultures.png and _religions.png",
        "religions": religions,
        "states": states,
        "cultures": cultures,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;
    use crate::export_raster::export_rasters;
    use crate::vector::project::Within;
    use crate::vector::{VectorOptions, export_vectors};

    fn json_of(text: &str) -> serde_json::Value {
        serde_json::from_str(text).unwrap()
    }

    #[test]
    fn people_are_in_the_exports() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let dir = std::env::temp_dir().join(format!("rg-atlas-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let options = VectorOptions { spacing_km: 60.0, contours_m: vec![1000.0], ..VectorOptions::default() };
        export_vectors(&w, &options, &[], &dir, "w", &|_| true).unwrap();
        export_rasters(&w, 1024, crate::clouds::Weather::default(), &dir, "w", &|_| true).unwrap();
        let read = |file: &str| std::fs::read_to_string(dir.join(file)).unwrap();

        let sights = json_of(&read("w_landmarks.geojson"));
        assert_eq!(sights["features"].as_array().unwrap().len(), a.sights().count());
        assert!(sights["features"][0]["properties"]["why"].is_string());

        // All seats have their name on the map, at most once.
        let map = read("w_map.svg");
        let great: Vec<String> = a.realms.states.iter().filter(|s| s.great).map(|s| text(a, Kind::Settlement, s.id.0)).collect();
        let there = great.iter().filter(|n| map.contains(&format!(">{n}</text>"))).count();
        assert!(!great.is_empty() && there * 10 >= great.len() * 8, "{there} of {} seats", great.len());
        assert!(map.contains("<g id=\"Landmarks\"") && map.contains("stroke-dasharray") && read("w_cultures.svg").contains("data-name=\"Culture borders\""));

        // GeoJSON: as many states and towns as there are, and the land the simulation gave them.
        let json = |file: &str| -> serde_json::Value { json_of(&read(file)) };
        assert_eq!(json("w_towns.geojson")["features"].as_array().unwrap().len(), a.society.settlements.len());
        let ways: usize = ["w_roads.geojson", "w_trails.geojson", "w_river-boats.geojson", "w_sea-routes.geojson"].iter().map(|f| json(f)["features"].as_array().unwrap().len()).sum();
        assert_eq!(ways, a.routes.lines().count());
        assert!(map.contains("data-name=\"Main roads\"") && json("w_gazetteer.json")["places"].as_array().unwrap().len() == a.society.settlements.len());
        let states = json("w_states.geojson");
        assert_eq!(states["features"].as_array().unwrap().len(), a.realms.states.len());
        // The soldiers of a state are the same in every file.
        let field: Vec<u64> = json("w_armies.geojson")["features"].as_array().unwrap().iter().map(|f| f["properties"]["men"].as_u64().unwrap()).collect();
        let all: u64 = states["features"].as_array().unwrap().iter().map(|f| f["properties"]["soldiers"].as_u64().unwrap()).sum();
        let garrisons: u64 = json("w_towns.geojson")["features"].as_array().unwrap().iter().filter_map(|f| f["properties"]["garrison"].as_u64()).sum();
        assert_eq!(all, field.iter().sum::<u64>() + garrisons + a.armies.iter().map(|x| x.posts as u64).sum::<u64>());
        let book = json("w_gazetteer.json");
        assert_eq!(book["states"].as_array().unwrap().iter().map(|s| s["soldiers"].as_u64().unwrap()).sum::<u64>(), all);
        assert_eq!(book["states"].as_array().unwrap().iter().filter_map(|s| s["armies"].as_array()).map(Vec::len).sum::<usize>(), field.len());
        assert!(states["features"][0]["properties"]["arms"].is_string());
        assert!(read("w_religions.svg").contains("data-name=\"Religion borders\""));
        assert_eq!(json("w_peoples.json")["religions"].as_array().unwrap().len(), a.religions.len());
        assert!(json("w_towns.geojson")["features"][0]["properties"]["religion"].is_string());
        for file in [&states, &json("w_cultures.geojson"), &json("w_religions.geojson")] {
            for f in file["features"].as_array().unwrap() {
                let g = &f["geometry"];
                let polygons = if g["type"] == "Polygon" { vec![&g["coordinates"]] } else { g["coordinates"].as_array().unwrap().iter().collect() };
                for polygon in polygons {
                    let rings: Vec<Vec<DVec2>> = polygon.as_array().unwrap().iter().map(crate::vector::geojson::tests::numbers).collect();
                    let open: Vec<_> = rings.iter().map(|r| r[1..].to_vec()).collect();
                    assert_eq!(crate::vector::project::tests::crossings(&open.iter().collect::<Vec<_>>()), 0, "{}", f["properties"]["name"]);
                    for r in &open {
                        assert!((0..r.len()).all(|k| r[k] != r[(k + 2) % r.len()]), "there and back again");
                        // A border can leave the edge at a shallow angle, so real corners can be close to
                        // it. Rounding leaves one a few steps of 0.00001 degrees from a corner on it.
                        let on_edge: Vec<_> = r.iter().filter(|p| p.x.abs() == 180.0).collect();
                        let beside = |p: &&DVec2| p.x.abs() < 180.0 && p.x.abs() > 179.99995 && on_edge.iter().any(|q| p.distance(**q) < 0.0005);
                        assert_eq!(r.iter().find(beside), None, "beside the edge of the map");
                    }
                }
            }
        }

        // The same share of the globe in the id map, the cut outlines and the simulation.
        let decoder = png::Decoder::new(std::io::BufReader::new(std::fs::File::open(dir.join("w_states_id.png")).unwrap()));
        let mut reader = decoder.read_info().unwrap();
        let mut bytes = vec![0; reader.output_buffer_size().unwrap()];
        reader.next_frame(&mut bytes).unwrap();
        let mut pixels = vec![0.0f64; a.realms.states.len() + 1];
        for (k, v) in bytes.as_chunks::<2>().0.iter().enumerate() {
            pixels[u16::from_be_bytes(*v) as usize] += crate::layers::lat_of_row((k / 1024) as u32, 512).cos_det();
        }
        let km2 = 2.0 * std::f64::consts::PI.powi_det(2) / (1024.0 * 512.0) * (w.params.tectonics.radius_m / 1000.0).powi_det(2);
        let world = crate::vector::world_layers(&w, &options);
        let land: Vec<Region> = world[0].features.iter().filter_map(|f| if let Shape::Area(r) = &f.shape { Some(r.clone()) } else { None }).collect();
        let layer = areas(a, &Notes::new(), Kind::State, Arc::new(land));
        let within = Within::new(&layer, &Projection::Equirect);
        let (mut all, mut off) = (0.0, [0.0; 2]);
        for (k, f) in layer.features.iter().enumerate() {
            let Shape::Area(r) = &f.shape else { panic!() };
            let flat = within.cut(Projection::Equirect.region(r));
            let vector = crate::vector::project::tests::area_on_sphere(&flat) * (w.params.tectonics.radius_m / 1000.0).powi_det(2);
            let raster = pixels[k + 1] * km2;
            all += raster;
            off[0] += (vector - raster).abs();
            off[1] += (a.realms.states[k].land_km2 - raster).abs();
        }
        println!("{all:.0} km² of states; outlines differ by {:.0}, cells by {:.0}", off[0], off[1]);
        assert!(off[0] < 0.02 * all && off[1] < 0.15 * all, "{off:?} of {all}");
        assert_eq!(json("w_peoples.json")["states"][0]["name"], text(a, Kind::State, a.realms.states[0].id.0));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
