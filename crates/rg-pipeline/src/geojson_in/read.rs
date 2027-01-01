//! Reading the file: its text, its coordinates, and what each feature is.

use super::words::{self, NAMES, PEOPLE, Shape, Sort};
use super::{Area, Found, LonLat, Mark, NamedPlace, Polygon, River, Town};
use serde::de::{Deserializer, SeqAccess, Visitor};
use serde::Deserialize;
use serde_json::{Map, Value};

/// More than this doesn't fit into memory with a world beside it.
const LARGEST: usize = 256 << 20;

/// Anything GeoJSON has at its top: a collection, a feature or a bare geometry.
#[derive(Deserialize)]
struct Top {
    #[serde(rename = "type", default)]
    kind: String,
    #[serde(default)]
    name: Value,
    crs: Option<Value>,
    /// Azgaar writes `null` for a river without a course.
    features: Option<Vec<Option<Feature>>>,
    geometry: Option<Geometry>,
    properties: Option<Map<String, Value>>,
    coordinates: Option<Coords>,
    geometries: Option<Vec<Geometry>>,
}

#[derive(Deserialize)]
struct Feature {
    geometry: Option<Geometry>,
    properties: Option<Map<String, Value>>,
}

#[derive(Deserialize)]
struct Geometry {
    #[serde(rename = "type", default)]
    kind: String,
    coordinates: Option<Coords>,
    geometries: Option<Vec<Geometry>>,
}

/// Nested lists down to a position. Read straight from the text: as `Value`s, a file of 100 MB
/// would take gigabytes.
enum Coords {
    At(LonLat),
    List(Vec<Coords>),
}

impl<'de> Deserialize<'de> for Coords {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        /// What stands in a list: a number or another list.
        enum Item {
            Number(f64),
            Coords(Coords),
        }
        impl<'de> Deserialize<'de> for Item {
            fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                struct I;
                impl<'de> Visitor<'de> for I {
                    type Value = Item;
                    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                        f.write_str("a number or a list")
                    }
                    fn visit_f64<E>(self, v: f64) -> Result<Item, E> {
                        Ok(Item::Number(v))
                    }
                    fn visit_i64<E>(self, v: i64) -> Result<Item, E> {
                        Ok(Item::Number(v as f64))
                    }
                    fn visit_u64<E>(self, v: u64) -> Result<Item, E> {
                        Ok(Item::Number(v as f64))
                    }
                    // JavaScript writes a number that isn't one as null.
                    fn visit_unit<E>(self) -> Result<Item, E> {
                        Ok(Item::Number(f64::NAN))
                    }
                    fn visit_seq<A: SeqAccess<'de>>(self, a: A) -> Result<Item, A::Error> {
                        V.visit_seq(a).map(Item::Coords)
                    }
                }
                d.deserialize_any(I)
            }
        }
        impl<'de> Visitor<'de> for V {
            type Value = Coords;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a list of coordinates")
            }
            fn visit_seq<A: SeqAccess<'de>>(self, mut a: A) -> Result<Coords, A::Error> {
                let (mut at, mut numbers, mut list) = ([f64::NAN; 2], 0, Vec::new());
                while let Some(item) = a.next_element()? {
                    match item {
                        Item::Number(v) => {
                            // A third number is a height; nothing here uses it.
                            if numbers < 2 {
                                at[numbers] = v;
                            }
                            numbers += 1;
                        }
                        Item::Coords(c) => list.push(c),
                    }
                }
                Ok(if numbers > 0 { Coords::At(at) } else { Coords::List(list) })
            }
        }
        d.deserialize_seq(V)
    }
}

/// What is in the file. `file_name` helps to tell what it holds ("world_towns.geojson"). The error
/// is a sentence for the user.
pub fn read(bytes: &[u8], file_name: &str) -> Result<Found, String> {
    if bytes.len() > LARGEST {
        return Err(format!("This file has {} MB. {} MB is the most that can be read.", bytes.len() >> 20, LARGEST >> 20));
    }
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
    let top: Top = serde_json::from_slice(bytes).map_err(|e| format!("This isn't a GeoJSON file, or it is damaged ({e})."))?;
    check_crs(top.crs.as_ref())?;
    let layer = top.name.as_str().unwrap_or_default().to_string();
    let features = match top.kind.as_str() {
        "FeatureCollection" => top.features.ok_or("This GeoJSON file has no list of features.")?,
        "Feature" => vec![Some(Feature { geometry: top.geometry, properties: top.properties })],
        "Point" | "MultiPoint" | "LineString" | "MultiLineString" | "Polygon" | "MultiPolygon" | "GeometryCollection" => {
            vec![Some(Feature { geometry: Some(Geometry { kind: top.kind, coordinates: top.coordinates, geometries: top.geometries }), properties: None })]
        }
        "Topology" => return Err("This is a TopoJSON file. Save it as GeoJSON first.".into()),
        _ => return Err("This is JSON, but not GeoJSON. From Azgaar's Fantasy Map Generator, take the files under \"Export to GeoJSON\".".into()),
    };
    let stem = file_name.rsplit(['/', '\\']).next().unwrap_or_default();
    let stem = stem.rsplit_once('.').map_or(stem, |s| s.0);
    let mut r = Reader { layer: &layer, stem, found: Found::default(), good: 0, off_globe: 0 };
    let mut empty = 0;
    for f in features {
        match f.map(|f| (f.geometry, f.properties.unwrap_or_default())) {
            Some((Some(g), props)) => r.geometry(g, &props),
            _ => empty += 1,
        }
    }
    let mut found = r.found;
    if r.off_globe > 0 && r.good == 0 {
        return Err("The coordinates in this file aren't longitudes and latitudes in degrees; they may be meters or pixels. Save it again in WGS 84 (EPSG:4326).".into());
    }
    found.leave_out("Things off the globe", "Longitudes go from -180 to 180 and latitudes from -90 to 90.", r.off_globe);
    found.leave_out("Things without a place", "The file has no coordinates for them.", empty);
    Ok(found)
}

/// Only longitude and latitude. (Newer files have no `crs` at all: then it is always that.)
fn check_crs(crs: Option<&Value>) -> Result<(), String> {
    let Some(crs) = crs.filter(|c| !c.is_null()) else { return Ok(()) };
    let name = crs["properties"]["name"].as_str().unwrap_or("one that isn't named");
    let plain = name.to_uppercase();
    if plain.contains("CRS84") || plain.ends_with(":4326") || plain.ends_with("/4326") || plain == "WGS 84" || plain == "WGS84" {
        return Ok(());
    }
    Err(format!("This file has other coordinates than longitude and latitude ({name}). Save it again in WGS 84 (EPSG:4326). In QGIS: right-click the layer, Export, Save Features As, and choose that CRS."))
}

struct Reader<'a> {
    layer: &'a str,
    stem: &'a str,
    found: Found,
    /// Shapes with good coordinates, and with bad ones.
    good: usize,
    off_globe: usize,
}

impl Reader<'_> {
    fn geometry(&mut self, g: Geometry, props: &Map<String, Value>) {
        if let Some(parts) = g.geometries {
            return parts.into_iter().for_each(|g| self.geometry(g, props));
        }
        // All parts of a "Multi" shape are one thing: a state with its islands.
        let (many, kind) = match g.kind.strip_prefix("Multi") {
            Some(k) => (true, k.to_string()),
            None => (false, g.kind.clone()),
        };
        let parts = match (g.coordinates, many) {
            (Some(Coords::List(parts)), true) => parts,
            (Some(c), false) => vec![c],
            _ => Vec::new(),
        };
        let count = parts.len();
        let bad = match kind.as_str() {
            "Polygon" => {
                let parts: Vec<Polygon> = parts.into_iter().filter_map(polygon).collect();
                let good = parts.len();
                if good > 0 {
                    self.area(parts, props);
                }
                count - good
            }
            "LineString" => {
                let lines: Vec<Vec<LonLat>> = parts.into_iter().filter_map(|c| line(c, false)).filter(|l| l.len() > 1).collect();
                let good = lines.len();
                for l in lines {
                    self.line(l, props);
                }
                count - good
            }
            "Point" => {
                let points: Vec<LonLat> = parts.into_iter().filter_map(|c| if let Coords::At(p) = c { on_globe(p) } else { None }).collect();
                for p in &points {
                    self.point(*p, props);
                }
                count - points.len()
            }
            _ => return self.found.leave_out("Shapes of an unknown kind", "GeoJSON has no such shape.", 1),
        };
        if count == 0 {
            self.found.leave_out("Things without a place", "The file has no coordinates for them.", 1);
        }
        self.good += count - bad;
        self.off_globe += bad;
    }

    fn sort(&self, props: &Map<String, Value>, shape: Shape) -> Option<Sort> {
        words::sort(props, self.layer, self.stem, shape)
    }

    fn area(&mut self, parts: Vec<Polygon>, props: &Map<String, Value>) {
        let area = |parts| Area {
            name: words::text(props, &NAMES),
            parts,
            seat_id: words::number(props, &["id"]).filter(|n| *n >= 0.0 && n.fract() == 0.0 && *n < u32::MAX as f64).map(|n| n as u32),
            seat: words::text(props, &["seat", "capital"]),
            depth_m: words::number(props, &["depth_m", "depth"]).filter(|d| *d > 0.0),
        };
        match self.sort(props, Shape::Area) {
            Some(Sort::Land) => self.found.land.extend(parts),
            None => {
                self.found.guessed_land += 1;
                self.found.land.extend(parts);
            }
            Some(Sort::Sea) => self.found.leave_out("Areas of sea", "The sea is where no land is.", 1),
            Some(Sort::Lake) => self.found.lakes.push(area(parts)),
            Some(Sort::State) => self.found.states.push(area(parts)),
            Some(Sort::No(what, why)) => self.found.leave_out(what, why, 1),
            Some(_) => self.found.leave_out("Areas", "The world takes things of their kind only as points.", 1),
        }
    }

    fn line(&mut self, line: Vec<LonLat>, props: &Map<String, Value>) {
        match self.sort(props, Shape::Line) {
            Some(Sort::River) => self.found.rivers.push(River { name: words::text(props, &NAMES), line }),
            Some(Sort::No(what, why)) => self.found.leave_out(what, why, 1),
            _ => self.found.leave_out("Lines", "The file doesn't say what they are. Lines that are rivers need the word in the file's name or in a column \"type\".", 1),
        }
    }

    fn point(&mut self, at: LonLat, props: &Map<String, Value>) {
        let name = words::text(props, &NAMES);
        match self.sort(props, Shape::Point) {
            Some(Sort::Town) => self.found.towns.push(Town {
                name,
                at,
                people: words::number(props, &PEOPLE).filter(|n| *n >= 1.0).map(|n| n.min(1e8) as u32),
                capital: words::is_true(props, &["capital", "seat"]),
            }),
            Some(Sort::Mark(kind)) => self.found.landmarks.push(Mark { name, at, kind, note: plain(&words::text(props, &["note", "description", "legend"])) }),
            Some(Sort::Name(_)) if name.is_empty() => self.found.leave_out("Points", "They have neither a name nor a kind.", 1),
            Some(Sort::Name(kind)) => {
                let id = words::number(props, &["id"]).filter(|n| *n >= 0.0 && *n < u32::MAX as f64).map(|n| n as u32);
                self.found.names.push(NamedPlace { name, at, kind, id });
            }
            Some(Sort::No(what, why)) => self.found.leave_out(what, why, 1),
            _ => self.found.leave_out("Points", "They have neither a name nor a kind.", 1),
        }
    }
}

/// Azgaar's notes are HTML.
fn plain(text: &str) -> String {
    let mut out = String::new();
    let mut in_tag = false;
    for c in text.chars() {
        match c {
            '<' => in_tag = true,
            '>' if in_tag => {
                in_tag = false;
                out.push(' ');
            }
            _ if !in_tag => out.push(c),
            _ => {}
        }
    }
    let text = if in_tag { text.to_string() } else { out }; // "a < b" is no tag
    text.replace("&nbsp;", " ").replace("&amp;", "&").split_whitespace().collect::<Vec<_>>().join(" ").chars().take(2000).collect()
}

/// A little beyond the pole is rounding. Programs that don't cut at 180° count on, or back.
fn on_globe(p: LonLat) -> Option<LonLat> {
    (p[0].abs() <= 360.0 && p[1].abs() <= 90.0 + 1e-6).then(|| [p[0], p[1].clamp(-90.0, 90.0)])
}

/// A line whose longitudes go on where it crosses 180°. `None` if a place is off the globe.
fn line(c: Coords, closed: bool) -> Option<Vec<LonLat>> {
    let Coords::List(list) = c else { return None };
    let mut out: Vec<LonLat> = Vec::with_capacity(list.len());
    for c in list {
        let Coords::At(p) = c else { return None };
        let mut p = on_globe(p)?;
        if let Some(last) = out.last() {
            // Along a pole, or from edge to edge of the map, a long step is meant as it stands:
            // the outline was cut there.
            let at_pole = p[1].abs() > 89.999 && last[1].abs() > 89.999;
            let edge = |lon: f64| (lon.abs() - 180.0).abs() < 1e-9;
            if !at_pole && !(edge(p[0]) && edge(last[0])) {
                while p[0] - last[0] > 180.0 {
                    p[0] -= 360.0;
                }
                while p[0] - last[0] < -180.0 {
                    p[0] += 360.0;
                }
            }
            if p == *last {
                continue;
            }
        }
        out.push(p);
    }
    if closed {
        let (first, last) = (*out.first()?, *out.last()?);
        let turns = last[0] - first[0];
        if out.len() > 1 && turns.abs() < 1e-9 && first[1] == last[1] {
            out.pop();
        } else if (turns.abs() - 360.0).abs() < 1e-6 && first[1] == last[1] {
            // It goes once around the planet: a pole lies inside. Close it along that edge.
            let mean = out.iter().map(|p| p[1]).sum::<f64>() / out.len() as f64;
            let pole = if mean < 0.0 { -90.0 } else { 90.0 };
            out.push([last[0], pole]);
            out.push([first[0], pole]);
        }
    }
    Some(out)
}

fn polygon(c: Coords) -> Option<Polygon> {
    let Coords::List(rings) = c else { return None };
    let rings: Option<Vec<Vec<LonLat>>> = rings.into_iter().map(|r| line(r, true)).collect();
    let mut rings = rings?;
    let outer = rings.first()?;
    if outer.len() < 3 {
        return None;
    }
    // A hole may have been written on the other side of 180° from its outline.
    let middle = |r: &[LonLat]| r.iter().map(|p| p[0]).sum::<f64>() / r.len().max(1) as f64;
    let at = middle(outer);
    for hole in &mut rings[1..] {
        let turns = ((at - middle(hole)) / 360.0).round();
        hole.iter_mut().for_each(|p| p[0] += 360.0 * turns);
    }
    Some(rings)
}
