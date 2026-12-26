//! What can be asked about a world. Everything with a name comes from the gazetteer, made once when
//! the world is opened, so an agent and a printed gazetteer never disagree.

use glam::DVec3;
use rg_geo::{CubeField, DetMath};
use rg_pipeline::alive::gazetteer::{bearing_deg, degrees, gazetteer, round};
use rg_pipeline::alive::{climate_words, Alive, Scope, What};
use rg_pipeline::layers::{dir, ClimateSample};
use rg_pipeline::{koppen_code, World};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use std::collections::BTreeMap;

/// The lists of the gazetteer.
const LISTS: [&str; 7] = ["places", "states", "provinces", "cultures", "religions", "features", "landmarks"];

/// A place. Give exactly one of: `lat` and `lon`; `id`; `name`; `picture` with `x` and `y`.
/// `km` and `towards` then go that far from it.
#[derive(Clone, Debug, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Spot {
    /// Degrees, north is positive.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lat: Option<f64>,
    /// Degrees, east is positive.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lon: Option<f64>,
    /// Something in the world, such as "settlement:1234" or "river:88". From `find`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub id: Option<String>,
    /// The name of something. Refused if two things have it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// The number of a picture that `look` has made, with the pixel `x`, `y` in it (from the top
    /// left corner).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub picture: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub x: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub y: Option<f64>,
    /// So many km away from there, in the direction `towards`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub km: Option<f64>,
    /// Degrees clockwise from north: 90 is east.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub towards: Option<f64>,
}

/// What to look for. All that is given has to fit.
#[derive(Clone, Debug, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Search {
    /// Part of the name, accents and capitals don't matter.
    pub name: Option<String>,
    /// "town" (of any size), "state", "province", "culture", "religion", "river", "lake", "sea" (also
    /// oceans and bays), "mountains", "fjord", "landmark", or one kind of landmark, such as "volcano".
    pub kind: Option<String>,
    /// In this state, province, culture or religion (an id from `find`). For towns, provinces and
    /// landmarks.
    pub inside: Option<String>,
    /// Sorted by distance from here to the nearest point of each: a state's border, a sea's shore,
    /// a river's course. 0 is inside. Without it the largest come first.
    pub near: Option<Spot>,
    /// Not further from `near` than this.
    pub within_km: Option<f64>,
    /// Towns with at least so many people.
    pub min_population: Option<u32>,
    /// Only ports: "sea", "lake" or "river".
    pub port: Option<String>,
    /// How many at most. 20 if not given, 100 is the limit.
    pub limit: Option<usize>,
}

struct Entry {
    list: &'static str,
    /// The name without accents, in small letters.
    plain: String,
    /// Where it is on a map: a town, the middle of a sea, the seat of a state.
    dir: Option<DVec3>,
    extent: Extent,
    value: Value,
}

/// How far a thing reaches, for distances to it.
enum Extent {
    Point,
    /// A river's course, a fjord's, the crest of a range.
    Line(Vec<DVec3>),
    /// The cells with this number in one of the world's fields.
    Area(Field, u16),
}

#[derive(Clone, Copy, PartialEq)]
enum Field {
    State,
    Province,
    Culture,
    Religion,
    Water,
}

impl Field {
    fn of(self, a: &Alive) -> &CubeField<u16> {
        match self {
            Field::State => &a.realms.state,
            Field::Province => &a.realms.province,
            Field::Culture => &a.realms.culture,
            Field::Religion => &a.religion,
            Field::Water => &a.water,
        }
    }
}

/// Distances from one place to everything.
struct Distances<'a> {
    from: DVec3,
    radius_km: f64,
    alive: &'a Alive,
    /// The nearest cell of each number, worked out when first asked for.
    areas: std::cell::RefCell<BTreeMap<u8, Vec<DVec3>>>,
}

impl Distances<'_> {
    fn nearest(&self, e: &Entry) -> Option<DVec3> {
        match &e.extent {
            Extent::Point => e.dir,
            Extent::Line(line) => nearest_on(line, self.from),
            Extent::Area(field, number) => {
                let cells = field.of(self.alive);
                if cells.nearest(self.from) == *number {
                    return Some(self.from);
                }
                let mut areas = self.areas.borrow_mut();
                let nearest = areas.entry(*field as u8).or_insert_with(|| nearest_cells(cells, self.from));
                nearest.get(*number as usize).copied().filter(|d| *d != DVec3::ZERO)
            }
        }
    }

    /// Kilometres, and the bearing if it isn't here.
    fn to(&self, e: &Entry) -> Option<(f64, Option<f64>)> {
        let to = self.nearest(e)?;
        let km = self.from.angle_between(to) * self.radius_km;
        Some((km, (km >= 1.0).then(|| bearing_deg(self.from, to))))
    }
}

/// For each number in a field, the nearest cell that has it (zero if none does).
fn nearest_cells(cells: &CubeField<u16>, from: DVec3) -> Vec<DVec3> {
    let mut best: Vec<DVec3> = Vec::new();
    for (k, _, _, _, d) in cells.iter_samples() {
        let v = cells.data[k] as usize;
        if v == u16::MAX as usize {
            continue;
        }
        if v >= best.len() {
            best.resize(v + 1, DVec3::ZERO);
        }
        if best[v] == DVec3::ZERO || d.dot(from) > best[v].dot(from) {
            best[v] = d;
        }
    }
    best
}

/// The nearest point of a line.
fn nearest_on(line: &[DVec3], p: DVec3) -> Option<DVec3> {
    let on = |a: DVec3, b: DVec3| {
        let way = b - a;
        let t = if way == DVec3::ZERO { 0.0 } else { ((p - a).dot(way) / way.length_squared()).clamp(0.0, 1.0) };
        (a + way * t).normalize()
    };
    let points = line.first().map(|&a| on(a, a)).into_iter().chain(line.windows(2).map(|w| on(w[0], w[1])));
    points.max_by(|a, b| a.dot(p).total_cmp(&b.dot(p)))
}

/// Everything with a name in a world.
pub struct Index {
    entries: Vec<Entry>,
    /// Why there is nothing here, for the agent.
    pub empty: Option<String>,
    /// Which cells are sea (1) and land (0).
    sea: CubeField<u16>,
    /// The planet's fjords as they are drawn: points with half their width, m.
    fjords: Vec<Vec<(DVec3, f64)>>,
    by_id: BTreeMap<String, usize>,
    pub modes: Value,
}

/// Small letters without accents, for searching.
fn plain(name: &str) -> String {
    name.to_lowercase()
        .chars()
        .map(|c| match c {
            'à'..='å' | 'ā' | 'ă' | 'ą' => 'a',
            'ç' | 'ć' | 'č' => 'c',
            'è'..='ë' | 'ē' | 'ĕ' | 'ė' | 'ę' | 'ě' => 'e',
            'ì'..='ï' | 'ī' | 'ĭ' | 'į' | 'ı' => 'i',
            'ñ' | 'ń' | 'ň' => 'n',
            'ò'..='ö' | 'ø' | 'ō' | 'ŏ' | 'ő' => 'o',
            'š' | 'ś' | 'ş' | 'ș' => 's',
            'ù'..='ü' | 'ū' | 'ŭ' | 'ů' | 'ű' => 'u',
            'ý' | 'ÿ' => 'y',
            'ž' | 'ź' | 'ż' => 'z',
            c => c,
        })
        .filter(|c| c.is_alphanumeric() || *c == ' ')
        .collect()
}

/// The place `km` away from `p` in a direction.
fn go(p: DVec3, km: f64, towards_deg: f64, radius_km: f64) -> DVec3 {
    let east = DVec3::Z.cross(p).normalize_or(DVec3::X);
    let (s, c) = towards_deg.to_radians().sin_cos_det();
    let way = east * s + p.cross(east) * c;
    let angle = km / radius_km;
    p * angle.cos_det() + way * angle.sin_det()
}

/// What of the world a thing with this id covers.
fn extent(a: &Alive, id: &str) -> Extent {
    let Some((kind, Ok(n))) = id.split_once(':').map(|(kind, n)| (kind, n.parse::<u32>())) else { return Extent::Point };
    let area = |field: Field, at: Option<usize>| at.map_or(Extent::Point, |k| Extent::Area(field, k as u16));
    let what = match kind {
        "state" => return area(Field::State, a.realms.states.iter().position(|s| s.id.0 == n)),
        "province" => return area(Field::Province, a.realms.provinces.iter().position(|p| p.id.0 == n)),
        "culture" => return area(Field::Culture, a.realms.cultures.iter().position(|c| c.id.0 == n)),
        "religion" => return area(Field::Religion, a.religions.iter().position(|r| r.id.0 == n)),
        "ocean" => What::Ocean,
        "sea" => What::Sea,
        "bay" => What::Bay,
        "lake" => What::Lake,
        "river" => What::River,
        "mountains" => What::Mountains,
        "fjord" => What::Fjord,
        _ => return Extent::Point,
    };
    let Some(k) = a.nature.iter().position(|p| p.what == what && p.id == n) else { return Extent::Point };
    match what {
        What::Ocean | What::Sea | What::Bay | What::Lake => Extent::Area(Field::Water, k as u16),
        _ if a.nature[k].line.is_empty() => Extent::Point,
        // The two ends of a range are far apart: its crest follows the planet between them.
        What::Mountains => Extent::Line((0..=16).map(|t| a.nature[k].line[0].lerp(a.nature[k].line[a.nature[k].line.len() - 1], t as f64 / 16.0).normalize()).collect()),
        _ => Extent::Line(a.nature[k].line.clone()),
    }
}

impl Index {
    /// An empty world (nobody lives there yet) has an empty index.
    pub fn new(world: &World) -> Self {
        let height_m = &world.tectonics.height_m;
        let mut out = Self { entries: Vec::new(), empty: None, sea: CubeField { res: height_m.res, data: height_m.data.iter().map(|&h| (h <= 0.0) as u16).collect() }, fjords: Vec::new(), by_id: BTreeMap::new(), modes: Value::Null };
        if let Some(hydrology) = &world.hydrology {
            let lines = rg_pipeline::fjords::fjord_lines(hydrology, &rg_pipeline::terrain_sampler(world), 3);
            // The first and last point are guides.
            out.fjords = lines.iter().map(|(_, line)| line[1..line.len() - 1].iter().map(|p| (p.dir, p.half_m)).collect()).collect();
        }
        let Some(a) = &world.alive else {
            out.empty = Some("nobody lives in this world yet, so nothing has a name; `look` and `at` work".into());
            return out;
        };
        let read = gazetteer(world, Scope::World, 0.0).and_then(|text| serde_json::from_str::<Map<String, Value>>(&text).map_err(|e| e.to_string()));
        let Ok(mut all) = read else {
            out.empty = Some("the people in this file were made by an older RealmGenesis and miss their roads. Ask the author to open it in RealmGenesis, press \"Update\" under Peoples and save; until then only `look` and `at` work".into());
            return out;
        };
        out.modes = all.remove("modes").unwrap_or_default();
        for list in LISTS {
            let Some(Value::Array(items)) = all.remove(list) else { continue };
            for value in items {
                let text = |key: &str| value[key].as_str().unwrap_or_default().to_string();
                let at = |key: &str| value[key].as_f64().map(f64::to_radians);
                let dir = at("lat").zip(at("lon")).map(|(lat, lon)| dir(lat, lon));
                out.by_id.insert(text("id"), out.entries.len());
                let extent = extent(a, &text("id"));
                out.entries.push(Entry { list, plain: plain(&text("name")), dir, extent, value });
            }
        }
        // States and provinces are where their seats are, a religion where it was founded.
        for k in 0..out.entries.len() {
            let seat = ["seat", "founded_in"].iter().find_map(|key| out.entries[k].value[*key].as_str()).and_then(|id| out.by_id.get(id));
            if let (None, Some(&s)) = (out.entries[k].dir, seat) {
                out.entries[k].dir = out.entries[s].dir;
            }
        }
        out
    }

    pub fn count(&self, list: &str) -> usize {
        self.entries.iter().filter(|e| e.list == list).count()
    }

    fn entry(&self, id: &str) -> Result<&Entry, String> {
        self.by_id.get(id).map(|&k| &self.entries[k]).ok_or_else(|| format!("there is no \"{id}\" in this world; `find` gives ids"))
    }

    fn name_of(&self, id: &str) -> Option<&str> {
        self.by_id.get(id).and_then(|&k| self.entries[k].value["name"].as_str())
    }

    /// The one thing with this name.
    fn named(&self, name: &str) -> Result<&Entry, String> {
        let wanted = plain(name);
        // "Orrun" also means "Lake Orrun", but the exact one first.
        let exact: Vec<&Entry> = self.entries.iter().filter(|e| e.plain == wanted).collect();
        let found = if exact.is_empty() { self.entries.iter().filter(|e| e.plain.split(' ').any(|w| w == wanted)).collect() } else { exact };
        match found[..] {
            [] => Err(format!("nothing here is called \"{name}\"; `find` also takes a part of a name")),
            [one] => Ok(one),
            // A state has often the name of its seat: at the same place it makes no difference.
            _ if found.iter().all(|e| e.dir.is_some() && e.dir == found[0].dir) => Ok(found[0]),
            _ => Err(format!("\"{name}\" can be {}; say which with its id", found.iter().take(8).map(|e| format!("{} ({})", e.value["id"].as_str().unwrap_or_default(), e.value["name"].as_str().unwrap_or_default())).collect::<Vec<_>>().join(", "))),
        }
    }

    /// Where a spot is. `pixel`: the place at a pixel of an earlier picture.
    pub fn place(&self, s: &Spot, radius_km: f64, pixel: &dyn Fn(usize, f64, f64) -> Result<DVec3, String>) -> Result<DVec3, String> {
        let ways = [s.lat.is_some() || s.lon.is_some(), s.id.is_some(), s.name.is_some(), s.picture.is_some() || s.x.is_some() || s.y.is_some()];
        if ways.iter().filter(|w| **w).count() != 1 {
            return Err("a place is one of: lat and lon; id; name; picture with x and y".into());
        }
        if [s.lat, s.lon, s.x, s.y, s.km, s.towards].iter().flatten().any(|v| !v.is_finite()) {
            return Err("a place needs ordinary numbers".into());
        }
        let nowhere = |e: &Entry| format!("{} has no one place; name a town or a feature in it", e.value["name"].as_str().unwrap_or_default());
        let from = if let (Some(lat), Some(lon)) = (s.lat, s.lon) {
            if lat.abs() > 90.0 || lon.abs() > 360.0 {
                return Err(format!("{lat}, {lon} isn't a place on a planet"));
            }
            dir(lat.to_radians(), lon.to_radians())
        } else if let Some(id) = &s.id {
            let e = self.entry(id)?;
            e.dir.ok_or_else(|| nowhere(e))?
        } else if let Some(name) = &s.name {
            let e = self.named(name)?;
            e.dir.ok_or_else(|| nowhere(e))?
        } else if let (Some(k), Some(x), Some(y)) = (s.picture, s.x, s.y) {
            pixel(k, x, y)?
        } else {
            return Err("half of a place is missing: lat goes with lon, picture with x and y".into());
        };
        match (s.km, s.towards) {
            (None, None) => Ok(from),
            (Some(km), Some(_)) if km.abs() > 21_000.0 * radius_km / 6371.0 => Err(format!("{km} km is more than half way around this planet")),
            (Some(km), Some(towards)) => Ok(go(from, km, towards, radius_km)),
            _ => Err("`km` and `towards` go together".into()),
        }
    }

    /// One line for a thing in a list.
    fn line(&self, e: &Entry, near: Option<&Distances>) -> Value {
        let mut out = Map::new();
        for key in ["id", "name", "kind", "population", "people", "state", "area_km2", "km", "summit_m", "belief", "lat", "lon"] {
            if !e.value[key].is_null() {
                out.insert(key.into(), e.value[key].clone());
            }
        }
        if let Some(name) = e.value["state"].as_str().and_then(|id| self.name_of(id)) {
            out.insert("state".into(), json!(name));
        }
        if let Some((km, bearing)) = near.and_then(|n| n.to(e)) {
            out.insert("distance_km".into(), json!(round(km, 0)));
            if let Some(b) = bearing {
                out.insert("bearing_deg".into(), json!(round(b, 0)));
            }
        }
        Value::Object(out)
    }

    pub fn find(&self, world: &World, s: &Search, near: Option<DVec3>) -> Result<Value, String> {
        let near = near.zip(world.alive.as_ref()).map(|(from, alive)| Distances { from, radius_km: world.params.tectonics.radius_m / 1000.0, alive, areas: Default::default() });
        let near = near.as_ref();
        let kind = s.kind.as_ref().map(|k| k.trim().to_lowercase());
        let of_kind = |e: &Entry| -> bool {
            let Some(kind) = &kind else { return true };
            match kind.as_str() {
                "town" | "city" | "settlement" => e.list == "places",
                "state" => e.list == "states",
                "province" => e.list == "provinces",
                "culture" => e.list == "cultures",
                "religion" => e.list == "religions",
                "landmark" => e.list == "landmarks",
                "sea" => e.list == "features" && ["ocean", "sea", "bay"].contains(&e.value["kind"].as_str().unwrap_or_default()),
                k => e.list != "places" && e.value["kind"].as_str().is_some_and(|own| own.eq_ignore_ascii_case(k)),
            }
        };
        const KINDS: [&str; 14] = ["town", "city", "settlement", "state", "province", "culture", "religion", "landmark", "sea", "river", "lake", "mountains", "fjord", "ocean"];
        if let Some(k) = &kind && !self.entries.iter().any(of_kind) && !KINDS.contains(&k.as_str()) {
            let mut landmarks: Vec<&str> = self.entries.iter().filter(|e| e.list == "landmarks").filter_map(|e| e.value["kind"].as_str()).collect();
            landmarks.sort_unstable();
            landmarks.dedup();
            return Err(format!("nothing here is of the kind \"{k}\"; there are {}, and of landmarks {}", KINDS.join(", "), landmarks.join(", ")));
        }
        // What can't be answered must not look like "there are none".
        const HELD: [&str; 4] = ["state", "province", "culture", "religion"];
        let held = |e: &Entry| HELD.iter().any(|k| e.value[*k].is_string());
        let asked = |what: &str, given: bool, has: &dyn Fn(&Entry) -> bool| {
            if given && kind.is_some() && self.entries.iter().any(of_kind) && !self.entries.iter().any(|e| of_kind(e) && has(e)) {
                return Err(format!("`{what}` can't be asked of the kind \"{}\"", kind.as_deref().unwrap_or_default()));
            }
            Ok(())
        };
        asked("inside", s.inside.is_some(), &held)?;
        asked("min_population", s.min_population.is_some(), &|e| e.value["population"].is_number())?;
        asked("port", s.port.is_some(), &|e| e.list == "places")?;
        if s.within_km.is_some() && near.is_none() {
            return Err("`within_km` needs `near`".into());
        }
        if let Some(id) = &s.inside {
            self.entry(id)?;
        }
        if let Some(p) = &s.port && !["sea", "lake", "river"].contains(&p.as_str()) {
            return Err(format!("`port` is \"sea\", \"lake\" or \"river\", not \"{p}\""));
        }
        let port = s.port.as_ref().map(|p| format!("{p} port"));
        let wanted = s.name.as_ref().map(|n| plain(n));
        if wanted.as_ref().is_some_and(|w| w.trim().is_empty()) {
            return Err("`name` has no letters in it".into());
        }
        let km = |e: &Entry| near.and_then(|n| n.to(e)).map_or(f64::INFINITY, |d| d.0);
        let size = |e: &Entry| ["population", "people", "area_km2", "km", "summit_m"].iter().find_map(|k| e.value[*k].as_f64()).unwrap_or(0.0);
        let mut found: Vec<&Entry> = self
            .entries
            .iter()
            .filter(|e| of_kind(e))
            .filter(|e| wanted.as_ref().is_none_or(|w| e.plain.contains(w.as_str())))
            .filter(|e| s.inside.as_ref().is_none_or(|id| HELD.iter().any(|k| e.value[*k].as_str() == Some(id))))
            .filter(|e| s.min_population.is_none_or(|n| e.value["population"].as_u64().is_some_and(|p| p >= n as u64)))
            .filter(|e| port.as_ref().is_none_or(|p| e.value["terrain"]["water"].as_array().is_some_and(|w| w.iter().any(|x| x.as_str() == Some(p)))))
            .filter(|e| s.within_km.is_none_or(|most| km(e) <= most))
            .collect();
        match near {
            Some(_) => found.sort_by_cached_key(|e| (km(e) * 1000.0) as u64),
            None => found.sort_by(|p, q| size(q).total_cmp(&size(p))),
        }
        let limit = s.limit.unwrap_or(20).clamp(1, 100);
        Ok(json!({ "found": found.len(), "shown": found.len().min(limit), "things": found.iter().take(limit).map(|e| self.line(e, near)).collect::<Vec<_>>() }))
    }

    /// All that is known about a thing. For a state, province, culture or religion also its towns.
    pub fn describe(&self, id: &str) -> Result<Value, String> {
        /// Towns told of with their sentence.
        const TOWNS: usize = 30;
        let e = self.entry(id)?;
        let mut out = e.value.clone();
        if e.list != "places" {
            let mut towns: Vec<&Entry> = self.entries.iter().filter(|t| t.list == "places" && ["state", "province", "culture", "religion"].iter().any(|k| t.value[*k].as_str() == Some(id))).collect();
            towns.sort_by_key(|t| std::cmp::Reverse(t.value["population"].as_u64()));
            if !towns.is_empty() {
                out["towns"] = json!(towns.len());
                out["largest_towns"] = towns.iter().take(TOWNS).map(|t| json!({ "id": t.value["id"], "summary": t.value["summary"] })).collect();
            }
        }
        // The names of everything it speaks of.
        let mut names = BTreeMap::new();
        self.mentioned(&out, &mut names);
        names.remove(id);
        out["names"] = json!(names);
        Ok(out)
    }

    fn mentioned(&self, v: &Value, names: &mut BTreeMap<String, String>) {
        match v {
            Value::String(s) => {
                // Also "river:123 by bridge".
                let id = s.split(' ').next().unwrap_or_default();
                if let Some(name) = self.name_of(id) {
                    names.insert(id.into(), name.into());
                }
            }
            Value::Array(items) => items.iter().for_each(|i| self.mentioned(i, names)),
            Value::Object(fields) => fields.values().for_each(|i| self.mentioned(i, names)),
            _ => {}
        }
    }

    /// What is at a place: ground, climate, who holds it, and what is near.
    pub fn at(&self, world: &World, p: DVec3) -> Value {
        let ground = rg_pipeline::picture::ground_at(world, p);
        // Fjords are narrower than a cell, so the ground doesn't know them.
        let fjord = self.in_fjord(p, world.params.tectonics.radius_m) || ground.fjord;
        let (lat, lon) = degrees(p);
        let c = ClimateSample::at(world, lat.to_radians(), lon.to_radians(), ground.height_m.max(0.0));
        let k = c.koppen(lat);
        let mean = |v: &[f32; 12]| v.iter().sum::<f32>() as f64 / 12.0;
        let mut out = json!({
            "lat": round(lat, 3),
            "lon": round(lon, 3),
            "is": if fjord { "fjord" } else if ground.lake { "lake" } else if ground.height_m > 0.0 { "land" } else { "sea" },
            "height_m": round(if fjord { 0.0 } else { ground.height_m as f64 }, 0),
            "climate": {
                "koppen": koppen_code(k as u8),
                "words": climate_words(k as u8),
                "january_c": round(c.t[0] as f64, 1),
                "july_c": round(c.t[6] as f64, 1),
                "year_c": round(mean(&c.t), 1),
                "rain_mm": round(12.0 * mean(&c.p), 0),
            },
        });
        if ground.height_m > 0.0 {
            // The shore is about half way between a cell of land and one of sea.
            let half_cell_km = std::f64::consts::FRAC_PI_4 * world.params.tectonics.radius_m / 1000.0 / self.sea.res as f64;
            if let Some(&d) = nearest_cells(&self.sea, p).get(1) {
                let km = (p.angle_between(d) * world.params.tectonics.radius_m / 1000.0 - half_cell_km).max(0.0);
                out["coast"] = json!({ "about_km": round(km, 0), "bearing_deg": round(bearing_deg(p, d), 0) });
            }
        }
        let Some(a) = &world.alive else { return out };
        let named = |id: String| json!({ "name": self.name_of(&id), "id": id });
        if ground.height_m > 0.0 {
            out["state"] = a.state_at(p).map_or(Value::Null, |s| named(format!("state:{}", s.id.0)));
            out["province"] = a.province_at(p).map_or(Value::Null, |s| named(format!("province:{}", s.id.0)));
            out["culture"] = a.realms.cultures.get(a.realms.culture.nearest(p) as usize).map_or(Value::Null, |c| named(format!("culture:{}", c.id.0)));
            out["religion"] = a.religion_at(p).map_or(Value::Null, |r| named(format!("religion:{}", r.id.0)));
        }
        let near = |kind: &str, limit: usize, within_km: f64| {
            let s = Search { kind: Some(kind.into()), limit: Some(limit), within_km: Some(within_km), ..Default::default() };
            self.find(world, &s, Some(p)).map_or(Value::Null, |mut f| f["things"].take())
        };
        if fjord {
            // An arm without a name of its own belongs to the nearest one.
            let own = near("fjord", 1, 40.0);
            out["water"] = if own[0].is_null() { Value::Null } else { json!({ "id": own[0]["id"], "name": own[0]["name"] }) };
        } else if let Some(w) = a.water_at(p).filter(|_| ground.lake || ground.height_m <= 0.0) {
            let found = self.entries.iter().find(|e| e.list == "features" && e.value["id"].as_str().is_some_and(|id| id.ends_with(&format!(":{}", w.id))) && e.dir.is_some_and(|d| d.angle_between(w.at) < 0.001));
            out["water"] = found.map_or(Value::Null, |e| json!({ "id": e.value["id"], "name": e.value["name"] }));
        }
        if ground.height_m > 0.0 {
            // Small waters have no name: the coast can be nearer than this.
            out["nearest_named_sea"] = near("sea", 1, f64::INFINITY)[0].take();
        }
        out["nearest_towns"] = near("town", 5, f64::INFINITY);
        out["landmarks"] = near("landmark", 3, 100.0);
        out["rivers"] = near("river", 3, 100.0);
        out
    }

    fn in_fjord(&self, p: DVec3, radius_m: f64) -> bool {
        self.fjords.iter().any(|line| {
            line.windows(2).any(|w| {
                let half_m = w[0].1.max(w[1].1);
                nearest_on(&[w[0].0, w[1].0], p).is_some_and(|q| q.distance_squared(p) * radius_m * radius_m <= half_m * half_m)
            })
        })
    }
}
