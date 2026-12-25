//! What can be asked about a world. Everything with a name comes from the gazetteer, made once when
//! the world is opened, so an agent and a printed gazetteer never disagree.

use glam::DVec3;
use rg_geo::DetMath;
use rg_pipeline::alive::gazetteer::{bearing_deg, degrees, gazetteer, round};
use rg_pipeline::alive::{climate_words, Scope};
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
    /// oceans and bays), "mountains", "fjord" or "landmark".
    pub kind: Option<String>,
    /// In this state, province, culture or religion (an id from `find`). For towns.
    pub inside: Option<String>,
    /// Sorted by distance from here. Without it the largest come first.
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
    dir: Option<DVec3>,
    value: Value,
}

pub struct Index {
    entries: Vec<Entry>,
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

impl Index {
    /// An empty world (nobody lives there yet) has an empty index.
    pub fn new(world: &World) -> Result<Self, String> {
        let mut out = Self { entries: Vec::new(), by_id: BTreeMap::new(), modes: Value::Null };
        if world.alive.is_none() {
            return Ok(out);
        }
        let mut all: Map<String, Value> = serde_json::from_str(&gazetteer(world, Scope::World, 0.0)?).map_err(|e| e.to_string())?;
        out.modes = all.remove("modes").unwrap_or_default();
        for list in LISTS {
            let Some(Value::Array(items)) = all.remove(list) else { continue };
            for value in items {
                let text = |key: &str| value[key].as_str().unwrap_or_default().to_string();
                let at = |key: &str| value[key].as_f64().map(f64::to_radians);
                let dir = at("lat").zip(at("lon")).map(|(lat, lon)| dir(lat, lon));
                out.by_id.insert(text("id"), out.entries.len());
                out.entries.push(Entry { list, plain: plain(&text("name")), dir, value });
            }
        }
        // States and provinces are where their seats are, a religion where it was founded.
        for k in 0..out.entries.len() {
            let seat = ["seat", "founded_in"].iter().find_map(|key| out.entries[k].value[*key].as_str()).and_then(|id| out.by_id.get(id));
            if let (None, Some(&s)) = (out.entries[k].dir, seat) {
                out.entries[k].dir = out.entries[s].dir;
            }
        }
        Ok(out)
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
            (Some(km), Some(towards)) => Ok(go(from, km, towards, radius_km)),
            _ => Err("`km` and `towards` go together".into()),
        }
    }

    /// One line for a thing in a list.
    fn line(&self, e: &Entry, near: Option<DVec3>, radius_km: f64) -> Value {
        let mut out = Map::new();
        for key in ["id", "name", "kind", "population", "people", "state", "area_km2", "km", "summit_m", "belief", "lat", "lon"] {
            if !e.value[key].is_null() {
                out.insert(key.into(), e.value[key].clone());
            }
        }
        if let Some(name) = e.value["state"].as_str().and_then(|id| self.name_of(id)) {
            out.insert("state".into(), json!(name));
        }
        if let Some((from, to)) = near.zip(e.dir) {
            out.insert("distance_km".into(), json!(round(from.angle_between(to) * radius_km, 0)));
            out.insert("bearing_deg".into(), json!(round(bearing_deg(from, to), 0)));
        }
        Value::Object(out)
    }

    pub fn find(&self, s: &Search, near: Option<DVec3>, radius_km: f64) -> Result<Value, String> {
        let of_kind = |e: &Entry| -> bool {
            let Some(kind) = &s.kind else { return true };
            match kind.as_str() {
                "town" | "city" | "settlement" => e.list == "places",
                "state" => e.list == "states",
                "province" => e.list == "provinces",
                "culture" => e.list == "cultures",
                "religion" => e.list == "religions",
                "landmark" => e.list == "landmarks",
                "sea" => e.list == "features" && ["ocean", "sea", "bay"].contains(&e.value["kind"].as_str().unwrap_or_default()),
                k => e.list != "places" && e.value["kind"].as_str() == Some(k),
            }
        };
        const KINDS: [&str; 14] = ["town", "city", "settlement", "state", "province", "culture", "religion", "landmark", "sea", "river", "lake", "mountains", "fjord", "ocean"];
        if let Some(k) = &s.kind && !self.entries.iter().any(of_kind) && !KINDS.contains(&k.as_str()) {
            return Err(format!("no kind is called \"{k}\"; there are {}", KINDS.join(", ")));
        }
        if s.within_km.is_some() && near.is_none() {
            return Err("`within_km` needs `near`".into());
        }
        if let Some(id) = &s.inside {
            self.entry(id)?;
        }
        let port = s.port.as_ref().map(|p| format!("{} port", p.to_lowercase()));
        let wanted = s.name.as_ref().map(|n| plain(n));
        let km = |e: &Entry| near.zip(e.dir).map(|(p, q)| p.angle_between(q) * radius_km);
        let size = |e: &Entry| ["population", "people", "area_km2", "km", "summit_m"].iter().find_map(|k| e.value[*k].as_f64()).unwrap_or(0.0);
        let mut found: Vec<&Entry> = self
            .entries
            .iter()
            .filter(|e| of_kind(e))
            .filter(|e| wanted.as_ref().is_none_or(|w| e.plain.contains(w.as_str())))
            .filter(|e| s.inside.as_ref().is_none_or(|id| ["state", "province", "culture", "religion"].iter().any(|k| e.value[*k].as_str() == Some(id))))
            .filter(|e| s.min_population.is_none_or(|n| e.value["population"].as_u64().is_some_and(|p| p >= n as u64)))
            .filter(|e| port.as_ref().is_none_or(|p| e.value["terrain"]["water"].as_array().is_some_and(|w| w.iter().any(|x| x.as_str() == Some(p)))))
            .filter(|e| s.within_km.is_none_or(|most| km(e).is_some_and(|d| d <= most)))
            .collect();
        match near {
            Some(_) => found.sort_by(|p, q| km(p).unwrap_or(f64::INFINITY).total_cmp(&km(q).unwrap_or(f64::INFINITY))),
            None => found.sort_by(|p, q| size(q).total_cmp(&size(p))),
        }
        let limit = s.limit.unwrap_or(20).clamp(1, 100);
        Ok(json!({ "found": found.len(), "shown": found.len().min(limit), "things": found.iter().take(limit).map(|e| self.line(e, near, radius_km)).collect::<Vec<_>>() }))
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
        let radius_km = world.params.tectonics.radius_m / 1000.0;
        let ground = rg_pipeline::picture::ground_at(world, p);
        let (lat, lon) = degrees(p);
        let c = ClimateSample::at(world, lat.to_radians(), lon.to_radians(), ground.height_m.max(0.0));
        let k = c.koppen(lat);
        let mean = |v: &[f32; 12]| v.iter().sum::<f32>() as f64 / 12.0;
        let mut out = json!({
            "lat": round(lat, 3),
            "lon": round(lon, 3),
            "is": if ground.lake { "lake" } else if ground.height_m > 0.0 { "land" } else { "sea" },
            "height_m": round(ground.height_m as f64, 0),
            "climate": {
                "koppen": koppen_code(k as u8),
                "words": climate_words(k as u8),
                "january_c": round(c.t[0] as f64, 1),
                "july_c": round(c.t[6] as f64, 1),
                "year_c": round(mean(&c.t), 1),
                "rain_mm": round(12.0 * mean(&c.p), 0),
            },
        });
        let Some(a) = &world.alive else { return out };
        let named = |id: String| json!({ "name": self.name_of(&id), "id": id });
        if ground.height_m > 0.0 {
            out["state"] = a.state_at(p).map_or(Value::Null, |s| named(format!("state:{}", s.id.0)));
            out["province"] = a.province_at(p).map_or(Value::Null, |s| named(format!("province:{}", s.id.0)));
            out["culture"] = a.realms.cultures.get(a.realms.culture.nearest(p) as usize).map_or(Value::Null, |c| named(format!("culture:{}", c.id.0)));
            out["religion"] = a.religion_at(p).map_or(Value::Null, |r| named(format!("religion:{}", r.id.0)));
        }
        if let Some(w) = a.water_at(p).filter(|_| ground.lake || ground.height_m <= 0.0) {
            let found = self.entries.iter().find(|e| e.list == "features" && e.value["id"].as_str().is_some_and(|id| id.ends_with(&format!(":{}", w.id))) && e.dir.is_some_and(|d| d.angle_between(w.at) < 0.001));
            out["water"] = found.map_or(Value::Null, |e| json!({ "id": e.value["id"], "name": e.value["name"] }));
        }
        let near = |kind: &str, limit: usize, within_km: f64| {
            let s = Search { kind: Some(kind.into()), limit: Some(limit), within_km: Some(within_km), ..Default::default() };
            self.find(&s, Some(p), radius_km).map_or(Value::Null, |mut f| f["things"].take())
        };
        out["nearest_towns"] = near("town", 5, f64::INFINITY);
        out["landmarks"] = near("landmark", 3, 100.0);
        out["rivers"] = self.rivers_near(world, p, radius_km);
        out
    }

    /// Named rivers up to 100 km away, by the nearest point of their course.
    fn rivers_near(&self, world: &World, p: DVec3, radius_km: f64) -> Value {
        let Some(a) = &world.alive else { return Value::Null };
        let mut found: Vec<(f64, Value)> = Vec::new();
        for r in a.nature.iter().filter(|r| r.what == rg_pipeline::alive::What::River) {
            let Some(d) = r.line.iter().copied().min_by(|q, s| q.distance_squared(p).total_cmp(&s.distance_squared(p))) else { continue };
            let km = d.angle_between(p) * radius_km;
            if km <= 100.0 {
                let id = format!("river:{}", r.id);
                found.push((km, json!({ "name": self.name_of(&id), "id": id, "distance_km": round(km, 0), "bearing_deg": round(bearing_deg(p, d), 0) })));
            }
        }
        found.sort_by(|p, q| p.0.total_cmp(&q.0));
        found.into_iter().take(3).map(|f| f.1).collect()
    }
}
