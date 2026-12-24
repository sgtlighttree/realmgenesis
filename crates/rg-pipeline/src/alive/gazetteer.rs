//! The gazetteer: a world, or a part of it, as a JSON file that a story writer or a language
//! model can use without seeing a map (alive-world.md §8.1). Made from the world each time.
//! Fixed sentence patterns, no AI; the same world gives the same bytes.

use super::{Alive, What, climate_words};
use crate::World;
use glam::DVec3;
use rg_names::Kind;
use rg_realms::Kinship;
use rg_routes::travel::{By, CART_KM, HORSE_KM, Journey, Leg, Travel, WALK_KM, takes_carts};
use rg_routes::{CrossingKind, RoadClass};
use rg_settle::{PortKind, Settlement, SettlementClass, Site};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// Neighbours listed for each town, by travel time.
const NEIGHBOURS: usize = 6;
/// A named river this near is the one a town stands on, km.
const AT_RIVER_KM: f64 = 30.0;

/// Which part of the world. Everything is too much for a language model at once.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Scope {
    World,
    /// By `StateId`.
    State(u32),
    /// All towns within `km` of a town (`SettlementId`).
    Around { town: u32, km: f64 },
}

struct File {
    format: &'static str,
    version: u32,
    world: Header,
    /// How fast each kind of traveller gets on, and what the days below are made from.
    modes: Modes,
    places: Vec<Place>,
    states: Vec<State>,
    cultures: Vec<Culture>,
    features: Vec<Feature>,
    /// Names of everything mentioned above that has no entry of its own, because it lies outside
    /// the scope.
    outside: BTreeMap<String, String>,
}

#[derive(Clone, Serialize)]
struct Header {
    seed: u64,
    radius_km: f64,
    /// Directions count from this bearing (degrees clockwise from true north).
    north_deg: f64,
    scope: String,
}

#[derive(Clone, Serialize)]
struct Modes {
    walk: Mode,
    horse: Mode,
    cart: Mode,
    ship: Mode,
}

#[derive(Clone, Serialize)]
struct Mode {
    #[serde(skip_serializing_if = "Option::is_none")]
    km_per_day: Option<f64>,
    note: &'static str,
}

#[derive(Clone, Serialize)]
struct Place {
    id: String,
    name: String,
    ascii: String,
    say: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    means: Option<String>,
    kind: &'static str,
    population: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    seat_of: Option<String>,
    lat: f64,
    lon: f64,
    state: Option<String>,
    culture: Option<String>,
    terrain: Terrain,
    climate: Climate,
    neighbours: Vec<Neighbour>,
    summary: String,
}

#[derive(Clone, Serialize)]
struct Terrain {
    elevation_m: f64,
    land: &'static str,
    water: Vec<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    river: Option<String>,
}

#[derive(Clone, Serialize)]
struct Climate {
    koppen: &'static str,
    words: &'static str,
    january_c: f64,
    july_c: f64,
    rain_mm: f64,
    wettest_month: usize,
}

#[derive(Clone, Serialize)]
struct Neighbour {
    id: String,
    name: String,
    straight_km: f64,
    bearing_deg: f64,
    direction: &'static str,
    routes: Vec<Route>,
}

#[derive(Clone, Serialize)]
struct Route {
    /// "road", "trail" or "ship".
    by: &'static str,
    km: f64,
    days: Days,
    /// Towns on the way.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    through: Vec<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    crosses: Vec<String>,
    /// Heights of the passes on the way, m.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    passes_m: Vec<f64>,
}

/// All days are whole journeys. On a way by land and water, `ship` says how many of them are aboard.
#[derive(Clone, Serialize)]
struct Days {
    #[serde(skip_serializing_if = "Option::is_none")]
    walk: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    horse: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    cart: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    ship: Option<f64>,
}

#[derive(Clone, Serialize)]
struct State {
    id: String,
    name: String,
    seat: String,
    people: f64,
    land_km2: f64,
    culture: Option<String>,
    overlord: Option<String>,
    neighbours: Vec<String>,
}

#[derive(Clone, Serialize)]
struct Culture {
    id: String,
    name: String,
    way: String,
    people: f64,
    related_to: Option<String>,
    relation: Option<&'static str>,
}

#[derive(Clone, Serialize)]
struct Feature {
    id: String,
    name: String,
    kind: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    km: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    area_km2: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    summit_m: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    flows_into: Option<String>,
}

fn round(v: f64, digits: i32) -> f64 {
    let f = 10f64.powi(digits);
    (v * f).round() / f + 0.0
}

fn town_id(id: u32) -> String {
    format!("settlement:{id}")
}
fn state_id(id: u32) -> String {
    format!("state:{id}")
}
fn culture_id(id: u32) -> String {
    format!("culture:{id}")
}

fn feature_kind(w: What) -> &'static str {
    match w {
        What::Ocean => "ocean",
        What::Sea => "sea",
        What::Bay => "bay",
        What::Lake => "lake",
        What::River => "river",
        What::Mountains => "mountains",
    }
}

/// The gazetteer as JSON text. `north_deg`: what counts as north, clockwise from true north, for
/// stories whose map is turned. `None` without people, or when the scope doesn't exist.
pub fn gazetteer(w: &World, scope: Scope, north_deg: f64) -> Option<String> {
    let a = w.alive.as_ref()?;
    let g = Writer { w, a, travel: Travel::new(&a.routes), radius_km: w.params.tectonics.radius_m / 1000.0, north_deg };
    let town = |id: u32| a.society.settlements.iter().find(|t| t.id.0 == id);
    let (words, mut towns): (String, Vec<&Settlement>) = match scope {
        Scope::World => ("the whole world".into(), a.society.settlements.iter().collect()),
        Scope::State(id) => {
            let at = a.realms.states.iter().position(|s| s.id.0 == id)? as u16;
            (format!("{} ({})", state_id(id), g.name(Kind::State, id)), a.society.settlements.iter().filter(|t| a.realms.state.nearest(t.id.cell_centre()) == at).collect())
        }
        Scope::Around { town: id, km } => {
            let centre = town(id)?.dir;
            (format!("within {km:.0} km of {} ({})", town_id(id), g.name(Kind::Settlement, id)), a.society.settlements.iter().filter(|t| t.dir.angle_between(centre) * g.radius_km <= km).collect())
        }
    };
    towns.sort_by_key(|t| t.id);
    let places: Vec<Place> = rg_tectonics::util::par_map(towns.len(), |k| Some(g.place(towns[k]))).into_iter().flatten().collect();

    // The states, cultures and features that the places speak of.
    let all = scope == Scope::World;
    let states: BTreeSet<&String> = places.iter().filter_map(|p| p.state.as_ref()).collect();
    let cultures: BTreeSet<&String> = places.iter().filter_map(|p| p.culture.as_ref()).collect();
    let rivers: BTreeSet<&String> = places.iter().filter_map(|p| p.terrain.river.as_ref()).collect();
    let near = |p: &super::Place| towns.iter().any(|t| t.dir.angle_between(p.at) * g.radius_km <= 300.0 + p.room_km);
    let mut features: Vec<Feature> = a.nature.iter().filter(|p| all || rivers.contains(&g.feature_id(p)) || (p.what != What::River && near(p))).map(|p| g.feature(p)).collect();
    features.sort_by(|p, q| p.id.cmp(&q.id));
    let mut file = File {
        format: "realmgenesis.gazetteer",
        version: 1,
        world: Header { seed: w.params.tectonics.seed, radius_km: round(g.radius_km, 0), north_deg, scope: words },
        modes: Modes {
            walk: Mode { km_per_day: Some(WALK_KM), note: "on a flat road; slower in mountains, desert and off the road" },
            horse: Mode { km_per_day: Some(HORSE_KM), note: "a rider with one horse, day after day" },
            cart: Mode { km_per_day: Some(CART_KM), note: "roads only, no trails" },
            ship: Mode { km_per_day: None, note: "by the wind on each route, in the best six months; out and home differ" },
        },
        states: a.realms.states.iter().enumerate().map(|(k, s)| g.state(k, s)).filter(|s| all || states.contains(&s.id)).collect(),
        cultures: a.realms.cultures.iter().map(|c| g.culture(c)).filter(|c| all || cultures.contains(&c.id)).collect(),
        features,
        places,
        outside: BTreeMap::new(),
    };
    file.outside = g.outside(&file);
    text(&file).ok()
}

/// All ids in a place, state, culture or feature: its own, and those it mentions.
fn mentioned(v: &serde_json::Value, found: &mut BTreeSet<String>) {
    match v {
        serde_json::Value::String(s) => {
            // "river:123 by bridge"
            let id = s.split(' ').next().unwrap_or("");
            if id.split_once(':').is_some_and(|(_, n)| n.parse::<u32>().is_ok()) {
                found.insert(id.to_string());
            }
        }
        serde_json::Value::Array(items) => items.iter().for_each(|i| mentioned(i, found)),
        serde_json::Value::Object(fields) => fields.values().for_each(|i| mentioned(i, found)),
        _ => {}
    }
}

/// One place, state, culture or feature per line: a third of the size of the usual indented JSON.
fn text(file: &File) -> serde_json::Result<String> {
    fn list<T: Serialize>(items: &[T]) -> serde_json::Result<String> {
        let lines: Vec<String> = items.iter().map(serde_json::to_string).collect::<Result<_, _>>()?;
        Ok(format!("[\n{}\n]", lines.join(",\n")))
    }
    let parts = [
        ("format", serde_json::to_string(file.format)?),
        ("version", file.version.to_string()),
        ("world", serde_json::to_string(&file.world)?),
        ("modes", serde_json::to_string(&file.modes)?),
        ("places", list(&file.places)?),
        ("states", list(&file.states)?),
        ("cultures", list(&file.cultures)?),
        ("features", list(&file.features)?),
        ("outside", serde_json::to_string(&file.outside)?),
    ];
    let parts: Vec<String> = parts.iter().map(|(key, value)| format!("\"{key}\":{value}")).collect();
    Ok(format!("{{\n{}\n}}\n", parts.join(",\n")))
}

struct Writer<'a> {
    w: &'a World,
    a: &'a Alive,
    travel: Travel<'a>,
    radius_km: f64,
    north_deg: f64,
}

impl Writer<'_> {
    fn name(&self, kind: Kind, id: u32) -> String {
        self.a.name(kind, id).map_or(String::new(), |n| n.text.clone())
    }

    fn title(&self, p: &super::Place) -> String {
        p.what.title(&self.name(p.what.kind(), p.id))
    }

    fn outside(&self, file: &File) -> BTreeMap<String, String> {
        let mut ids = BTreeSet::new();
        for v in [serde_json::to_value(&file.places), serde_json::to_value(&file.states), serde_json::to_value(&file.cultures), serde_json::to_value(&file.features)] {
            mentioned(&v.unwrap_or_default(), &mut ids);
        }
        let here = file.places.iter().map(|p| &p.id).chain(file.states.iter().map(|s| &s.id)).chain(file.cultures.iter().map(|c| &c.id)).chain(file.features.iter().map(|f| &f.id));
        for id in here {
            ids.remove(id);
        }
        let name = |id: String| {
            let (kind, n) = id.split_once(':')?;
            let n = n.parse().ok()?;
            let name = match kind {
                "settlement" => self.name(Kind::Settlement, n),
                "state" => self.name(Kind::State, n),
                "culture" => self.name(Kind::People, n),
                _ => self.title(self.a.nature.iter().find(|p| p.id == n && feature_kind(p.what) == kind)?),
            };
            Some((id, name))
        };
        ids.into_iter().filter_map(name).collect()
    }

    fn feature_id(&self, p: &super::Place) -> String {
        format!("{}:{}", feature_kind(p.what), p.id)
    }

    fn place(&self, t: &Settlement) -> Place {
        let a = self.a;
        let id = t.id.0;
        let name = a.name(Kind::Settlement, id);
        let centre = t.id.cell_centre();
        let seat_of = a.realms.states.iter().any(|s| s.id.0 == id).then(|| state_id(id));
        let state = a.state_at(centre).map(|s| s.id.0);
        let culture = a.realms.cultures.get(a.realms.culture.nearest(centre) as usize).map(|c| c.id.0);
        let river = (t.discharge_m3s > 0.0).then(|| self.river_at(t.dir)).flatten();
        let mut water = Vec::new();
        water.extend(match t.site {
            Site::RiverMouth => Some("river mouth"),
            Site::Confluence => Some("where two rivers meet"),
            Site::Riverside => Some("river"),
            Site::LakeShore => Some("lake shore"),
            Site::LakeOutlet => Some("where a river leaves a lake"),
            Site::Harbour => Some("sheltered bay"),
            Site::Coast => Some("open coast"),
            Site::Inland => None,
        });
        water.extend(match t.port.map(|p| p.kind) {
            Some(PortKind::Sea) => Some("sea port"),
            Some(PortKind::Lake) => Some("lake port"),
            Some(PortKind::River) => Some("river port"),
            None => None,
        });
        let neighbours = self.neighbours(t, state);
        let kind = match t.class {
            SettlementClass::SmallTown => "small town",
            SettlementClass::Town => "town",
            SettlementClass::City => "city",
            SettlementClass::GreatCity => "great city",
        };
        let (lat, lon) = degrees(t.dir);
        let mut place = Place {
            id: town_id(id),
            name: self.name(Kind::Settlement, id),
            ascii: name.map_or(String::new(), |n| n.ascii.clone()),
            say: name.map_or(String::new(), |n| n.say.clone()),
            means: name.and_then(|n| n.gloss.clone()),
            kind,
            population: t.population,
            seat_of,
            lat: round(lat, 3),
            lon: round(lon, 3),
            state: state.map(state_id),
            culture: culture.map(culture_id),
            terrain: Terrain { elevation_m: round(t.elevation_m.max(0.0) as f64, 0), land: self.land(t.dir), water, river: river.map(|r| self.feature_id(r)) },
            climate: self.climate(t),
            neighbours,
            summary: String::new(),
        };
        place.summary = self.summary(t, &place, river, state);
        place
    }

    /// The river with a name that this place lies on.
    fn river_at(&self, d: DVec3) -> Option<&super::Place> {
        let rivers = self.a.nature.iter().filter(|p| p.what == What::River);
        let far = |p: &super::Place| p.line.iter().map(|q| q.angle_between(d)).fold(f64::INFINITY, f64::min) * self.radius_km;
        rivers.map(|p| (far(p), p)).filter(|r| r.0 <= AT_RIVER_KM).min_by(|p, q| p.0.total_cmp(&q.0)).map(|r| r.1)
    }

    /// Plain, hills or mountains, by the difference in height within about 25 km.
    fn land(&self, d: DVec3) -> &'static str {
        let (x, y) = d.any_orthonormal_pair();
        let heights = (0..24).map(|k| {
            let ((s, c), r) = ((k as f64 * 0.785).sin_cos(), (1 + k / 8) as f64 * 8.0 / self.radius_km);
            self.w.tectonics.height_m.sample((d + (x * c + y * s) * r).normalize()).max(0.0)
        });
        let (low, high) = heights.fold((f32::INFINITY, 0.0f32), |(l, h), v| (l.min(v), h.max(v)));
        match high - low {
            r if r < 150.0 => "plain",
            r if r < 600.0 => "hills",
            _ => "mountains",
        }
    }

    fn climate(&self, t: &Settlement) -> Climate {
        let c = &self.w.climate;
        let (lat, lon) = degrees(t.dir);
        let x = (((lon + 180.0) / 360.0 * c.width as f64) as u32).min(c.width - 1);
        let y = (((90.0 - lat) / 180.0 * c.height as f64) as u32).min(c.height - 1);
        let k = c.index(x, y);
        // From the height of the climate's cell to that of the town: 6.5 °C per km.
        let ground = self.w.climate_heights.data[k].max(0.0) as f64;
        let colder = (t.elevation_m.max(0.0) as f64 - ground) * 0.0065;
        let rain = &c.precip_mm[k];
        let wettest = (0..12).max_by(|&a, &b| rain[a].total_cmp(&rain[b]).then(b.cmp(&a))).unwrap_or(0);
        Climate {
            koppen: crate::koppen_code(t.koppen),
            words: climate_words(t.koppen),
            january_c: round(c.temp_c[k][0] as f64 - colder, 0),
            july_c: round(c.temp_c[k][6] as f64 - colder, 0),
            rain_mm: round(rain.iter().sum::<f32>() as f64, -1),
            wettest_month: wettest + 1,
        }
    }

    /// The nearest towns by travel time, all others one road away, and the seat of the state.
    fn neighbours(&self, t: &Settlement, state: Option<u32>) -> Vec<Neighbour> {
        let id = t.id.0;
        let mut ids: Vec<u32> = self.travel.from_town(id, By::Both, |_, n| n == NEIGHBOURS).iter().map(|j| j.to).collect();
        let knot = |k: u32| self.a.routes.knots[k as usize].town;
        for r in &self.a.routes.roads {
            let (p, q) = (knot(r.ends[0]), knot(r.ends[1]));
            let other = if p == Some(id) { q } else if q == Some(id) { p } else { None };
            ids.extend(other.filter(|o| *o != id && !ids.contains(o)));
        }
        ids.extend(state.filter(|s| *s != id && !ids.contains(s)));
        let to = |to: &u32| {
            let other = self.a.society.settlements.iter().find(|o| o.id.0 == *to)?;
            let mut routes = Vec::new();
            for by in [By::Land, By::Sea] {
                let journey = self.travel.from_town(id, by, |town, _| town == *to).pop().filter(|j| j.to == *to);
                routes.extend(journey.map(|j| self.route(&j, by)));
            }
            if routes.is_empty() {
                let journey = self.travel.from_town(id, By::Both, |town, _| town == *to).pop().filter(|j| j.to == *to);
                routes.extend(journey.map(|j| self.route(&j, By::Both)));
            }
            let bearing = (bearing_deg(t.dir, other.dir) - self.north_deg).rem_euclid(360.0);
            Some(Neighbour {
                id: town_id(*to),
                name: self.name(Kind::Settlement, *to),
                straight_km: round(t.dir.angle_between(other.dir) * self.radius_km, 0),
                bearing_deg: round(bearing, 0) % 360.0,
                direction: direction(bearing),
                routes,
            })
        };
        ids.iter().filter_map(to).collect()
    }

    fn route(&self, j: &Journey, by: By) -> Route {
        let routes = &self.a.routes;
        let roads: Vec<u32> = j.legs.iter().filter_map(|l| if let Leg::Road(k, _) = l { Some(*k) } else { None }).collect();
        // The knots between the legs.
        let mut through = Vec::new();
        for leg in &j.legs[..j.legs.len() - 1] {
            let end = match *leg {
                Leg::Road(k, out) => self.travel.road(k).ends[out as usize],
                Leg::Ship(k, out) => self.travel.ship(k).ends[out as usize],
            };
            through.extend(routes.knots[end as usize].town.map(town_id));
        }
        let crossing = |c: &&rg_routes::Crossing| {
            let river = self.river_at(c.at).map_or("a river".to_string(), |r| self.feature_id(r));
            format!("{river} by {}", match c.kind { CrossingKind::Ford => "ford", CrossingKind::Bridge => "bridge", CrossingKind::Ferry => "ferry" })
        };
        let trail = roads.iter().any(|&k| self.travel.road(k).class == RoadClass::Trail);
        let days = |d: f64| Some(round(d.max(0.1), 1));
        Route {
            by: match by {
                By::Sea => "ship",
                By::Both => "road and ship",
                By::Land if trail => "trail",
                By::Land => "road",
            },
            km: round(j.road_km + j.sea_km, 0),
            days: if by == By::Sea {
                Days { walk: None, horse: None, cart: None, ship: days(j.ship_days) }
            } else {
                let carts = roads.iter().all(|&k| takes_carts(self.travel.road(k).class));
                Days { walk: days(j.walk_days), horse: days(j.days(HORSE_KM)), cart: days(j.days(CART_KM)).filter(|_| carts), ship: days(j.ship_days).filter(|_| j.ship_days > 0.0) }
            },
            through,
            crosses: roads.iter().flat_map(|&k| routes.crossings.iter().filter(move |c| c.road == k)).map(|c| crossing(&c)).collect(),
            passes_m: roads.iter().flat_map(|&k| routes.passes.iter().filter(move |p| p.road == k)).map(|p| round(p.height_m as f64, -1)).collect(),
        }
    }

    fn summary(&self, t: &Settlement, p: &Place, river: Option<&super::Place>, state: Option<u32>) -> String {
        let mut s = format!("{} is a {} of about {} people", p.name, p.kind, thousands(t.population));
        let on = match t.site {
            Site::RiverMouth => " at the mouth of",
            _ => " on",
        };
        if let Some(r) = river {
            s += &format!("{on} the river {}", self.title(r));
        } else if t.port.is_some_and(|p| p.kind == PortKind::Sea) {
            s += " by the sea";
        } else if t.site == Site::Riverside || t.site == Site::Confluence {
            s += " on a river";
        } else {
            s += match p.terrain.land {
                "plain" => " in the plains",
                "hills" => " in the hills",
                _ => " in the mountains",
            };
        }
        if p.seat_of.is_some() {
            s += &format!(", seat of {}", self.name(Kind::State, t.id.0));
        } else if let Some(o) = state {
            s += &format!(", in {}", self.name(Kind::State, o));
        }
        s += ".";
        let first = p.neighbours.iter().find_map(|n| Some((n, n.routes.first()?)));
        if let Some((n, r)) = first {
            let (days, how) = match (r.days.walk, r.days.ship) {
                (Some(d), _) => (d, if d < 1.5 { "walk" } else { "on foot" }),
                (None, d) => (d.unwrap_or(0.0), "by ship"),
            };
            let time = if days < 0.75 { "Less than a day".into() } else if days < 1.5 { "A day".to_string() } else { format!("About {days:.0} days") };
            let how = if how == "walk" { "on foot" } else { how };
            s += &format!(" {time} {how} to the {} lies {}.", n.direction, n.name);
        }
        s
    }

    fn state(&self, k: usize, s: &rg_realms::State) -> State {
        let r = &self.a.realms;
        let mut beside: BTreeSet<u32> = BTreeSet::new();
        for b in r.state_borders.lines.iter().filter(|b| b.kind == rg_realms::BorderKind::Land) {
            let other = if b.left as usize == k { b.right } else if b.right as usize == k { b.left } else { continue };
            beside.extend(r.states.get(other as usize).map(|o| o.id.0));
        }
        State {
            id: state_id(s.id.0),
            name: self.name(Kind::State, s.id.0),
            seat: town_id(s.id.0),
            people: round(s.people, -3),
            land_km2: round(s.land_km2, -2),
            culture: r.cultures.get(s.culture as usize).map(|c| culture_id(c.id.0)),
            overlord: s.overlord.and_then(|o| r.states.get(o as usize)).map(|o| state_id(o.id.0)),
            neighbours: beside.into_iter().map(state_id).collect(),
        }
    }

    fn culture(&self, c: &rg_realms::Culture) -> Culture {
        Culture {
            id: culture_id(c.id.0),
            name: self.name(Kind::People, c.id.0),
            way: match c.way {
                rg_realms::WayOfLife::RiverPeople => "River people".into(),
                w => format!("{w:?}"),
            },
            people: round(c.people, -3),
            related_to: c.parent.map(|p| culture_id(self.a.realms.cultures[p.culture as usize].id.0)),
            relation: c.parent.map(|p| match p.kinship {
                Kinship::Dialect => "dialect",
                Kinship::Sister => "sister",
                Kinship::Cousin => "cousin",
            }),
        }
    }

    fn feature(&self, p: &super::Place) -> Feature {
        let km = p.line.windows(2).map(|q| q[0].angle_between(q[1])).sum::<f64>() * self.radius_km;
        let line = matches!(p.what, What::River | What::Mountains);
        Feature {
            id: self.feature_id(p),
            name: self.title(p),
            kind: feature_kind(p.what),
            km: line.then(|| round(km, 0)),
            area_km2: (p.what != What::Mountains).then(|| round(p.area_km2, -1)),
            summit_m: (p.what == What::Mountains).then(|| round(p.summit_m, -1)),
            flows_into: p.into.and_then(|i| self.a.nature.get(i as usize)).map(|q| self.feature_id(q)),
        }
    }
}

fn thousands(n: u32) -> String {
    let step = if n >= 10_000 { 1000 } else { 100 };
    let n = (n + step / 2) / step * step;
    if n >= 1000 { format!("{},{:03}", n / 1000, n % 1000) } else { n.to_string() }
}

fn degrees(d: DVec3) -> (f64, f64) {
    (d.z.clamp(-1.0, 1.0).asin().to_degrees(), d.y.atan2(d.x).to_degrees())
}

/// Direction of the straight way from `p` to `q` at `p`, clockwise from true north.
fn bearing_deg(p: DVec3, q: DVec3) -> f64 {
    let east = DVec3::Z.cross(p).normalize_or(DVec3::X);
    let north = p.cross(east);
    q.dot(east).atan2(q.dot(north)).to_degrees().rem_euclid(360.0)
}

fn direction(bearing: f64) -> &'static str {
    const NAMES: [&str; 16] = [
        "north", "north-northeast", "northeast", "east-northeast", "east", "east-southeast", "southeast", "south-southeast",
        "south", "south-southwest", "southwest", "west-southwest", "west", "west-northwest", "northwest", "north-northwest",
    ];
    NAMES[(bearing / 22.5).round() as usize % 16]
}

#[cfg(test)]
mod tests {
    use super::super::{populate, tests::small_world};
    use super::*;

    #[test]
    fn directions() {
        let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
        for (q, says) in [((1.0, 0.0), "north"), ((0.0, 1.0), "east"), ((-1.0, 0.0), "south"), ((0.0, -1.0), "west"), ((1.0, 1.0), "northeast")] {
            assert_eq!(direction(bearing_deg(at(0.0, 0.0), at(q.0, q.1))), says);
        }
        assert_eq!(direction(359.0), "north");
        assert_eq!((thousands(1_234), thousands(102_287)), ("1,200".into(), "102,000".into()));
    }

    /// Everything a gazetteer speaks of exists, the way back is about as long, and the turned
    /// north turns the directions only.
    #[test]
    fn a_gazetteer_makes_sense() {
        let mut w = small_world();
        w.alive = populate(&w, &|_| true);
        let a = w.alive.as_ref().unwrap();
        let read = |scope, north| -> serde_json::Value { serde_json::from_str(&gazetteer(&w, scope, north).unwrap()).unwrap() };
        let world = read(Scope::World, 0.0);
        let list = |v: &serde_json::Value, key: &str| v[key].as_array().unwrap().clone();
        let places = list(&world, "places");
        assert_eq!(places.len(), a.society.settlements.len());
        let ids: BTreeSet<String> = ["places", "states", "cultures", "features"].iter().flat_map(|k| list(&world, k)).map(|p| p["id"].as_str().unwrap().to_string()).collect();
        let exists = |v: &serde_json::Value| v.is_null() || ids.contains(v.as_str().unwrap());
        let (mut near, mut roads) = (0, 0);
        for p in &places {
            assert!(exists(&p["state"]) && exists(&p["culture"]) && exists(&p["terrain"]["river"]), "{p}");
            let summary = p["summary"].as_str().unwrap();
            assert!(summary.starts_with(p["name"].as_str().unwrap()) && summary.ends_with('.') && !summary.contains("  "), "{summary}");
            for n in list(p, "neighbours") {
                near += 1;
                assert!(exists(&n["id"]) && n["id"] != p["id"]);
                for r in list(&n, "routes") {
                    assert!(r["km"].as_f64().unwrap() >= 0.95 * n["straight_km"].as_f64().unwrap() - 1.0, "{} to {n}", p["name"]);
                    if let (Some(walk), Some(horse), None) = (r["days"]["walk"].as_f64(), r["days"]["horse"].as_f64(), r["days"]["ship"].as_f64()) {
                        roads += 1;
                        assert!(horse <= walk && walk >= r["km"].as_f64().unwrap() / 45.0, "{r}");
                    }
                }
            }
        }
        assert!(near > 3 * places.len() && roads > near / 2, "{near} neighbours, {roads} by road, {} places", places.len());

        let first = a.society.settlements[0].id.0;
        let some = read(Scope::Around { town: first, km: 1500.0 }, 90.0);
        let part = list(&some, "places");
        assert!(!part.is_empty() && part.len() < places.len());
        for p in &part {
            let same = places.iter().find(|q| q["id"] == p["id"]).unwrap();
            assert_eq!((&p["lat"], &p["name"]), (&same["lat"], &same["name"]));
            for (n, m) in list(p, "neighbours").iter().zip(list(same, "neighbours")) {
                let turned = (m["bearing_deg"].as_f64().unwrap() - 90.0).rem_euclid(360.0);
                assert!((n["bearing_deg"].as_f64().unwrap() - turned).rem_euclid(359.99) < 1.1, "{n} {m}");
            }
        }
        let state = a.realms.states[0].id.0;
        let small = read(Scope::State(state), 0.0);
        assert!(list(&small, "places").iter().all(|p| p["state"] == format!("state:{state}")));
        // Whatever is mentioned has an entry, or at least a name.
        assert!(world["outside"].as_object().unwrap().is_empty() && !small["outside"].as_object().unwrap().is_empty());
        for file in [&some, &small] {
            let mut ids = BTreeSet::new();
            let own = |k: &str| list(file, k).iter().map(|p| p["id"].as_str().unwrap().to_string()).collect::<Vec<_>>();
            let known: BTreeSet<String> = ["places", "states", "cultures", "features"].iter().flat_map(|k| own(k)).collect();
            mentioned(file, &mut ids);
            for id in ids.difference(&known) {
                assert!(file["outside"][id].as_str().is_some_and(|n| !n.is_empty()), "{id}");
            }
        }
        assert_eq!(gazetteer(&w, Scope::State(u32::MAX), 0.0), None);
        assert_eq!(gazetteer(&w, Scope::World, 0.0), gazetteer(&w, Scope::World, 0.0));
    }
}
