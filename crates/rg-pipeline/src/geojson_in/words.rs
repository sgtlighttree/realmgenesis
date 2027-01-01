//! What a feature is, from the words in the file. Every program names things its own way; this
//! knows ours, Azgaar's, Natural Earth's and OpenStreetMap's usual ones.

use crate::alive::LandmarkKind;
use rg_names::Kind;
use serde_json::{Map, Value};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Sort {
    Land,
    Sea,
    Lake,
    River,
    Town,
    State,
    Mark(LandmarkKind),
    /// The name of a sea, range…
    Name(Kind),
    /// Known, but the world has nothing by hand for it: what it is called, and why it stays out.
    No(&'static str, &'static str),
}

const WAYS: Sort = Sort::No("Roads and routes", "The world builds its own between its towns.");
const BORDERS: Sort = Sort::No("Border lines", "Borders come in with the areas of the states.");
const PROVINCES: Sort = Sort::No("Provinces", "They can't be brought in yet.");
const PEOPLES: Sort = Sort::No("Cultures", "They can't be brought in yet.");
const RELIGIONS: Sort = Sort::No("Religions", "They can't be brought in yet.");
const CONTOURS: Sort = Sort::No("Contour lines", "Heights come in as a picture (a heightmap), not as lines.");
const CLIMATE: Sort = Sort::No("Winds, currents and storms", "The world works out its own climate.");
const ARMIES: Sort = Sort::No("Armies", "They can't be brought in yet.");
const ZONES: Sort = Sort::No("Zones", "The world has nothing like them.");
const FJORDS: Sort = Sort::No("Fjords", "They come from the ground itself.");

/// The words of a text, in small letters.
fn words(text: &str) -> Vec<String> {
    // "HotSpring" and "hot-springs" are the same two words.
    let mut spread = String::new();
    let mut last_small = false;
    for c in text.chars() {
        if c.is_uppercase() && last_small {
            spread.push(' ');
        }
        last_small = c.is_lowercase();
        spread.extend(c.to_lowercase());
    }
    spread.split(|c: char| !c.is_alphanumeric()).filter(|w| !w.is_empty()).map(str::to_string).collect()
}

/// What one word stands for.
fn sort_of_word(w: &str) -> Option<Sort> {
    // One letter more or less for several of a kind.
    let w = w.strip_suffix('s').unwrap_or(w);
    Some(match w {
        "land" | "island" | "islet" | "isle" | "continent" | "coast" | "coastline" | "landmass" | "landmasse" => Sort::Land,
        "ocean" | "sea" | "bay" => Sort::Sea,
        "lake" | "reservoir" | "lagoon" => Sort::Lake,
        "river" | "stream" | "waterway" => Sort::River,
        "town" | "city" | "citie" | "burg" | "settlement" | "village" | "hamlet" | "capital" | "seat" | "populated" => Sort::Town,
        "state" | "country" | "countrie" | "kingdom" | "realm" | "nation" | "empire" | "admin" => Sort::State,
        "province" | "region" => PROVINCES,
        "culture" | "people" => PEOPLES,
        "religion" => RELIGIONS,
        "road" | "route" | "trail" | "searoute" | "boat" | "highway" | "path" | "railway" => WAYS,
        "contour" => CONTOURS,
        "wind" | "current" | "typhoon" | "storm" | "hurricane" => CLIMATE,
        "army" | "armie" | "regiment" => ARMIES,
        "zone" => ZONES,
        "fjord" => FJORDS,
        "marker" | "landmark" | "poi" => Sort::Mark(LandmarkKind::Other),
        _ => return landmark(w).map(Sort::Mark),
    })
}

fn landmark(w: &str) -> Option<LandmarkKind> {
    use LandmarkKind::*;
    Some(match w {
        "volcano" | "volcanoe" => Volcano,
        "spring" => HotSpring,
        "waterfall" | "cataract" => Waterfall,
        "gorge" | "canyon" => Gorge,
        "pass" => Pass,
        "bridge" => Bridge,
        "ferry" | "ferrie" => Ferry,
        "lighthouse" => Lighthouse,
        "castle" | "fort" | "fortress" => Castle,
        "ruin" => Ruin,
        "temple" | "shrine" | "monastery" => Temple,
        "battlefield" => Battlefield,
        "mine" => Mine,
        "peak" | "mountain" | "mount" | "summit" => Other,
        _ => return None,
    })
}

/// Names of layers, files and kinds have the word that counts at the end: "Sea routes",
/// "myland_towns", "State borders on rivers" being the exception.
fn sort_of_text(text: &str) -> Option<Sort> {
    let words = words(text);
    if words.iter().any(|w| ["border", "borders", "frontier", "frontiers", "boundary", "boundaries"].contains(&w.as_str())) {
        return Some(BORDERS);
    }
    words.iter().rev().find_map(|w| sort_of_word(w))
}

/// A property, whatever its letters' size.
pub fn prop<'a>(props: &'a Map<String, Value>, keys: &[&str]) -> Option<&'a Value> {
    keys.iter().find_map(|k| props.iter().find(|(own, v)| own.eq_ignore_ascii_case(k) && !v.is_null()).map(|p| p.1))
}

pub fn text(props: &Map<String, Value>, keys: &[&str]) -> String {
    match prop(props, keys) {
        Some(Value::String(s)) => s.trim().to_string(),
        _ => String::new(),
    }
}

/// A number, also one written as text ("12 500").
pub fn number(props: &Map<String, Value>, keys: &[&str]) -> Option<f64> {
    match prop(props, keys)? {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => s.chars().filter(|c| !matches!(c, ' ' | ',' | '\'' | '\u{a0}' | '_')).collect::<String>().parse().ok(),
        _ => None,
    }
}

pub fn is_true(props: &Map<String, Value>, keys: &[&str]) -> bool {
    match prop(props, keys) {
        Some(Value::Bool(b)) => *b,
        Some(Value::Number(n)) => n.as_f64() == Some(1.0),
        Some(Value::String(s)) => ["yes", "true", "1", "capital", "y"].contains(&s.to_lowercase().as_str()),
        _ => false,
    }
}

pub const PEOPLE: [&str; 6] = ["people", "population", "pop", "pop_max", "pop_est", "inhabitants"];
const KINDS: [&str; 11] = ["kind", "type", "featurecla", "fclass", "class", "category", "place", "natural", "waterway", "layer", "group"];

/// What a feature is. `layer`: the name the file gives its collection, `file`: its own name.
/// `None`: nothing says so.
pub fn sort(props: &Map<String, Value>, layer: &str, file: &str, shape: Shape) -> Option<Sort> {
    let has = |k: &str| props.contains_key(k);
    // Azgaar's cells and zones, which no name tells apart.
    if shape == Shape::Area && has("biome") && has("height") && has("neighbors") {
        return Some(match text(props, &["type"]).as_str() {
            "island" => Sort::Land,
            // A lake lies in the land: the coast goes around it.
            "lake" => Sort::Land,
            _ => Sort::Sea,
        });
    }
    if shape == Shape::Area && has("cells") && has("color") {
        return Some(ZONES);
    }
    let fits = |s: &Sort| match (shape, s) {
        (_, Sort::No(..)) => true,
        (Shape::Area, _) => matches!(s, Sort::Land | Sort::Sea | Sort::Lake | Sort::State),
        (Shape::Line, _) => matches!(s, Sort::River),
        (Shape::Point, _) => matches!(s, Sort::Town | Sort::Mark(_) | Sort::Name(_)),
    };
    // Our "Places" and their like: a sea or a range as a point is its name.
    let named = |t: &str| {
        // One word only: Azgaar's "sea-monsters" are no sea.
        let words = words(t);
        let is = |list: &[&str]| words.len() == 1 && list.contains(&words[0].as_str());
        if is(&["ocean", "sea", "bay", "gulf", "strait"]) {
            Some(Sort::Name(Kind::Sea))
        } else if is(&["lake"]) {
            Some(Sort::Name(Kind::Lake))
        } else if is(&["river"]) {
            Some(Sort::Name(Kind::River))
        } else if is(&["mountains", "range"]) {
            Some(Sort::Name(Kind::Mountain))
        } else if is(&["fjord"]) {
            Some(Sort::Name(Kind::Fjord))
        } else {
            None
        }
    };
    let own = KINDS.iter().filter_map(|k| match prop(props, &[*k]) {
        Some(Value::String(s)) => Some(s.as_str()),
        _ => None,
    });
    let of_layer = sort_of_text(layer).filter(fits);
    // Landmarks: the collection says that they are, the feature which.
    let of_feature = own.clone().filter(|_| shape == Shape::Point).find_map(|t| named(t).filter(|_| !matches!(of_layer, Some(Sort::Town | Sort::No(..)))));
    let of_feature = of_feature.or_else(|| own.into_iter().find_map(|t| sort_of_text(t).filter(fits)));
    match (of_layer, of_feature) {
        (Some(Sort::Mark(_)) | None, Some(s)) => Some(s),
        (Some(s), _) => Some(s),
        (None, None) => sort_of_text(file).filter(fits).or_else(|| of_shape(props, shape)),
    }
}

/// The last guess: by what it has.
fn of_shape(props: &Map<String, Value>, shape: Shape) -> Option<Sort> {
    match shape {
        // Only Azgaar's rivers have these two.
        Shape::Line if props.contains_key("discharge") && props.contains_key("widthFactor") => Some(Sort::River),
        Shape::Point if number(props, &PEOPLE).is_some() => Some(Sort::Town),
        Shape::Point if !text(props, &NAMES).is_empty() || props.contains_key("icon") => Some(Sort::Mark(LandmarkKind::Other)),
        _ => None,
    }
}

pub const NAMES: [&str; 6] = ["name", "title", "label", "name_en", "nameascii", "burg"];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    Area,
    Line,
    Point,
}
