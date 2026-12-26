//! GeoJSON after RFC 7946: longitude and latitude in degrees, outer rings counter-clockwise and
//! holes clockwise (§3.1.6), nothing across the 180° meridian (§3.1.9).
//!
//! The RFC fixes the coordinates to Earth's WGS 84. A made-up planet keeps the degrees, but GIS
//! tools will measure lengths on it as if it had Earth's size. The areas and lengths among the
//! properties are the planet's own.

use super::project::{DEGREE_STEPS, Projection, Within};
use super::{MapLayer, Shape};
use glam::DVec2;
use serde_json::{Map, Value};

/// A layer as one FeatureCollection, a feature per line of text.
pub fn geojson(layer: &MapLayer) -> String {
    let within = Within::new(layer, &Projection::Equirect);
    let mut features = Vec::new();
    for f in &layer.features {
        let geometry = match &f.shape {
            Shape::Area(region) => {
                let polys = within.cut(Projection::Equirect.region(region));
                let parts = polys.iter().filter_map(|p| {
                    let outer = ring(&p.outer)?;
                    Some(format!("[{}]", std::iter::once(outer).chain(p.holes.iter().filter_map(|h| ring(h))).collect::<Vec<_>>().join(",")))
                });
                one_or_many("Polygon", parts.collect())
            }
            Shape::Line { points, closed } => {
                let (rings, pieces) = Projection::Equirect.line(points, *closed);
                one_or_many("LineString", rings.iter().filter_map(|r| ring(r)).chain(pieces.iter().filter_map(|p| line(p))).collect())
            }
            Shape::Point { at, .. } | Shape::Symbol { at, .. } | Shape::Text { at, .. } => {
                let at = Projection::Equirect.project(*at).map(|p| positions(&[p]).remove(0));
                at.map(|p| format!("{{\"type\":\"Point\",\"coordinates\":{p}}}"))
            }
        };
        let Some(geometry) = geometry else { continue };
        let mut props = Map::new();
        props.insert("name".into(), f.name.as_str().into());
        if !f.group.is_empty() {
            props.insert("group".into(), f.group.as_str().into());
        }
        props.extend(f.props.iter().cloned());
        features.push(format!("{{\"type\":\"Feature\",\"properties\":{},\"geometry\":{geometry}}}", Value::Object(props)));
    }
    // `name` is not in the RFC, but allowed there (§6.1), and QGIS and GDAL show it.
    format!("{{\"type\":\"FeatureCollection\",\"name\":{},\"features\":[\n{}\n]}}\n", Value::from(layer.name.as_str()), features.join(",\n"))
}

fn one_or_many(kind: &str, mut parts: Vec<String>) -> Option<String> {
    match parts.len() {
        0 => None,
        1 => Some(format!("{{\"type\":\"{kind}\",\"coordinates\":{}}}", parts.remove(0))),
        _ => Some(format!("{{\"type\":\"Multi{kind}\",\"coordinates\":[{}]}}", parts.join(","))),
    }
}

fn positions(points: &[DVec2]) -> Vec<String> {
    let mut out: Vec<String> = Vec::with_capacity(points.len() + 1);
    for p in points {
        // Through a rounded number, so that there is no "-0.00000" and no trailing zeros.
        let round = |v: f64| (v * DEGREE_STEPS).round() / DEGREE_STEPS + 0.0;
        let text = format!("[{},{}]", round(p.x), round(p.y));
        if out.last() != Some(&text) {
            out.push(text);
        }
    }
    out
}

fn line(points: &[DVec2]) -> Option<String> {
    let p = positions(points);
    (p.len() >= 2).then(|| format!("[{}]", p.join(",")))
}

/// A closed ring: the first position again at the end.
fn ring(points: &[DVec2]) -> Option<String> {
    let mut p = positions(points);
    if p.len() > 1 && p.first() == p.last() {
        p.pop();
    }
    if p.len() < 3 {
        return None;
    }
    p.push(p[0].clone());
    Some(format!("[{}]", p.join(",")))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::super::project::signed_area2;
    use super::super::{rivers::river_layer, tests::eroded_world, tests::ground, tests::layer};
    use super::*;

    pub fn numbers(ring: &Value) -> Vec<DVec2> {
        ring.as_array().unwrap().iter().map(|p| DVec2::new(p[0].as_f64().unwrap(), p[1].as_f64().unwrap())).collect()
    }

    /// Everything the RFC asks of a geometry, checked on the written text.
    fn check(text: &str) -> Vec<Value> {
        let v: Value = serde_json::from_str(text).unwrap();
        assert_eq!(v["type"], "FeatureCollection");
        let features = v["features"].as_array().unwrap().clone();
        for f in &features {
            assert_eq!(f["type"], "Feature");
            let c = &f["geometry"]["coordinates"];
            let kind = f["geometry"]["type"].as_str().unwrap();
            let parts: Vec<Value> = if kind.starts_with("Multi") { c.as_array().unwrap().clone() } else { vec![c.clone()] };
            for part in &parts {
                let lines: Vec<Vec<DVec2>> = if kind.ends_with("Polygon") { part.as_array().unwrap().iter().map(numbers).collect() } else { vec![numbers(part)] };
                for (k, l) in lines.iter().enumerate() {
                    assert!(l.iter().all(|p| p.x.abs() <= 180.0 && p.y.abs() <= 90.0));
                    // Only a step along a pole may be long.
                    assert!(l.windows(2).all(|s| (s[0].x - s[1].x).abs() < 180.0 || s[0].y.abs() == 90.0), "crosses 180°");
                    if kind.ends_with("Polygon") {
                        assert!(l.len() >= 4 && l[0] == l[l.len() - 1], "closed");
                        assert_eq!(signed_area2(&l[..l.len() - 1]) > 0.0, k == 0, "right-hand rule");
                    } else {
                        assert!(l.len() >= 2);
                    }
                }
            }
        }
        features
    }

    #[test]
    fn follows_rfc_7946() {
        let world = eroded_world();
        let layers = ground();
        let land = check(&geojson(layer(layers, "Land")));
        assert_eq!(land.len(), layer(layers, "Land").features.len());
        assert!(land[0]["properties"]["area_km2"].as_f64().unwrap() > 1e6);
        check(&geojson(layer(layers, "Lakes")));
        assert!(!check(&geojson(layer(layers, "Contours"))).is_empty());
        assert!(!check(&geojson(&river_layer(world))).is_empty());
    }
}
