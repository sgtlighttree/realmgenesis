//! SVG for Adobe Illustrator, Inkscape and Figma.
//!
//! SVG has no layers, only groups. Every [`MapLayer`] becomes one top-level `<g>` whose `id` is
//! the layer's name. What programs make of that (sources in `docs/design/exports-vector.md`):
//! - **Illustrator** opens them as named *groups* inside one "Layer 1". No attribute changes
//!   that; `groups_to_layers.jsx` next to this file turns them into layers in one go.
//! - **Inkscape** makes real layers of them, thanks to its own two attributes.

use super::project::Projection;
use super::{Feature, MapLayer, Shape};
use glam::DVec2;
use std::collections::HashSet;
use std::fmt::Write;

/// The sheet the layers are drawn on.
#[derive(Clone, Copy, Debug)]
pub struct Sheet {
    pub projection: Projection,
    /// Length of the longer side in SVG units (Illustrator reads them as points).
    pub long_side: f64,
    /// A layer "Ocean" with one rectangle at the bottom. Leave it out of files meant for the
    /// coast import, which takes every filled shape as land.
    pub ocean: Option<[u8; 3]>,
}

/// The layers as an SVG document.
pub fn svg(layers: &[MapLayer], sheet: &Sheet, title: &str) -> String {
    let (lo, hi) = sheet.projection.frame();
    let size = hi - lo;
    let scale = sheet.long_side / size.max_element();
    let (w, h) = (size.x * scale, size.y * scale);
    // SVG's y runs down.
    let place = |p: DVec2| DVec2::new((p.x - lo.x) * scale, (hi.y - p.y) * scale);
    let mut ids = Ids::default();
    let mut out = String::new();
    let mut put = |text: std::fmt::Arguments| out.write_fmt(text).expect("writing to a String");
    put(format_args!("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\" width=\"{0}\" height=\"{1}\" viewBox=\"0 0 {0} {1}\">\n<title>{2}</title>\n", num(w), num(h), escape(title)));
    if let Some(c) = sheet.ocean {
        put(format_args!("<g {}>\n<rect width=\"{}\" height=\"{}\" fill=\"{}\"/>\n</g>\n", ids.layer("Ocean"), num(w), num(h), color(c)));
    }
    for layer in layers {
        let style = &layer.style;
        let fill = style.fill.map_or("none".into(), color);
        put(format_args!("<g {} fill=\"{fill}\" fill-rule=\"evenodd\"", ids.layer(&layer.name)));
        if let Some(c) = style.stroke {
            put(format_args!(" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"", color(c), num(style.stroke_width)));
        }
        put(format_args!(">\n"));
        let mut group = "";
        for f in &layer.features {
            let d = path(f, sheet, &place);
            if d.is_empty() {
                continue; // not on this map
            }
            if f.group != group {
                if !group.is_empty() {
                    put(format_args!("</g>\n"));
                }
                if !f.group.is_empty() {
                    put(format_args!("<g {}>\n", ids.named(&f.group)));
                }
                group = &f.group;
            }
            put(format_args!("<path {}", ids.named(&f.name)));
            if matches!(f.shape, Shape::Line { .. }) {
                put(format_args!(" fill=\"none\"")); // on the path itself: the coast import looks there
            }
            if let Some(c) = f.fill {
                put(format_args!(" fill=\"{}\"", color(c)));
            }
            if let Some(w) = f.stroke_width {
                put(format_args!(" stroke-width=\"{}\"", num(w)));
            }
            put(format_args!(" d=\"{d}\"/>\n"));
        }
        if !group.is_empty() {
            put(format_args!("</g>\n"));
        }
        put(format_args!("</g>\n"));
    }
    out.push_str("</svg>\n");
    out
}

/// One path per feature, so an area with its holes (or cut in two by the map's edge) stays one
/// object.
fn path(f: &Feature, sheet: &Sheet, place: &dyn Fn(DVec2) -> DVec2) -> String {
    let mut d = String::new();
    let mut add = |line: &[DVec2], close: bool| {
        let mut points: Vec<String> = Vec::with_capacity(line.len());
        for &p in line {
            let p = place(p);
            let text = format!("{},{}", num(p.x), num(p.y));
            if points.last() != Some(&text) {
                points.push(text);
            }
        }
        if close && points.len() > 1 && points.first() == points.last() {
            points.pop();
        }
        // Smaller than the rounding: a speck.
        if points.len() >= if close { 3 } else { 2 } {
            d.push('M');
            d.push_str(&points.join(" "));
            if close {
                d.push('Z');
            }
        }
    };
    match &f.shape {
        Shape::Area(region) => {
            for poly in sheet.projection.region(region) {
                add(&poly.outer, true);
                poly.holes.iter().for_each(|h| add(h, true));
            }
        }
        Shape::Line { points, closed } => {
            let (rings, pieces) = sheet.projection.line(points, *closed);
            rings.iter().for_each(|r| add(r, true));
            pieces.iter().for_each(|p| add(p, false));
        }
    }
    d
}

/// Two decimals at most: a hundredth of a unit is 100 m on the 4096-wide world map.
fn num(v: f64) -> String {
    let s = format!("{v:.2}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" { "0".into() } else { s.into() }
}

fn color([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// Names as `id` attributes: unique, and spelled the way Illustrator spells them (a space is
/// `_`, other special characters are their code, as in `_x23_`). The plain name goes into
/// `data-name`, as in Illustrator's own files.
#[derive(Default)]
struct Ids {
    used: HashSet<String>,
}

impl Ids {
    fn id(&mut self, name: &str) -> String {
        let mut id = String::new();
        for (k, c) in name.chars().enumerate() {
            match c {
                ' ' => id.push('_'),
                '0'..='9' | '-' | '.' if k > 0 => id.push(c),
                'a'..='z' | 'A'..='Z' => id.push(c),
                _ => write!(id, "_x{:X}_", c as u32).expect("writing to a String"),
            }
        }
        if id.is_empty() {
            id.push('_');
        }
        let mut unique = id.clone();
        let mut k = 2;
        while !self.used.insert(unique.clone()) {
            unique = format!("{id}_{k}");
            k += 1;
        }
        unique
    }

    fn named(&mut self, name: &str) -> String {
        let id = self.id(name);
        if id == name { format!("id=\"{id}\"") } else { format!("id=\"{id}\" data-name=\"{}\"", escape(name)) }
    }

    fn layer(&mut self, name: &str) -> String {
        format!("{} inkscape:groupmode=\"layer\" inkscape:label=\"{}\"", self.named(name), escape(name))
    }
}

#[cfg(test)]
mod tests {
    use super::super::extract::Region;
    use super::super::{tests::eroded_world, tests::ground, tests::layer, Style};
    use super::*;
    use crate::mask::Placement;
    use crate::svg::coverage_from_svg;
    use glam::DVec3;

    const WORLD: Sheet = Sheet { projection: Projection::Equirect, long_side: 4096.0, ocean: None };

    /// The exported coast goes back in through the coast import and gives the same land.
    #[test]
    fn coast_imports_again() {
        let world = eroded_world();
        let layers = ground();
        let text = svg(&layers[..1], &WORLD, "coast");
        assert_eq!(layer(layers, "Land").name, layers[0].name);
        let (cover, w, h, _) = coverage_from_svg(text.as_bytes(), &Placement::WorldEquirect).unwrap();
        let heights = crate::export_raster::RasterRows::new(world, w).unwrap().heights(0, h);
        let (mut wrong, mut land) = (0.0, 0.0);
        for (k, (&c, &height)) in cover.iter().zip(&heights).enumerate() {
            let weight = crate::layers::lat_of_row(k as u32 / w, h).cos();
            land += weight * (height > 0.0) as u32 as f64;
            wrong += weight * ((c > 0.5) != (height > 0.0)) as u32 as f64;
        }
        println!("coast there and back: {:.3}% of the land area differs", 100.0 * wrong / land);
        assert!(wrong / land < 0.005, "{}", wrong / land);
    }

    #[test]
    fn borders_can_be_layers_and_names_stay_unique() {
        let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
        let square = |lat: f64, lon: f64| vec![vec![at(lat, lon), at(lat, lon + 10.0), at(lat + 10.0, lon + 10.0), at(lat + 10.0, lon)]];
        let line: Vec<DVec3> = vec![at(0.0, 170.0), at(5.0, -175.0)];
        let layers = [
            MapLayer::polygons("States", Style::default(), [("Över & Out".to_string(), square(0.0, 0.0)), ("Same".into(), square(20.0, 175.0)), ("Same".into(), square(0.0, 40.0))]),
            MapLayer::lines("Borders", Style { stroke: Some([255, 0, 0]), stroke_width: 1.0, fill: None }, [("1st".to_string(), line)]),
        ];
        let text = svg(&layers, &WORLD, "a < b");
        for part in ["<title>a &lt; b</title>", "id=\"States\"", "id=\"_xD6_ver__x26__Out\" data-name=\"Över &amp; Out\"", "id=\"Same\"", "id=\"Same_2\"", "id=\"_x31_st\"", "stroke=\"#ff0000\""] {
            assert!(text.contains(part), "{part} in {text}");
        }
        let line = text.lines().find(|l| l.contains("1st")).unwrap();
        assert_eq!(line.matches('M').count(), 2, "cut at 180°: {line}");
        // Two of the areas are whole, the one over 180° is one path in two parts.
        let Shape::Area(Region { rings }) = &layers[0].features[1].shape else { panic!() };
        assert_eq!(Projection::Equirect.region(&Region { rings: rings.clone() }).len(), 2);
    }
}
