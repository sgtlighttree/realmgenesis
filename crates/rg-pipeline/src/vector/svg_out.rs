//! SVG for Adobe Illustrator, Inkscape and Figma.
//!
//! SVG has no layers, only groups. Every [`MapLayer`] becomes one top-level `<g>` whose `id` is
//! the layer's name. What programs make of that (sources in `docs/design/exports-vector.md`):
//! - **Illustrator** opens them as named *groups* inside one "Layer 1". No attribute changes
//!   that; `groups_to_layers.jsx` next to this file turns them into layers in one go.
//! - **Inkscape** makes real layers of them, thanks to its own two attributes.

use super::project::{Projection, Within};
use super::{Feature, MapLayer, Shape};
use crate::alive::symbols::Part;
use glam::{DVec2, DVec3};
use std::collections::HashSet;
use std::fmt::Write;

/// The sheet the layers are drawn on.
#[derive(Clone, Debug)]
pub struct Sheet {
    pub projection: Projection,
    /// Length of the longer side in SVG units (Illustrator reads them as points).
    pub long_side: f64,
    /// A layer "Ocean" with one rectangle at the bottom. Leave it out of files meant for the
    /// coast import, which takes every filled shape as land.
    pub ocean: Option<[u8; 3]>,
    /// Lines are this many times as wide as their style says: that is made for the world map.
    pub line: f64,
    /// Names get an edge in this colour, for sheets on top of a picture.
    pub halo: Option<[u8; 3]>,
}

impl Sheet {
    /// SVG units per unit of the projection.
    fn scale(&self) -> f64 {
        let (lo, hi) = self.projection.frame();
        self.long_side / (hi - lo).max_element()
    }

    /// Width and height in SVG units.
    pub fn size(&self) -> DVec2 {
        let (lo, hi) = self.projection.frame();
        (hi - lo) * self.scale()
    }

    /// From the flat map to the sheet, whose y runs down.
    pub(crate) fn flat(&self, p: DVec2) -> DVec2 {
        let (lo, hi) = self.projection.frame();
        DVec2::new(p.x - lo.x, hi.y - p.y) * self.scale()
    }

    /// Where a direction is on the sheet. It can be outside the frame.
    pub fn place(&self, d: DVec3) -> Option<DVec2> {
        self.projection.project(d).map(|p| self.flat(p))
    }

    /// The place of the world at a point of the sheet; `None` beside a world map.
    pub fn unplace(&self, p: DVec2) -> Option<DVec3> {
        let (lo, hi) = self.projection.frame();
        let p = p / self.scale();
        self.projection.unproject(DVec2::new(lo.x + p.x, hi.y - p.y))
    }

    /// Ground length of an SVG unit (on a world map: at the equator, or in its middle).
    pub fn km_per_unit(&self, radius_km: f64) -> f64 {
        match &self.projection {
            Projection::World(m) => {
                let middle = m.projector.inverse(DVec2::ZERO).and_then(|d| m.projector.stretch(d));
                radius_km / (self.scale() * middle.unwrap_or(1.0))
            }
            Projection::Equirect => std::f64::consts::TAU * radius_km / self.long_side,
            Projection::Regional { .. } => 1.0 / self.scale(),
        }
    }
}

/// The layers as an SVG document.
pub fn svg(layers: &[MapLayer], sheet: &Sheet, title: &str) -> String {
    let (w, h) = sheet.size().into();
    let mut ids = Ids::default();
    let mut out = String::new();
    let mut put = |text: std::fmt::Arguments| out.write_fmt(text).expect("writing to a String");
    put(format_args!("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\" width=\"{0}\" height=\"{1}\" viewBox=\"0 0 {0} {1}\">\n<title>{2}</title>\n", num(w), num(h), escape(title)));
    // The line around the map, where it isn't a rectangle.
    let outline = sheet.projection.outline().map(|line| {
        let points: Vec<String> = line.into_iter().map(|p| sheet.flat(p)).map(|p| format!("{},{}", num(p.x), num(p.y))).collect();
        format!("M{}Z", points.join(" "))
    });
    if let (Some(c), Some(d)) = (sheet.ocean, &outline) {
        put(format_args!("<g {}>\n<path d=\"{d}\" fill=\"{}\"/>\n</g>\n", ids.layer("Ocean"), color(c)));
    } else if let Some(c) = sheet.ocean {
        put(format_args!("<g {}>\n<rect width=\"{}\" height=\"{}\" fill=\"{}\"/>\n</g>\n", ids.layer("Ocean"), num(w), num(h), color(c)));
    }
    for layer in layers {
        let style = &layer.style;
        let fill = style.fill.map_or("none".into(), color);
        put(format_args!("<g {} fill=\"{fill}\" fill-rule=\"evenodd\"", ids.layer(&layer.name)));
        if let Some(c) = style.stroke {
            put(format_args!(" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"", color(c), num(style.stroke_width * sheet.line)));
        }
        if let Some([dash, gap]) = style.dash {
            put(format_args!(" stroke-dasharray=\"{} {}\"", num(dash * sheet.line), num(gap * sheet.line)));
        }
        if layer.features.iter().any(|f| matches!(f.shape, Shape::Text { .. })) {
            put(format_args!(" font-family=\"Helvetica, Arial, sans-serif\" text-anchor=\"middle\""));
            if let Some(c) = sheet.halo {
                put(format_args!(" stroke=\"{}\" stroke-opacity=\"0.75\" stroke-width=\"3\" stroke-linejoin=\"round\" paint-order=\"stroke\"", color(c)));
            }
        }
        put(format_args!(">\n"));
        let within = Within::new(layer, &sheet.projection);
        let mut group = "";
        for f in &layer.features {
            let Some((tag, inside)) = element(f, sheet, &within) else { continue }; // not on this map
            if f.group != group {
                if !group.is_empty() {
                    put(format_args!("</g>\n"));
                }
                if !f.group.is_empty() {
                    put(format_args!("<g {}>\n", ids.named(&f.group)));
                }
                group = &f.group;
            }
            put(format_args!("<{tag} {}", ids.named(&f.name)));
            if matches!(f.shape, Shape::Line { .. }) {
                put(format_args!(" fill=\"none\"")); // on the path itself: the coast import looks there
            }
            if let Some(c) = f.fill {
                put(format_args!(" fill=\"{}\"", color(c)));
            }
            if let Some(w) = f.stroke_width {
                put(format_args!(" stroke-width=\"{}\"", num(w * sheet.line)));
            }
            put(format_args!(" {inside}\n"));
        }
        if !group.is_empty() {
            put(format_args!("</g>\n"));
        }
        put(format_args!("</g>\n"));
    }
    if let Some(d) = &outline {
        put(format_args!("<g {} fill=\"none\" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\">\n<path d=\"{d}\"/>\n</g>\n", ids.layer("Map edge"), color(EDGE), num(1.6 * sheet.line)));
    }
    out.push_str("</svg>\n");
    out
}

/// The line around a world map.
const EDGE: [u8; 3] = [92, 84, 70];

/// The kind of element and the rest of it after its common attributes. `None` when the feature
/// isn't on this map.
fn element(f: &Feature, sheet: &Sheet, within: &Within) -> Option<(&'static str, String)> {
    let on_sheet = |d: DVec3| {
        let size = sheet.size();
        sheet.place(d).filter(|p| p.cmpge(DVec2::ZERO).all() && p.cmple(size).all())
    };
    match f.shape {
        Shape::Area(_) | Shape::Line { .. } => {
            let d = path(f, sheet, within);
            (!d.is_empty()).then(|| ("path", format!("d=\"{d}\"/>")))
        }
        Shape::Point { at, size, square } => {
            let p = on_sheet(at)?;
            Some(if square {
                let corner = p - DVec2::splat(size * 0.5);
                ("rect", format!("x=\"{}\" y=\"{}\" width=\"{2}\" height=\"{2}\"/>", num(corner.x), num(corner.y), num(size)))
            } else {
                ("circle", format!("cx=\"{}\" cy=\"{}\" r=\"{}\"/>", num(p.x), num(p.y), num(size * 0.5)))
            })
        }
        Shape::Symbol { at, size, parts } => {
            let p = on_sheet(at)?;
            let points = |line: &[[f32; 2]]| {
                let one = |q: &[f32; 2]| format!("{},{}", num(p.x + q[0] as f64 * size * 0.5), num(p.y + q[1] as f64 * size * 0.5));
                line.iter().map(one).collect::<Vec<_>>().join(" ")
            };
            // One object for each symbol, made of lines and shapes.
            let part = |part: &Part| match part {
                Part::Line(l) => format!("<path fill=\"none\" d=\"M{}\"/>", points(l)),
                Part::Fill(l) => format!("<path stroke=\"none\" d=\"M{}Z\"/>", points(l)),
            };
            Some(("g", format!(">{}</g>", parts.iter().map(part).collect::<String>())))
        }
        Shape::Text { at, size, spacing, angle_deg } => {
            let p = on_sheet(at)?;
            let (x, y) = (num(p.x), num(p.y));
            // SVG places the line the letters stand on: about a third of their size below the middle.
            let mut out = format!("x=\"{x}\" y=\"{}\" font-size=\"{}\"", num(p.y + size * 0.35), num(size));
            if spacing > 0.0 {
                write!(out, " letter-spacing=\"{}\"", num(spacing)).expect("writing to a String");
            }
            if angle_deg != 0.0 {
                write!(out, " transform=\"rotate({} {x} {y})\"", num(angle_deg)).expect("writing to a String");
            }
            Some(("text", format!("{out}>{}</text>", escape(&f.name))))
        }
    }
}

/// One path per feature, so an area with its holes (or cut in two by the map's edge) stays one
/// object.
fn path(f: &Feature, sheet: &Sheet, within: &Within) -> String {
    let mut d = String::new();
    let mut add = |line: &[DVec2], close: bool| {
        let mut points: Vec<String> = Vec::with_capacity(line.len());
        for &p in line {
            let p = sheet.flat(p);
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
            for poly in within.cut(sheet.projection.region(region)) {
                add(&poly.outer, true);
                poly.holes.iter().for_each(|h| add(h, true));
            }
        }
        Shape::Line { points, closed } => {
            let (rings, pieces) = sheet.projection.line(points, *closed);
            rings.iter().for_each(|r| add(r, true));
            pieces.iter().for_each(|p| add(p, false));
        }
        Shape::Point { .. } | Shape::Symbol { .. } | Shape::Text { .. } => {}
    }
    d
}

/// Two decimals at most: a hundredth of a unit is 100 m on the 4096-wide world map.
fn num(v: f64) -> String {
    let s = format!("{v:.2}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" { "0".into() } else { s.into() }
}

pub(crate) fn color([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

pub(crate) fn escape(s: &str) -> String {
    // Control characters, which come along when text is pasted, make a file that nothing opens.
    let s: String = s.chars().filter(|c| !c.is_control() && !matches!(c, '\u{FFFE}' | '\u{FFFF}')).collect();
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// Names as `id` attributes: unique, and spelled the way Illustrator spells them (a space is
/// `_`, other special characters are their code, as in `_x23_`). The plain name goes into
/// `data-name`, as in Illustrator's own files.
#[derive(Default)]
pub(crate) struct Ids {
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

    pub(crate) fn named(&mut self, name: &str) -> String {
        let id = self.id(name);
        if id == name { format!("id=\"{id}\"") } else { format!("id=\"{id}\" data-name=\"{}\"", escape(name)) }
    }

    pub(crate) fn layer(&mut self, name: &str) -> String {
        format!("{} inkscape:groupmode=\"layer\" inkscape:label=\"{}\"", self.named(name), escape(name))
    }
}

#[cfg(test)]
mod tests {
    use rg_geo::DetMath;
    use super::super::extract::Region;
    use super::super::{tests::eroded_world, tests::ground, tests::layer, Style};
    use super::*;
    use crate::mask::Placement;
    use crate::svg::coverage_from_svg;

    const WORLD: Sheet = Sheet { projection: Projection::Equirect, long_side: 4096.0, ocean: None, line: 1.0, halo: None };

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
            let weight = crate::layers::lat_of_row(k as u32 / w, h).cos_det();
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
            MapLayer::lines("Borders", Style { stroke: Some([255, 0, 0]), stroke_width: 1.0, ..Style::default() }, [("1st".to_string(), line)]),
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
