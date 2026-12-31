//! Writes the page as an SVG: one named group for each layer, texts as texts.

use super::names::Label;
use super::pen::{Path, num};
use super::look::{Line, Rgb};
use super::stamps::Stamp;
use super::symbols::Shape;
use crate::vector::svg_out::{Ids, color, escape};
use glam::DVec2;
use std::fmt::Write;

#[derive(Default)]
pub struct Out {
    pub text: String,
    ids: Ids,
    /// Those that are written already.
    stamps: Vec<String>,
    count: usize,
}

/// The pen for a line, as attributes.
pub fn pen(line: &Line) -> String {
    let mut out = format!("fill=\"none\" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"", color(line.color), num(line.width));
    if !line.dash.is_empty() {
        let dash: Vec<String> = line.dash.iter().map(|&d| num(d)).collect();
        write!(out, " stroke-dasharray=\"{}\"", dash.join(" ")).expect("writing to a String");
    }
    out
}

pub fn filled(c: Rgb) -> String {
    format!("fill=\"{}\"", color(c))
}

impl Out {
    fn put(&mut self, text: std::fmt::Arguments) {
        self.text.write_fmt(text).expect("writing to a String");
    }

    /// A layer. Close it with [`Self::end`].
    pub fn layer(&mut self, name: &str) {
        let id = self.ids.layer(name);
        self.put(format_args!("<g {id}>\n"));
    }

    /// A named group with attributes for all that is in it.
    pub fn group(&mut self, name: &str, attributes: &str) {
        let id = self.ids.named(name);
        self.put(format_args!("<g {id} {attributes}>\n"));
    }

    pub fn end(&mut self) {
        self.text.push_str("</g>\n");
    }

    /// Nothing is written for an empty path.
    pub fn path(&mut self, path: &Path, attributes: &str) {
        if !path.is_empty() {
            self.put(format_args!("<path {attributes} d=\"{}\"/>\n", path.0));
        }
    }

    pub fn named_path(&mut self, name: &str, path: &Path, attributes: &str) {
        if !path.is_empty() {
            let id = self.ids.named(name);
            self.put(format_args!("<path {id} {attributes} d=\"{}\"/>\n", path.0));
        }
    }

    /// Hides everything outside `path` in what refers to it; returns the attribute for that.
    pub fn clip(&mut self, path: &Path) -> String {
        self.count += 1;
        let k = self.count;
        self.put(format_args!("<clipPath id=\"clip{k}\"><path clip-rule=\"evenodd\" d=\"{}\"/></clipPath>\n", path.0));
        format!("clip-path=\"url(#clip{k})\"")
    }

    /// A picture, 4 bytes a pixel, its colours not multiplied with how opaque they are.
    pub fn picture(&mut self, name: &str, rgba: &[u8], width: usize, at: DVec2, size: DVec2) -> Result<(), String> {
        let mut file = Vec::new();
        let mut png = png::Encoder::new(&mut file, width as u32, (rgba.len() / 4 / width) as u32);
        png.set_color(png::ColorType::Rgba);
        png.write_header().and_then(|mut w| w.write_image_data(rgba)).map_err(|e| e.to_string())?;
        let id = self.ids.named(name);
        self.put(format_args!("<image {id} x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" preserveAspectRatio=\"none\" xlink:href=\"data:image/png;base64,{}\"/>\n", num(at.x), num(at.y), num(size.x), num(size.y), base64(&file)));
        Ok(())
    }

    /// An author's drawing, standing on `at`. It is written once, and then only referred to.
    pub fn stamp(&mut self, stamp: &Stamp, at: DVec2, shape: Shape) {
        let id = stamp.id();
        if !self.stamps.iter().any(|s| s == id) {
            self.put(format_args!("<defs><g id=\"{id}\">{}</g></defs>\n", stamp.inside()));
            self.stamps.push(id.into());
        }
        let (scale, to) = stamp.fit(at, shape);
        self.put(format_args!("<use xlink:href=\"#{id}\" transform=\"translate({} {}) scale({scale:.6})\"/>\n", num(to.x), num(to.y)));
    }

    pub fn label(&mut self, l: &Label, halo: Option<(Rgb, f64)>) {
        let font = &l.style.font;
        let mut a = format!("font-family=\"'{}'\" font-size=\"{}\" fill=\"{}\" text-anchor=\"middle\"", font.family, num(l.size), color(l.style.color));
        if font.italic {
            a.push_str(" font-style=\"italic\"");
        }
        if font.weight != 400 {
            write!(a, " font-weight=\"{}\"", font.weight).expect("writing to a String");
        }
        if l.spacing > 0.005 {
            write!(a, " letter-spacing=\"{}\"", num(l.spacing)).expect("writing to a String");
        }
        if let Some((c, width)) = halo.filter(|h| h.1 > 0.0) {
            write!(a, " stroke=\"{}\" stroke-width=\"{}\" stroke-opacity=\"0.8\" stroke-linejoin=\"round\" paint-order=\"stroke\"", color(c), num(width)).expect("writing to a String");
        }
        let id = self.ids.named(&l.text);
        let text = escape(&l.text);
        // The room after the last letter counts for SVG, but it isn't seen.
        let half = l.spacing * 0.5;
        if l.is_straight() {
            let at = l.path[0].midpoint(l.path[1]);
            self.put(format_args!("<text {id} x=\"{}\" y=\"{}\" {a}>{text}</text>\n", num(at.x + half), num(at.y)));
        } else {
            self.count += 1;
            let k = self.count;
            let mut line = Path::default();
            // Straight on at both ends: a letter that finds no line under it is not drawn at all.
            let n = l.path.len();
            let more = l.size * 1.5;
            let mut path = vec![l.path[0] + (l.path[0] - l.path[1]).normalize_or_zero() * more];
            path.extend(&l.path);
            path.push(l.path[n - 1] + (l.path[n - 1] - l.path[n - 2]).normalize_or_zero() * more);
            line.curve(&path);
            let long: f64 = path.windows(2).map(|p| p[0].distance(p[1])).sum();
            self.put(format_args!("<path id=\"line{k}\" fill=\"none\" d=\"{}\"/>\n<text {id} {a}><textPath xlink:href=\"#line{k}\" startOffset=\"{}\">{text}</textPath></text>\n", line.0, num(long * 0.5 + half)));
        }
    }
}

pub(super) fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len() / 3 * 4 + 4);
    for three in bytes.chunks(3) {
        let v = three.iter().fold(0u32, |v, &b| v << 8 | b as u32) << (8 * (3 - three.len()));
        for k in 0..4 {
            out.push(if k <= three.len() { LETTERS[(v >> (18 - 6 * k) & 63) as usize] as char } else { '=' });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn bytes_as_letters() {
        for (bytes, text) in [("", ""), ("M", "TQ=="), ("Ma", "TWE="), ("Man", "TWFu"), ("Many", "TWFueQ==")] {
            assert_eq!(super::base64(bytes.as_bytes()), text);
        }
    }
}
