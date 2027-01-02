//! Shapes as an SVG file, each a path of its own.

use crate::raster::{HALF, INK, LINE, RIM};
use crate::{Arms, Rgb, blazon, shapes, shield_line};
use glam::DVec2;

pub fn svg(a: &Arms) -> String {
    let path = |lines: &[Vec<DVec2>]| -> String {
        let line = |l: &Vec<DVec2>| l.iter().enumerate().map(|(k, p)| format!("{}{:.2} {:.2}", if k == 0 { "M" } else { "L" }, p.x, p.y)).collect::<String>() + "Z";
        lines.iter().map(line).collect()
    };
    let hex = |c: Rgb| format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2]);
    let rim = path(&[shield_line(a.shield)]);
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"{} {} {} {}\" width=\"{}\" height=\"{}\">\n<title>{}</title>\n<clipPath id=\"shield\"><path d=\"{rim}\"/></clipPath>\n<g clip-path=\"url(#shield)\" stroke-linejoin=\"round\">\n",
        -HALF.x, -HALF.y, 2.0 * HALF.x, 2.0 * HALF.y, 8.0 * HALF.x, 8.0 * HALF.y, blazon(a)
    );
    for s in shapes(a) {
        let ink = if s.inked { format!(" stroke=\"{}\" stroke-width=\"{LINE}\"", hex(INK)) } else { String::new() };
        out += &format!("<path fill=\"{}\" fill-rule=\"evenodd\"{ink} d=\"{}\"/>\n", hex(s.fill), path(&s.lines));
    }
    out + &format!("</g>\n<path fill=\"none\" stroke=\"{}\" stroke-width=\"{RIM}\" d=\"{rim}\"/>\n</svg>\n", hex(INK))
}
