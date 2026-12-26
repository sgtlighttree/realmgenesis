//! A grid of hexes or squares over a regional map, for tabletop games.
//!
//! The cells have their true size on the ground: `size_km` is the way from the middle of one cell to
//! the middle of the next, so crossing five hexes of 10 km is a walk of 50 km. A regional map is
//! true to area around its middle; 500 km away from there lengths are off by less than 0.1%
//! (`docs/design/games-and-3d.md`).
//!
//! [`Grid::over`] gives plain lines and numbers for whoever draws them; [`add_to`] puts them on a
//! map that is already an SVG.

use rg_geo::DetMath;
use serde::{Deserialize, Serialize};
use std::fmt::Write;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Cells {
    /// Hexes with a flat top, in columns: what most printed hex maps have.
    #[default]
    HexFlat,
    /// Hexes with a corner on top, in rows.
    HexPointed,
    Squares,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Grid {
    pub cells: Cells,
    /// From the middle of a cell to the middle of the next, km.
    pub size_km: f64,
    /// Write its number in every cell: "0304" is column 3, row 4; squares are "C4".
    pub numbers: bool,
    /// Colour of lines and numbers, sRGB.
    pub colour: [u8; 3],
    /// How strong they are, 0 to 1.
    pub strength: f64,
}

impl Default for Grid {
    fn default() -> Self {
        Self { cells: Cells::HexFlat, size_km: 10.0, numbers: true, colour: [40, 32, 24], strength: 0.55 }
    }
}

/// A grid ready to draw. Lengths in km, from the map's north-west corner, y to the south.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Drawn {
    /// Every edge once, joined to lines that are as long as possible.
    pub lines: Vec<Vec<[f64; 2]>>,
    /// The middle of each number, and the number.
    pub numbers: Vec<([f64; 2], String)>,
    /// Height of the numbers' letters.
    pub number_km: f64,
}

/// Sizes to choose from.
pub const SIZES_KM: [f64; 9] = [1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0];

/// More cells than this would only be a tint, and take minutes to draw.
const MOST_CELLS: f64 = 60_000.0;

impl Grid {
    /// With round cells, 20 to 50 of them across a map this wide.
    pub fn fitting(cells: Cells, wide_km: f64) -> Self {
        Self { cells, size_km: SIZES_KM.into_iter().find(|s| wide_km / s <= 50.0).unwrap_or(500.0), ..Default::default() }
    }

    /// The grid over a map of this width and height. Cells at the edges are cut off there.
    pub fn over(&self, size_km: [f64; 2]) -> Result<Drawn, String> {
        let [w, h] = size_km;
        if !(self.size_km > 0.0 && w > 0.0 && h > 0.0) {
            return Err("a grid needs cells and a map with a size".into());
        }
        if w * h / (self.size_km * self.size_km) > MOST_CELLS {
            return Err(format!("cells of {} km are too small for a map of {w:.0} by {h:.0} km", self.size_km));
        }
        let mut out = match self.cells {
            Cells::Squares => self.squares(w, h),
            Cells::HexFlat => self.hexes(w, h),
            // The same grid with x and y exchanged.
            Cells::HexPointed => {
                let mut d = self.hexes(h, w);
                d.lines.iter_mut().flatten().chain(d.numbers.iter_mut().map(|n| &mut n.0)).for_each(|p| p.swap(0, 1));
                d
            }
        };
        out.lines = out.lines.iter().flat_map(|l| cut(l, size_km)).collect();
        // The number stands near the top of its cell, so that the middle stays free for what is there.
        let (up, letters) = match self.cells {
            Cells::HexFlat => (0.36, 0.17),
            Cells::HexPointed => (0.34, 0.17),
            Cells::Squares => (0.36, 0.17),
        };
        out.number_km = letters * self.size_km;
        for n in &mut out.numbers {
            n.0[1] -= up * self.size_km;
        }
        // One that would be cut off by the edge of the map says nothing.
        let (side, top) = (1.3 * out.number_km, 0.6 * out.number_km);
        out.numbers.retain(|(p, _)| p[0] > side && p[0] < w - side && p[1] > top && p[1] < h - top);
        if !self.numbers {
            out.numbers.clear();
        }
        Ok(out)
    }

    fn squares(&self, w: f64, h: f64) -> Drawn {
        let s = self.size_km;
        let (columns, rows) = ((w / s).ceil() as usize, (h / s).ceil() as usize);
        let mut out = Drawn::default();
        out.lines.extend((0..=columns).map(|c| vec![[c as f64 * s, 0.0], [c as f64 * s, h]]));
        out.lines.extend((0..=rows).map(|r| vec![[0.0, r as f64 * s], [w, r as f64 * s]]));
        for c in 0..columns {
            for r in 0..rows {
                out.numbers.push(([(c as f64 + 0.5) * s, (r as f64 + 0.5) * s], format!("{}{}", letters(c), r + 1)));
            }
        }
        out
    }

    /// Hexes with a flat top, in columns that lie three quarters of a hex apart. The second, fourth...
    /// column is half a hex lower. The first hex touches the corner of the map.
    fn hexes(&self, w: f64, h: f64) -> Drawn {
        let across = self.size_km; // from the flat top to the flat bottom
        let side = across / 3f64.sqrt();
        let step = 1.5 * side;
        let columns = ((w - 0.5 * side) / step).ceil().max(1.0) as i64 + 1;
        let rows = (h / across).ceil() as i64 + 1;
        // Left end of the flat top of hex (c, r), the top left corner.
        let corner = |c: i64, r: i64| [0.5 * side + c as f64 * step, (r as f64 + 0.5 * (c.rem_euclid(2)) as f64) * across];
        let mut out = Drawn::default();
        // Each hex has its left three edges drawn as one zigzag down the column, and its top.
        for c in 0..=columns {
            let mut zigzag = Vec::new();
            for r in -1..=rows {
                let [x, y] = corner(c, r);
                zigzag.extend([[x, y], [x - 0.5 * side, y + 0.5 * across]]);
            }
            out.lines.push(zigzag);
            for r in -1..=rows {
                let [x, y] = corner(c, r);
                out.lines.push(vec![[x, y], [x + side, y]]);
            }
        }
        let digits = if columns.max(rows) > 99 { 3 } else { 2 };
        for c in 0..columns {
            for r in 0..rows {
                let [x, y] = corner(c, r);
                // Column first also where the hexes lie on their side.
                let (a, b) = if self.cells == Cells::HexPointed { (r + 1, c + 1) } else { (c + 1, r + 1) };
                out.numbers.push(([x + 0.5 * side, y + 0.5 * across], format!("{a:0digits$}{b:0digits$}")));
            }
        }
        out
    }

    /// For the legend: "1 hex = 10 km".
    pub fn legend(&self) -> String {
        let cell = if self.cells == Cells::Squares { "square" } else { "hex" };
        format!("1 {cell} = {} km", (self.size_km * 100.0).round() / 100.0)
    }

    /// The grid as one SVG group, for a map whose units are `km_per_unit` long.
    pub fn svg_group(&self, size_km: [f64; 2], km_per_unit: f64) -> Result<String, String> {
        let drawn = self.over(size_km)?;
        let [r, g, b] = self.colour;
        let of = |km: f64| km / km_per_unit;
        // Thin lines over small cells, but never thinner than a printer can show.
        let line = (of(self.size_km) * 0.012).clamp(0.35, 1.5);
        let mut out = format!("<g id=\"Grid\" data-name=\"{}\" opacity=\"{:.2}\">\n", self.legend(), self.strength.clamp(0.0, 1.0));
        let mut put = |text: std::fmt::Arguments| out.write_fmt(text).expect("writing to a String");
        put(format_args!("<path fill=\"none\" stroke=\"#{r:02x}{g:02x}{b:02x}\" stroke-width=\"{line:.2}\" stroke-linejoin=\"round\" d=\""));
        for l in &drawn.lines {
            for (k, p) in l.iter().enumerate() {
                put(format_args!("{}{:.2},{:.2}", if k == 0 { "M" } else { " " }, of(p[0]), of(p[1])));
            }
        }
        put(format_args!("\"/>\n"));
        if !drawn.numbers.is_empty() {
            let size = of(drawn.number_km);
            put(format_args!("<g id=\"Grid_numbers\" fill=\"#{r:02x}{g:02x}{b:02x}\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{size:.2}\" text-anchor=\"middle\">\n"));
            for (p, text) in &drawn.numbers {
                // SVG places the line the letters stand on, a third of their size below their middle.
                put(format_args!("<text x=\"{:.2}\" y=\"{:.2}\">{text}</text>\n", of(p[0]), of(p[1]) + 0.35 * size));
            }
            put(format_args!("</g>\n"));
        }
        put(format_args!("</g>\n"));
        Ok(out)
    }
}

/// Put a grid on top of a regional map: an SVG that is `size_km` wide and high and has no margins
/// (`vector::export_region` makes such). Maps with a frame use [`Grid::svg_group`] themselves.
pub fn add_to(svg: &str, size_km: [f64; 2], grid: &Grid) -> Result<String, String> {
    let no_map = "this is not a map from this program";
    let end = svg.rfind("</svg>").ok_or(no_map)?;
    let width = svg.split_once("viewBox=\"0 0 ").and_then(|v| v.1.split(' ').next()?.parse::<f64>().ok()).filter(|w| *w > 0.0).ok_or(no_map)?;
    Ok(format!("{}{}{}", &svg[..end], grid.svg_group(size_km, size_km[0] / width)?, &svg[end..]))
}

/// A to Z, then AA, AB...
fn letters(mut column: usize) -> String {
    let mut out = String::new();
    loop {
        out.insert(0, (b'A' + (column % 26) as u8) as char);
        if column < 26 {
            return out;
        }
        column = column / 26 - 1;
    }
}

/// The parts of a line inside the map.
fn cut(line: &[[f64; 2]], size: [f64; 2]) -> Vec<Vec<[f64; 2]>> {
    let mut out: Vec<Vec<[f64; 2]>> = Vec::new();
    for pair in line.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        // Liang-Barsky: the share of the piece from which and to which it is inside.
        let (mut from, mut to) = (0.0f64, 1.0f64);
        for k in 0..2 {
            let d = b[k] - a[k];
            for (toward, room) in [(-d, a[k]), (d, size[k] - a[k])] {
                if toward > 0.0 {
                    to = to.min(room / toward);
                } else if toward < 0.0 {
                    from = from.max(room / toward);
                } else if room < 0.0 {
                    to = -1.0;
                }
            }
        }
        let length = (b[0] - a[0]).hypot_det(b[1] - a[1]);
        if (to - from) * length < 1e-9 * size[0] {
            continue;
        }
        let at = |t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
        match out.last_mut() {
            Some(l) if from == 0.0 && l[l.len() - 1] == a => l.push(at(to)),
            _ => out.push(vec![at(from), at(to)]),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn lengths(d: &Drawn) -> f64 {
        d.lines.iter().flat_map(|l| l.windows(2)).map(|p| (p[1][0] - p[0][0]).hypot_det(p[1][1] - p[0][1])).sum()
    }

    /// Middles of neighbouring cells lie `size_km` apart, also across columns.
    #[test]
    fn cells_have_their_true_size() {
        for cells in [Cells::HexFlat, Cells::HexPointed, Cells::Squares] {
            let g = Grid { cells, size_km: 12.0, ..Default::default() };
            let d = g.over([200.0, 150.0]).unwrap();
            let next: Vec<f64> = d.numbers.iter().map(|a| d.numbers.iter().filter(|b| b.1 != a.1).map(|b| (a.0[0] - b.0[0]).hypot_det(a.0[1] - b.0[1])).fold(f64::MAX, f64::min)).collect();
            assert!(next.iter().all(|n| (n - 12.0).abs() < 1e-9), "{cells:?}");
            // A hex has more neighbours than a square.
            let of = |a: &([f64; 2], String)| d.numbers.iter().filter(|b| ((a.0[0] - b.0[0]).hypot_det(a.0[1] - b.0[1]) - 12.0).abs() < 1e-6).count();
            assert_eq!(d.numbers.iter().map(of).max(), Some(if cells == Cells::Squares { 4 } else { 6 }));
            let all: BTreeSet<&String> = d.numbers.iter().map(|n| &n.1).collect();
            assert_eq!(all.len(), d.numbers.len(), "every number once");
        }
    }

    /// No edge is drawn twice and none is missing: the length of all lines is what an endless grid
    /// has on such an area: 2 / size for each km², for hexes as for squares.
    #[test]
    fn every_edge_once() {
        for cells in [Cells::HexFlat, Cells::HexPointed, Cells::Squares] {
            let d = Grid { cells, size_km: 5.0, ..Default::default() }.over([1000.0, 800.0]).unwrap();
            let expected = 2.0 / 5.0 * 1000.0 * 800.0;
            assert!((lengths(&d) / expected - 1.0).abs() < 0.02, "{cells:?}: {} for {expected}", lengths(&d));
            assert!(d.lines.iter().flatten().all(|p| p[0] > -1e-6 && p[1] > -1e-6 && p[0] < 1000.0 + 1e-6 && p[1] < 800.0 + 1e-6), "all inside the map");
        }
    }

    #[test]
    fn numbers_and_words() {
        assert_eq!([0, 25, 26, 51, 52, 701, 702].map(letters), ["A", "Z", "AA", "AZ", "BA", "ZZ", "AAA"]);
        let g = Grid::default();
        assert_eq!(g.legend(), "1 hex = 10 km");
        let first = g.over([100.0, 100.0]).unwrap().numbers;
        assert!(first.iter().any(|n| n.1 == "0304"));
        assert!(g.over([20_000.0, 20_000.0]).is_err(), "far too many");
        assert!(Grid { size_km: 0.0, ..g }.over([10.0, 10.0]).is_err());
        assert!(Grid { numbers: false, ..g }.over([100.0, 100.0]).unwrap().numbers.is_empty());
        let svg = g.svg_group([100.0, 60.0], 0.1).unwrap();
        assert!(svg.starts_with("<g id=\"Grid\"") && svg.contains(">0304<") && svg.ends_with("</g>\n"));
        let map = add_to("<svg width=\"1000\" viewBox=\"0 0 1000 600\">\n</svg>\n", [100.0, 60.0], &g).unwrap();
        assert!(map.contains(&svg) && map.ends_with("</svg>\n"));
        assert!(add_to("<p>", [100.0, 60.0], &g).is_err());
    }
}
