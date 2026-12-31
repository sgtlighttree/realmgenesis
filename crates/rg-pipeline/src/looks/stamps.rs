//! An author's own drawings for the symbols on a map, as SVG or PNG. They are part of the look, so
//! that a look stays one file, and a map keeps them whatever happens to the original.
//!
//! What comes in is never written out as it is: `usvg` reads it and writes a plain copy (paths,
//! gradients, pictures inside the file). Scripts, links and references to other files don't
//! survive that.

use super::symbols::{Kind, Shape};
use super::{Rgba, draw_tree};
use glam::DVec2;
use resvg::usvg::{self, ImageHrefResolver, Options, Tree, WriteOptions};
use serde::{Deserialize, Serialize};
use std::path::Path;
use std::sync::Arc;

/// The most drawings for one kind of symbol.
pub const MOST: usize = 12;
/// The longest a clean drawing may be: one that is on the map 3000 times has to be quick to draw.
const MOST_BYTES: usize = 600_000;
/// Pictures are made smaller to this many pixels. A symbol is at most 1 cm wide on paper.
const MOST_PIXELS: usize = 512;

/// One drawing. Cheap to copy.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(try_from = "Kept", into = "Kept")]
pub struct Stamp(Arc<Art>);

#[derive(Debug)]
struct Art {
    name: String,
    /// Different for different drawings, the same on every computer.
    id: String,
    /// The clean copy, a whole SVG document.
    svg: String,
    /// What is drawn, in the units of the document.
    from: DVec2,
    size: DVec2,
}

/// As it is in a file.
#[derive(Clone, Serialize, Deserialize)]
struct Kept {
    name: String,
    svg: String,
}

impl TryFrom<Kept> for Stamp {
    type Error = String;

    fn try_from(k: Kept) -> Result<Self, String> {
        Self::from_svg(&k.name, k.svg.as_bytes(), None)
    }
}

impl From<Stamp> for Kept {
    fn from(s: Stamp) -> Self {
        Self { name: s.0.name.clone(), svg: s.0.svg.clone() }
    }
}

impl PartialEq for Stamp {
    fn eq(&self, other: &Self) -> bool {
        // Most often it is the very same one: looks are compared in every frame.
        Arc::ptr_eq(&self.0, &other.0) || (&self.0.name, &self.0.svg) == (&other.0.name, &other.0.svg)
    }
}

impl Stamp {
    /// Read a drawing: `.svg` or `.png`.
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let name = path.file_stem().map_or_else(|| "Drawing".into(), |n| n.to_string_lossy().chars().take(60).collect::<String>());
        let bytes = std::fs::read(path).map_err(|e| format!("can't read {}: {e}", path.display()))?;
        if bytes.starts_with(b"\x89PNG") { Self::from_png(&name, &bytes) } else { Self::from_svg(&name, &bytes, path.parent()) }.map_err(|e| format!("{name}: {e}"))
    }

    /// `beside`: the folder where the drawing's linked pictures are. Without it, links are ignored.
    fn from_svg(name: &str, bytes: &[u8], beside: Option<&Path>) -> Result<Self, String> {
        let mut options = Options { fontdb: super::fonts::database(), resources_dir: beside.map(Path::to_owned), ..Default::default() };
        if beside.is_none() {
            options.image_href_resolver = ImageHrefResolver { resolve_string: Box::new(|_, _| None), ..Default::default() };
        }
        let tree = Tree::from_data(bytes, &options).map_err(|e| format!("this is not an SVG drawing: {e}"))?;
        Self::of(name, &tree)
    }

    fn of(name: &str, tree: &Tree) -> Result<Self, String> {
        let seen = tree.root().abs_layer_bounding_box().ok_or("nothing is drawn in it")?;
        let number = |v: f32| v.is_finite() && v.abs() < 1.0e6;
        if !(number(seen.x()) && number(seen.y()) && (1.0e-3..1.0e6).contains(&seen.width()) && (1.0e-3..1.0e6).contains(&seen.height())) {
            return Err("its size can't be drawn".into());
        }
        let svg = without_empty_groups(&tree.to_string(&WriteOptions { indent: usvg::Indent::None, ..Default::default() }));
        if svg.len() > MOST_BYTES {
            return Err("it has too many points. Simplify it, or save it as a PNG".into());
        }
        // FNV-1a.
        let hash = svg.bytes().fold(0xcbf2_9ce4_8422_2325_u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3));
        Ok(Self(Arc::new(Art { name: name.into(), id: format!("own-{hash:016x}"), svg, from: DVec2::new(seen.x() as f64, seen.y() as f64), size: DVec2::new(seen.width() as f64, seen.height() as f64) })))
    }

    fn from_png(name: &str, bytes: &[u8]) -> Result<Self, String> {
        let picture = smaller(clear_paper(read_png(bytes)?))?;
        let high = picture.pixels.len() / 4 / picture.width as usize;
        let mut file = Vec::new();
        let mut png = png::Encoder::new(&mut file, picture.width, high as u32);
        png.set_color(png::ColorType::Rgba);
        png.write_header().and_then(|mut w| w.write_image_data(&picture.pixels)).map_err(|e| e.to_string())?;
        let svg = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"{0}\" height=\"{high}\"><image width=\"{0}\" height=\"{high}\" xlink:href=\"data:image/png;base64,{1}\"/></svg>", picture.width, super::out::base64(&file));
        Self::from_svg(name, svg.as_bytes(), None)
    }

    pub fn name(&self) -> &str {
        &self.0.name
    }

    /// Different for different drawings, the same on every computer.
    pub fn id(&self) -> &str {
        &self.0.id
    }

    /// What is inside the document, its own names made different from those of all other drawings.
    pub(super) fn inside(&self) -> String {
        let id = self.id();
        let svg = &self.0.svg;
        let from = svg.find("<svg").and_then(|k| Some(k + svg[k..].find('>')? + 1)).unwrap_or(svg.len());
        let to = svg.rfind("</svg>").unwrap_or(from).max(from);
        svg[from..to].replace(" id=\"", &format!(" id=\"{id}-")).replace("url(#", &format!("url(#{id}-")).replace("href=\"#", &format!("href=\"#{id}-"))
    }

    /// How much larger or smaller it is drawn to fill the room of a symbol, and where its corner
    /// goes: it stands with the middle of its foot on `at`.
    pub(super) fn fit(&self, at: DVec2, shape: Shape) -> (f64, DVec2) {
        let a = &*self.0;
        let scale = (shape.size * 1.05 / a.size.x).min(shape.height * 1.25 / a.size.y);
        (scale, at - (a.from + DVec2::new(a.size.x * 0.5, a.size.y)) * scale)
    }

    /// For a button, `side` pixels wide and high.
    pub fn picture(&self, side: u32) -> Result<Rgba, String> {
        let (scale, to) = self.fit(DVec2::new(side as f64 * 0.5, side as f64), Shape { size: side as f64 / 1.05, height: side as f64 / 1.25, line: 1.0 });
        let svg = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"{side}\" height=\"{side}\"><g transform=\"translate({} {}) scale({scale})\">{}</g></svg>", to.x, to.y, self.inside());
        draw_tree(&super::tree_of(&svg)?, 1.0)
    }
}

/// Groups that do nothing go: `usvg` adds one around a picture each time it reads it, and a drawing
/// has to stay the same however often its file is read.
fn without_empty_groups(svg: &str) -> String {
    let mut out = String::with_capacity(svg.len());
    // For each open group: does it stay?
    let mut open = Vec::new();
    for tag in svg.split_inclusive('>') {
        let stays = if tag.ends_with("</g>") {
            open.pop().unwrap_or(true)
        } else if tag.ends_with("<g>") {
            open.push(false);
            false
        } else {
            if tag.starts_with("<g ") && !tag.ends_with("/>") {
                open.push(true);
            }
            true
        };
        if stays {
            out.push_str(tag);
        }
    }
    out
}

/// An author's drawings of one kind of thing.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Own {
    pub kind: Kind,
    pub stamps: Vec<Stamp>,
}

fn read_png(bytes: &[u8]) -> Result<Rgba, String> {
    let wrong = |e: png::DecodingError| format!("this PNG can't be read: {e}");
    let mut png = png::Decoder::new(std::io::Cursor::new(bytes));
    png.set_transformations(png::Transformations::EXPAND | png::Transformations::STRIP_16 | png::Transformations::ALPHA);
    let mut reader = png.read_info().map_err(wrong)?;
    let (w, h) = (reader.info().width, reader.info().height);
    if w as u64 * h as u64 > 60_000_000 {
        return Err(format!("{w} × {h} pixels are too many"));
    }
    let mut data = vec![0; reader.output_buffer_size().ok_or("this PNG is too large")?];
    let frame = reader.next_frame(&mut data).map_err(wrong)?;
    data.truncate(frame.buffer_size());
    let pixels = match frame.color_type {
        png::ColorType::Rgba => data,
        png::ColorType::GrayscaleAlpha => data.chunks_exact(2).flat_map(|p| [p[0], p[0], p[0], p[1]]).collect(),
        png::ColorType::Rgb => data.chunks_exact(3).flat_map(|p| [p[0], p[1], p[2], 255]).collect(),
        png::ColorType::Grayscale => data.iter().flat_map(|&v| [v, v, v, 255]).collect(),
        png::ColorType::Indexed => return Err("this PNG can't be read".into()),
    };
    Ok(Rgba { width: w, pixels })
}

/// A scan has no clear places. White becomes clear in it, and gray half clear, as if the ink were
/// lifted off the paper.
fn clear_paper(mut p: Rgba) -> Rgba {
    if p.pixels.chunks_exact(4).all(|c| c[3] == 255) {
        for c in p.pixels.chunks_exact_mut(4) {
            // Paper is never quite white.
            const PAPER: f32 = 235.0;
            let lightest = c[0].min(c[1]).min(c[2]) as f32;
            let ink = (1.0 - lightest / PAPER).clamp(0.0, 1.0);
            if ink > 0.0 {
                c[..3].iter_mut().for_each(|v| *v = ((*v as f32 - (1.0 - ink) * PAPER) / ink).clamp(0.0, 255.0).round() as u8);
            }
            c[3] = (ink * 255.0).round() as u8;
        }
    }
    p
}

/// Cut down to what is drawn, and at most [`MOST_PIXELS`] a side.
fn smaller(p: Rgba) -> Result<Rgba, String> {
    let w = p.width as usize;
    let h = p.pixels.len() / 4 / w;
    let seen = |x: usize, y: usize| p.pixels[(y * w + x) * 4 + 3] > 12;
    let rows: Vec<usize> = (0..h).filter(|&y| (0..w).any(|x| seen(x, y))).collect();
    let columns: Vec<usize> = (0..w).filter(|&x| (0..h).any(|y| seen(x, y))).collect();
    let (Some(&top), Some(&bottom), Some(&left), Some(&right)) = (rows.first(), rows.last(), columns.first(), columns.last()) else { return Err("nothing is drawn in it".into()) };
    let (wide, high) = (right - left + 1, bottom - top + 1);
    let by = wide.max(high).div_ceil(MOST_PIXELS);
    let (nx, ny) = (wide.div_ceil(by), high.div_ceil(by));
    let mut pixels = Vec::with_capacity(nx * ny * 4);
    for k in 0..nx * ny {
        // The mean of a block, where clear pixels have no color to add.
        let mut sum = [0u64; 4];
        for i in 0..by * by {
            let (x, y) = (left + k % nx * by + i % by, top + k / nx * by + i / by);
            if x <= right && y <= bottom {
                let c = &p.pixels[(y * w + x) * 4..][..4];
                (0..3).for_each(|j| sum[j] += c[j] as u64 * c[3] as u64);
                sum[3] += c[3] as u64;
            }
        }
        pixels.extend((0..3).map(|j| sum[j].checked_div(sum[3]).unwrap_or(0) as u8));
        pixels.push((sum[3] / (by * by) as u64) as u8);
    }
    Ok(Rgba { width: nx as u32, pixels })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TREE: &str = r##"<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 100 100"><script>alert(1)</script><defs><linearGradient id="g"><stop offset="0" stop-color="#ff0000"/><stop offset="1" stop-color="#0000ff"/></linearGradient></defs><style>.a{fill:url(#g)}</style><path class="a" d="M20 90 L50 10 L80 90 Z" onclick="alert(1)"/><image width="10" height="10" xlink:href="/etc/passwd"/></svg>"##;

    #[test]
    fn a_drawing_comes_in_clean() {
        let s = Stamp::from_svg("Tree", TREE.as_bytes(), None).unwrap();
        let (from, size) = (s.0.from, s.0.size);
        assert!(from.distance(DVec2::new(20.0, 10.0)) < 0.01 && size.distance(DVec2::new(60.0, 80.0)) < 0.01, "{from} {size}");
        assert!(!s.0.svg.contains("alert") && !s.0.svg.contains("passwd") && s.0.svg.contains("linearGradient"));
        let inside = s.inside();
        assert!(inside.contains(" id=\"own-") && inside.contains("url(#own-") && !inside.contains("url(#g") && !inside.contains("svg"), "{inside}");
        // Its foot stands on the place, and it fills the room.
        let (scale, to) = s.fit(DVec2::new(5.0, 7.0), Shape { size: 100.0, height: 8.0, line: 1.0 });
        assert!((scale - 10.0 / 80.0).abs() < 1e-6 && (to + DVec2::new(50.0, 90.0) * scale).distance(DVec2::new(5.0, 7.0)) < 1e-6);
        let p = s.picture(32).unwrap();
        assert!(p.width == 32 && p.pixels.len() == 32 * 32 * 4 && p.pixels.chunks_exact(4).filter(|c| c[3] > 200).count() > 200);
        for bad in ["", "<svg", "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"5\" height=\"5\"/>", "hello"] {
            assert!(Stamp::from_svg("Bad", bad.as_bytes(), None).is_err(), "{bad}");
        }
    }

    #[test]
    fn it_is_the_same_after_every_reading() {
        let first = Stamp::from_svg("Tree", TREE.as_bytes(), None).unwrap();
        let text = serde_json::to_string(&first).unwrap();
        let again: Stamp = serde_json::from_str(&text).unwrap();
        assert_eq!(first, again);
        assert_eq!(text, serde_json::to_string(&again).unwrap());
        assert!(serde_json::from_str::<Stamp>(r#"{"name":"x","svg":"no"}"#).is_err());
    }

    #[test]
    fn a_scan_loses_its_paper() {
        // A black square on white, 1200 pixels wide.
        let (n, mut file) = (1200usize, Vec::new());
        let gray: Vec<u8> = (0..n * n).map(|k| if (300..900).contains(&(k % n)) && (600..900).contains(&(k / n)) { 0 } else { 255 }).collect();
        let mut png = png::Encoder::new(&mut file, n as u32, n as u32);
        png.set_color(png::ColorType::Grayscale);
        png.write_header().unwrap().write_image_data(&gray).unwrap();
        let s = Stamp::from_png("Scan", &file).unwrap();
        assert!((s.0.size.x / s.0.size.y - 2.0).abs() < 0.02 && s.0.size.x <= MOST_PIXELS as f64, "{}", s.0.size);
        let again: Stamp = serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert_eq!(s, again);
    }
}
