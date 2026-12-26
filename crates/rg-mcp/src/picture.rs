//! Maps as PNG: the ground from `rg_pipeline::picture`, its lines and names drawn on top.

use resvg::{tiny_skia, usvg};
use rg_pipeline::layers::{Layer, When};
use rg_pipeline::picture::{self, View};
use rg_pipeline::vector::{self, MapLayer, VectorOptions};
use rg_pipeline::World;
use std::sync::{Arc, OnceLock};

/// Draws pictures of one world. Keeps what is the same in all of them.
pub struct Painter {
    fonts: Arc<usvg::fontdb::Database>,
    /// Outlines for the drawn maps: they take some seconds.
    outlines: OnceLock<Vec<MapLayer>>,
}

/// What `look` can show, by the word an agent uses.
pub const LAYERS: [(&str, Layer); 21] = [
    ("satellite", Layer::Satellite),
    ("elevation", Layer::Elevation),
    ("climate", Layer::Koppen),
    ("temperature", Layer::Temperature(When::Year)),
    ("january", Layer::Temperature(When::Month(0))),
    ("july", Layer::Temperature(When::Month(6))),
    ("rain", Layer::Rain(When::Year)),
    ("snow", Layer::Snow(When::Year)),
    ("wind", Layer::Wind(When::Year)),
    ("currents", Layer::Currents),
    ("growing season", Layer::GrowingSeason),
    ("plant growth", Layer::PlantGrowth),
    ("dryness", Layer::Dryness),
    ("food", Layer::Food),
    ("rocks", Layer::Rocks),
    ("plain", Layer::Plain),
    ("plates", Layer::Plates),
    ("margins", Layer::Margins),
    ("states", Layer::States),
    ("cultures", Layer::Cultures),
    ("religions", Layer::Religions),
];

pub fn layer(word: &str) -> Result<Layer, String> {
    LAYERS.iter().find(|l| l.0.eq_ignore_ascii_case(word.trim())).map(|l| l.1).ok_or_else(|| format!("no layer is called \"{word}\"; there are {}", LAYERS.map(|l| l.0).join(", ")))
}

impl Painter {
    pub fn new() -> Self {
        let mut fonts = usvg::fontdb::Database::new();
        fonts.load_font_data(epaint_default_fonts::UBUNTU_LIGHT.to_vec());
        let family = fonts.faces().next().and_then(|f| f.families.first()).map(|f| f.0.clone());
        if let Some(family) = family {
            fonts.set_sans_serif_family(family);
        }
        Self { fonts: Arc::new(fonts), outlines: OnceLock::new() }
    }

    /// `names`: also roads, borders, towns and names, where the layer doesn't have them anyway.
    pub fn png(&self, world: &World, view: &View, layer: Layer, names: bool) -> Result<Vec<u8>, String> {
        let kind = match layer {
            Layer::States => Some(rg_pipeline::alive::rg_names::Kind::State),
            Layer::Cultures => Some(rg_pipeline::alive::rg_names::Kind::People),
            Layer::Religions => Some(rg_pipeline::alive::rg_names::Kind::Religion),
            _ => None,
        };
        let [w, h] = view.size();
        let mut map = tiny_skia::Pixmap::new(w, h).ok_or("a picture needs a size")?;
        let svg = if let Some(kind) = kind {
            if world.alive.is_none() {
                return Err("nobody lives in this world yet; other layers show its ground".into());
            }
            let outlines = self.outlines.get_or_init(|| vector::world_layers(world, &VectorOptions::default()));
            picture::map(world, outlines, view, kind)?
        } else {
            let ground = picture::ground(world, view, layer)?;
            for (to, from) in map.data_mut().chunks_exact_mut(4).zip(ground.chunks_exact(3)) {
                to[..3].copy_from_slice(from);
                to[3] = 255;
            }
            picture::lines(world, view, layer, names)?
        };
        let options = usvg::Options { fontdb: self.fonts.clone(), ..Default::default() };
        let tree = usvg::Tree::from_str(&svg, &options).map_err(|e| format!("can't draw the map: {e}"))?;
        resvg::render(&tree, tiny_skia::Transform::identity(), &mut map.as_mut());
        encode(&map)
    }
}

impl Default for Painter {
    fn default() -> Self {
        Self::new()
    }
}

/// The pictures cover everything, so there is no transparency to keep.
fn encode(map: &tiny_skia::Pixmap) -> Result<Vec<u8>, String> {
    let rgb: Vec<u8> = map.data().chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
    let mut out = Vec::new();
    let mut png = png::Encoder::new(&mut out, map.width(), map.height());
    png.set_color(png::ColorType::Rgb);
    png.write_header().and_then(|mut w| w.write_image_data(&rgb)).map_err(|e| e.to_string())?;
    Ok(out)
}
