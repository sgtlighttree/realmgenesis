//! Coasts, lakes, rivers and contours as vectors (R5b, `docs/design/exports-vector.md`).
//!
//! The steps: [`extract`] finds outlines on the sphere, [`project`] cuts them for a flat map,
//! and the writers turn [`MapLayer`]s into files. Anything made of unit-vector rings or lines
//! (borders, roads, routes) can be a layer, see [`MapLayer::polygons`] and [`MapLayer::lines`].

pub mod extract;
pub mod project;

use crate::export_raster::Ground;
use crate::World;
use extract::{contours, regions, sample_lattice, Region, Ring};
use glam::DVec3;
use serde_json::{json, Value};

/// What a map feature looks like on the sphere (unit directions).
#[derive(Clone, Debug)]
pub enum Shape {
    Area(Region),
    Line { points: Vec<DVec3>, closed: bool },
}

/// One thing on a map.
#[derive(Clone, Debug)]
pub struct Feature {
    pub name: String,
    /// Features of a layer with the same group (next to each other) are kept together, for
    /// example the rivers of one order. Empty = directly in the layer.
    pub group: String,
    pub shape: Shape,
    /// Attributes for GIS tools.
    pub props: Vec<(String, Value)>,
    /// Its own fill, instead of the layer's (sRGB).
    pub fill: Option<[u8; 3]>,
    /// Its own line width, instead of the layer's.
    pub stroke_width: Option<f64>,
}

/// How a layer is drawn. Line widths are in units of the SVG (world map: 4096 wide).
#[derive(Clone, Debug, Default)]
pub struct Style {
    pub fill: Option<[u8; 3]>,
    pub stroke: Option<[u8; 3]>,
    pub stroke_width: f64,
}

/// A named layer of features, drawn in order.
#[derive(Clone, Debug)]
pub struct MapLayer {
    pub name: String,
    pub style: Style,
    pub features: Vec<Feature>,
}

impl Feature {
    pub fn new(name: impl Into<String>, shape: Shape) -> Self {
        Self { name: name.into(), group: String::new(), shape, props: Vec::new(), fill: None, stroke_width: None }
    }
}

impl MapLayer {
    /// A layer of named areas. Every ring must have the area on its **left** (seen from above):
    /// outer borders counter-clockwise, holes clockwise. Points are not repeated at the end.
    pub fn polygons(name: &str, style: Style, areas: impl IntoIterator<Item = (String, Vec<Ring>)>) -> Self {
        let features = areas.into_iter().map(|(name, rings)| Feature::new(name, Shape::Area(Region { rings })));
        Self { name: name.into(), style, features: features.collect() }
    }

    /// A layer of named lines.
    pub fn lines(name: &str, style: Style, lines: impl IntoIterator<Item = (String, Vec<DVec3>)>) -> Self {
        let features = lines.into_iter().map(|(name, points)| Feature::new(name, Shape::Line { points, closed: false }));
        Self { name: name.into(), style, features: features.collect() }
    }
}

/// What to export, and how finely.
#[derive(Clone, Debug)]
pub struct VectorOptions {
    /// Outlines get a point about this often, km (never fewer than the world's own cells).
    pub spacing_km: f64,
    /// Heights of the contour lines, m above sea level.
    pub contours_m: Vec<f64>,
}

impl Default for VectorOptions {
    fn default() -> Self {
        Self { spacing_km: 8.0, contours_m: vec![250.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0, 7000.0] }
    }
}

impl VectorOptions {
    /// Lattice cells per cube face edge: a multiple of the world's, so its samples are on it.
    fn lattice(&self, world: &World) -> u32 {
        let res = world.tectonics.height_m.res;
        let cell_km = std::f64::consts::FRAC_PI_2 * world.params.tectonics.radius_m / 1000.0 / res as f64;
        res * (cell_km / self.spacing_km.max(0.5)).round().max(1.0) as u32
    }
}

/// The layers of a world that come from its ground: land, lakes and contours. Land and lakes
/// are where the app and the image export have them (`export_raster::Ground`).
pub fn ground_layers(world: &World, options: &VectorOptions) -> Vec<MapLayer> {
    let ground = Ground::new(world);
    let n = options.lattice(world);
    let radius_km = world.params.tectonics.radius_m / 1000.0;
    let height_at = |d: DVec3| ground.height_m(d) as f64;
    let height = sample_lattice(n, height_at);
    let layer = |name: &str, one: &str, style: Style, found: Vec<Region>| {
        let mut layer = MapLayer::polygons(name, style, found.into_iter().enumerate().map(|(k, r)| (format!("{one} {}", k + 1), r.rings)));
        for f in &mut layer.features {
            if let Shape::Area(r) = &f.shape {
                f.props.push(("area_km2".into(), json!((r.area() * radius_km * radius_km).round())));
            }
        }
        layer
    };
    let land_style = Style { fill: Some([226, 219, 200]), stroke: Some([92, 84, 70]), stroke_width: 0.75 };
    let mut out = vec![layer("Land", "Land", land_style, regions(&height, &height_at, 0.0))];

    let mut lines = Vec::new();
    for &level in &options.contours_m {
        for (k, points) in contours(&height, &height_at, level as f32).into_iter().enumerate() {
            let mut f = Feature::new(format!("{level} m {}", k + 1), Shape::Line { points, closed: true });
            f.group = format!("{level} m");
            f.props.push(("height_m".into(), json!(level)));
            lines.push(f);
        }
    }
    let line_style = Style { fill: None, stroke: Some([176, 158, 126]), stroke_width: 0.35 };
    out.push(MapLayer { name: "Contours".into(), style: line_style, features: lines });

    // How far a point is inside a lake: over 0 exactly where `Ground::is_lake` says so.
    let margin = |d: DVec3| ground.lake_margin(d);
    let lakes = sample_lattice(n, margin);
    let lake_style = Style { fill: Some([168, 200, 218]), stroke: Some([84, 128, 156]), stroke_width: 0.5 };
    out.push(layer("Lakes", "Lake", lake_style, regions(&lakes, &margin, 0.0)));
    out
}

#[cfg(test)]
pub(crate) mod tests {
    use super::project::tests::{all_rings, area_on_sphere, crossings};
    use super::*;
    use crate::export_raster::RasterRows;
    use crate::{generate, WorldParams};
    use project::Projection;
    use std::sync::OnceLock;

    /// A small world with erosion, so it has rivers and lakes.
    pub fn eroded_world() -> &'static World {
        static WORLD: OnceLock<World> = OnceLock::new();
        WORLD.get_or_init(|| {
            let mut p = WorldParams::default();
            p.tectonics.res = 64;
            p.erosion.canonical_res = 64;
            generate(&p)
        })
    }

    pub fn layer<'a>(layers: &'a [MapLayer], name: &str) -> &'a MapLayer {
        layers.iter().find(|l| l.name == name).unwrap()
    }

    fn sphere_area(layer: &MapLayer) -> f64 {
        layer.features.iter().map(|f| if let Shape::Area(r) = &f.shape { r.area() } else { 0.0 }).sum()
    }

    #[test]
    fn land_and_lakes_match_the_images() {
        let world = eroded_world();
        let layers = ground_layers(world, &VectorOptions { spacing_km: 20.0, contours_m: vec![] });
        let rows = RasterRows::new(world, 2048).unwrap();
        let heights = rows.heights(0, rows.height);
        let lakes = rows.lakes(0, &heights);
        // Share of the sphere's area, pixel by pixel.
        let share = |on: &dyn Fn(usize) -> bool| -> f64 {
            let cell = (std::f64::consts::TAU / rows.width as f64) * (std::f64::consts::PI / rows.height as f64);
            (0..heights.len()).filter(|&k| on(k)).map(|k| crate::layers::lat_of_row(k as u32 / rows.width, rows.height).cos() * cell).sum()
        };
        let (land, lake) = (share(&|k| heights[k] > 0.0), share(&|k| lakes[k]));
        assert!(lake > 0.0, "the test world needs a lake");
        for (name, raster, tolerance) in [("Land", land, 0.001), ("Lakes", lake, 0.01)] {
            let l = layer(&layers, name);
            let vector = sphere_area(l);
            println!("{name}: {} areas, vector/raster area {:.5}", l.features.len(), vector / raster);
            assert!((vector / raster - 1.0).abs() < tolerance, "{name}: {vector} {raster}");
            // The same area once cut for the world map, and nothing crosses itself.
            let mut flat = Vec::new();
            for f in &l.features {
                let Shape::Area(r) = &f.shape else { panic!() };
                flat.extend(Projection::Equirect.region(r));
            }
            assert!((area_on_sphere(&flat) / vector - 1.0).abs() < 1e-3, "{name}");
            assert_eq!(crossings(&all_rings(&flat)), 0, "{name}");
        }
    }
}
