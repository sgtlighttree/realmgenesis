//! Coasts, lakes, rivers and contours as vectors (R5b, `docs/design/exports-vector.md`).
//!
//! The steps: [`extract`] finds outlines on the sphere, [`project`] cuts them for a flat map,
//! and the writers turn [`MapLayer`]s into files. Anything made of unit-vector rings or lines
//! (borders, roads, routes) can be a layer, see [`MapLayer::polygons`] and [`MapLayer::lines`].

pub(crate) mod close_ups;
pub mod extract;
pub mod geojson;
pub mod project;
pub mod fjords;
pub mod rivers;

pub(crate) use rivers::trace as trace_rivers;
pub mod svg_out;

use crate::export_raster::{Files, Ground};
use crate::alive::{atlas, labels, notes};
use crate::alive::symbols::Part;
use crate::flow_lines;
use crate::layers::When;
use crate::typhoons::Typhoons;
use crate::World;
use extract::{contours, finer, regions, sample_lattice, Region, Ring};
use glam::DVec3;
use project::Projection;
use rg_geo::MapProjection;
use rg_names::Kind;
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use svg_out::{svg, Sheet};

/// What a map feature looks like on the sphere (unit directions).
#[derive(Clone, Debug)]
pub enum Shape {
    Area(Region),
    Line { points: Vec<DVec3>, closed: bool },
    /// A dot or a square, `size` units of the SVG across.
    Point { at: DVec3, size: f64, square: bool },
    /// A symbol of strokes and filled shapes, `size` units across. Upright on every map.
    Symbol { at: DVec3, size: f64, parts: &'static [Part] },
    /// The feature's name, written with its middle at `at`. Lengths in units of the SVG; turned
    /// clockwise. It belongs to the one sheet it was laid out for.
    Text { at: DVec3, size: f64, spacing: f64, angle_deg: f64 },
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
    /// Lengths of dash and gap, for a dashed line.
    pub dash: Option<[f64; 2]>,
}

/// A named layer of features, drawn in order.
#[derive(Clone, Debug)]
pub struct MapLayer {
    pub name: String,
    pub style: Style,
    pub features: Vec<Feature>,
    /// Areas are cut to these when written, such as states at the coast.
    pub within: Option<Arc<Vec<Region>>>,
}

impl Feature {
    pub fn new(name: impl Into<String>, shape: Shape) -> Self {
        Self { name: name.into(), group: String::new(), shape, props: Vec::new(), fill: None, stroke_width: None }
    }
}

impl MapLayer {
    pub fn new(name: &str, style: Style, features: Vec<Feature>) -> Self {
        Self { name: name.into(), style, features, within: None }
    }

    /// A layer of named areas. Every ring must have the area on its **left** (seen from above):
    /// outer borders counter-clockwise, holes clockwise. Points are not repeated at the end.
    pub fn polygons(name: &str, style: Style, areas: impl IntoIterator<Item = (String, Vec<Ring>)>) -> Self {
        let features = areas.into_iter().map(|(name, rings)| Feature::new(name, Shape::Area(Region { rings })));
        Self::new(name, style, features.collect())
    }

    /// A layer of named lines.
    pub fn lines(name: &str, style: Style, lines: impl IntoIterator<Item = (String, Vec<DVec3>)>) -> Self {
        let features = lines.into_iter().map(|(name, points)| Feature::new(name, Shape::Line { points, closed: false }));
        Self::new(name, style, features.collect())
    }
}

/// What to export, and how finely.
#[derive(Clone, Debug)]
pub struct VectorOptions {
    /// Outlines get a point about this often, km (never fewer than the world's own cells).
    pub spacing_km: f64,
    /// Heights of the contour lines, m above sea level.
    pub contours_m: Vec<f64>,
    /// Also draw a map of one place, `<name>_region.svg`.
    pub region: Option<RegionalMap>,
    /// What counts as north in the gazetteer, clockwise from true north.
    pub north_deg: f64,
}

/// A rectangular map around a place, true to area.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegionalMap {
    /// Latitude and longitude of the middle, degrees.
    pub centre_deg: [f64; 2],
    /// Width and height, km.
    pub size_km: [f64; 2],
}

impl Default for VectorOptions {
    fn default() -> Self {
        Self { spacing_km: 8.0, contours_m: vec![250.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0, 7000.0], region: None, north_deg: 0.0 }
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
    let land_style = Style { fill: Some([226, 219, 200]), stroke: Some([92, 84, 70]), stroke_width: 0.75, dash: None };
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
    let line_style = Style { fill: None, stroke: Some([176, 158, 126]), stroke_width: 0.35, dash: None };
    out.push(MapLayer::new("Contours", line_style, lines));

    // How far a point is inside a lake: over 0 exactly where `Ground::is_lake` says so.
    let margin = |d: DVec3| ground.lake_margin(d);
    let lakes = sample_lattice(n, margin);
    let lake_style = Style { fill: Some([168, 200, 218]), stroke: Some([84, 128, 156]), stroke_width: 0.5, dash: None };
    let mut lakes = layer("Lakes", "Lake", lake_style, regions(&lakes, &margin, 0.0));
    if let Some(a) = &world.alive {
        atlas::name_lakes(a, &mut lakes);
    }
    out.push(lakes);
    out
}

/// All layers of a world in drawing order: land, contours, rivers, fjords (if any), lakes.
pub fn world_layers(world: &World, options: &VectorOptions) -> Vec<MapLayer> {
    let mut layers = ground_layers(world, options);
    // Under the lakes, so that a river stops at the shore of a lake it runs through.
    layers.splice(2..2, water_lines(world));
    layers
}

/// Rivers, and fjords if there are any.
pub(crate) fn water_lines(world: &World) -> Vec<MapLayer> {
    let fjords = fjords::fjord_layer(world, OCEAN);
    let mut out = vec![rivers::river_layer(world)];
    out.extend((!fjords.features.is_empty()).then_some(fjords));
    out
}

/// How much of the people's towns and ways a map has.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Detail {
    /// For files, which are opened in other programs, printed large, and thinned out by hand.
    All,
    /// What the app shows at this scale, for pictures.
    Shown,
}

/// The layers of the world's ground with its people on them, for one sheet: states and towns, or
/// cultures (`Kind::People`) or religions. `unit` is the length of a point of text in units of the SVG.
pub(crate) fn with_people(world: &World, ground: &[MapLayer], kind: Kind, sheet: &Sheet, unit: f64, detail: Detail) -> Vec<MapLayer> {
    let mut layers = ground.to_vec();
    let Some(a) = &crate::alive::as_drawn(world) else { return layers };
    // The coast again on top of the colours, which cover half of its line.
    let coast = MapLayer { name: "Coastline".into(), style: Style { fill: None, ..ground[0].style.clone() }, ..ground[0].clone() };
    layers.splice(1..1, [atlas::areas(a, &notes(world), kind, land_of(ground)), coast]);
    layers.extend(people_on_top(world, kind, sheet, unit, detail));
    borders_on_rivers(&mut layers);
    layers
}

/// Where a border lies on a river, draw it in long dashes, so that the river shows: a layer
/// "State borders on rivers" (or Culture, Religion) under the one it comes from.
fn borders_on_rivers(layers: &mut Vec<MapLayer>) {
    const KM: f64 = 1.0 / 6371.0;
    /// The river is no further away than this.
    const ON: f64 = 2.5 * KM;
    /// Shorter stretches, on a river or off it, stay with what comes before.
    const SHORTEST: f64 = 15.0 * KM;
    let Some(k) = layers.iter().position(|l| ["State borders", "Culture borders", "Religion borders"].contains(&l.name.as_str())) else { return };
    let mut points = Vec::new();
    for f in layers.iter().filter(|l| l.name == "Rivers").flat_map(|l| &l.features) {
        let Shape::Line { points: line, .. } = &f.shape else { continue };
        for p in line.windows(2) {
            let steps = (p[0].distance(p[1]) / (0.5 * ON)).ceil().max(1.0);
            points.extend((0..steps as usize).map(|s| p[0].lerp(p[1], s as f64 / steps)));
        }
        points.extend(line.last());
    }
    let rivers = crate::alive::Near::new(points, ON);
    let (mut free, mut wet) = (Vec::new(), Vec::new());
    for f in std::mem::take(&mut layers[k].features) {
        let Shape::Line { points: line, .. } = &f.shape else { continue };
        // The first point of each stretch, and whether it is on a river.
        let mut parts: Vec<(usize, bool)> = Vec::new();
        for (i, p) in line.windows(2).enumerate() {
            let on = p.iter().all(|&p| rivers.nearest(p).is_some());
            if parts.last().is_none_or(|l| l.1 != on) {
                parts.push((i, on));
            }
        }
        let long = |from: usize, to: usize| line[from..=to].windows(2).map(|p| p[0].distance(p[1])).sum::<f64>() >= SHORTEST;
        let last = line.len() - 1;
        let ends: Vec<usize> = parts.iter().skip(1).map(|p| p.0).chain([last]).collect();
        let mut kept: Vec<(usize, bool)> = Vec::new();
        for (&(from, on), &to) in parts.iter().zip(&ends) {
            match kept.last() {
                None => kept.push((from, on && long(from, to))),
                Some(before) if before.1 != on && long(from, to) => kept.push((from, on)),
                _ => {}
            }
        }
        for (i, &(from, on)) in kept.iter().enumerate() {
            let to = kept.get(i + 1).map_or(last, |n| n.0);
            let part = Feature { shape: Shape::Line { points: line[from..=to].to_vec(), closed: false }, ..f.clone() };
            if on { &mut wet } else { &mut free }.push(part);
        }
    }
    layers[k].features = free;
    if !wet.is_empty() {
        let on = MapLayer { name: format!("{} on rivers", layers[k].name), style: Style { dash: Some([10.0, 5.0]), ..layers[k].style.clone() }, features: wet, within: None };
        layers.insert(k, on);
    }
}

/// The part of [`with_people`] that covers nothing: roads, borders, towns and names.
pub(crate) fn people_on_top(world: &World, kind: Kind, sheet: &Sheet, unit: f64, detail: Detail) -> Vec<MapLayer> {
    let Some(a) = &crate::alive::as_drawn(world) else { return Vec::new() };
    // The kilometres of a point decide what is worth showing.
    let km_per_pt = if detail == Detail::All { 0.0 } else { sheet.km_per_unit(world.params.tectonics.radius_m / 1000.0) * unit };
    let mut layers: Vec<MapLayer> = atlas::ways(world, a).into();
    for l in &mut layers {
        let far = |group: &str| match (l.name.as_str(), group) {
            ("Sea routes", _) => f64::INFINITY,
            (_, "Main roads") => labels::MAIN_ROAD_KM,
            ("Trails", _) => labels::TRAIL_KM,
            _ => labels::SIDE_ROAD_KM,
        };
        l.features.retain(|f| km_per_pt <= far(&f.group));
    }
    if kind == Kind::State && km_per_pt <= labels::PROVINCE_KM {
        layers.push(atlas::province_borders(a));
    }
    layers.extend(atlas::borders(a, kind));
    if kind == Kind::State {
        layers.push(atlas::landmarks(a, unit, sheet.km_per_unit(world.params.tectonics.radius_m / 1000.0) * unit));
        layers.push(atlas::towns(a, &notes(world), unit, km_per_pt));
    }
    layers.push(atlas::names(world, a, kind, sheet, unit));
    layers
}

/// The outlines of the first ground layer.
fn land_of(ground: &[MapLayer]) -> Arc<Vec<Region>> {
    let area = |f: &Feature| if let Shape::Area(r) = &f.shape { Some(r.clone()) } else { None };
    Arc::new(ground[0].features.iter().filter_map(area).collect())
}

/// Length of the world map in SVG units; the regional map is half as long.
const SHEET: f64 = 4096.0;
/// Length of a point of text on the sheets. On the world map of an Earth this makes 4 km to the
/// point: the names the app shows at that zoom. For printing it large, or zooming in.
const WORLD_POINT: f64 = 0.41;
const REGION_POINT: f64 = 1.4;
const OCEAN: [u8; 3] = [214, 228, 234];

pub(crate) fn region_sheet(world: &World, r: RegionalMap) -> Result<Sheet, String> {
    let projection = Projection::Regional { centre_deg: r.centre_deg, size_km: r.size_km, radius_km: world.params.tectonics.radius_m / 1000.0 };
    projection.check()?;
    Ok(Sheet { projection, long_side: SHEET / 2.0, line: 2.2, ocean: Some(OCEAN), halo: None })
}

/// Of the whole world.
pub(crate) fn world_sheet() -> Sheet {
    Sheet { projection: Projection::Equirect, long_side: SHEET, ocean: Some(OCEAN), line: 1.0, halo: None }
}

/// Of the whole world in any projection, at the scale of [`world_sheet`]: a round map is smaller,
/// so that lines, towns and names have the size they have there.
pub fn world_sheet_in(what: MapProjection) -> Sheet {
    let projection = Projection::world(what);
    let Projection::World(_) = &projection else { return world_sheet() };
    let (lo, hi) = projection.frame();
    Sheet { long_side: (SHEET / std::f64::consts::TAU * (hi - lo).max_element()).round(), projection, ..world_sheet() }
}

/// Circles of latitude and longitude, `step_deg` apart. Towards the poles, where they would run
/// together, only every third line of longitude goes on.
pub fn grid_layer(step_deg: f64) -> MapLayer {
    let step = step_deg.clamp(1.0, 90.0);
    let count = |all: f64| (all / step).round() as i32;
    let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
    let name = |v: f64, [plus, minus]: [&str; 2]| if v == 0.0 || v == 180.0 { format!("{v}°") } else { format!("{}° {}", v.abs(), if v > 0.0 { plus } else { minus }) };
    // A point for each degree.
    let line = |from: f64, to: f64, f: &dyn Fn(f64) -> DVec3| -> Vec<DVec3> {
        let n = (to - from).abs().ceil() as usize;
        (0..=n).map(|k| f(from + (to - from) * k as f64 / n as f64)).collect()
    };
    let mut lines = Vec::new();
    for k in 1 - count(90.0)..count(90.0) {
        let lat = k as f64 * step;
        // A centimetre beside the round number: some maps end or are cut exactly there, and a line
        // on the edge itself would be neither inside nor outside.
        lines.push((name(lat, ["N", "S"]), line(-180.0 + 1e-7, 180.0 - 1e-7, &|lon| at(lat + 1e-7, lon))));
    }
    for k in 1 - count(180.0)..=count(180.0) {
        let lon = k as f64 * step;
        let end = if k % 3 == 0 { 90.0 } else { 90.0 - step.min(15.0) };
        lines.push((name(lon, ["E", "W"]), line(-end, end, &|lat| at(lat, lon))));
    }
    let style = Style { fill: None, stroke: Some([120, 132, 138]), stroke_width: 0.4, dash: None };
    MapLayer::lines("Grid", style, lines)
}

/// Put the grid over the ground and under the rivers.
pub fn add_grid(ground: &mut Vec<MapLayer>, step_deg: f64) {
    let under = ground.iter().position(|l| l.name == "Rivers").unwrap_or(ground.len());
    ground.insert(under, grid_layer(step_deg));
}

/// A map of the whole world in any projection as an SVG, with states (`Kind::State`), cultures
/// (`Kind::People`) or religions. `ground`: from [`world_layers`], with [`add_grid`] if wanted.
pub fn world_map_svg(world: &World, ground: &[MapLayer], what: MapProjection, kind: Kind, title: &str) -> String {
    let sheet = world_sheet_in(what);
    svg(&with_people(world, ground, kind, &sheet, WORLD_POINT, Detail::All), &sheet, title)
}

/// The winds and currents of the year as lines, and the ways of the typhoons of three years.
fn climate_lines(world: &World) -> Vec<MapLayer> {
    let mut out = vec![flow_lines::wind_layer(&flow_lines::winds(world, When::Year, 450.0))];
    out.extend(flow_lines::current_layers(&flow_lines::currents(world, 350.0)));
    out.extend(Typhoons::of(world).layers(When::Year));
    out.retain(|l| !l.features.is_empty());
    out
}

/// Write only [`world_map_svg`], as `<name>.svg` in the folder `dir`, with a grid of
/// `grid_deg` degrees if there is one. `on_progress` as in [`export_vectors`].
pub fn export_world_map(world: &World, what: MapProjection, grid_deg: Option<f64>, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<PathBuf, String> {
    let go_on = |share: f64| if on_progress(share) { Ok(()) } else { Err("export stopped".to_string()) };
    go_on(0.0)?;
    let mut ground = world_layers(world, &VectorOptions::default());
    if let Some(step) = grid_deg {
        add_grid(&mut ground, step);
    }
    go_on(0.6)?;
    let text = world_map_svg(world, &ground, what, Kind::State, name);
    go_on(0.95)?;
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let path = dir.join(format!("{name}.svg"));
    std::fs::write(&path, text).map_err(|e| format!("can't write {}: {e}", path.display()))?;
    Ok(path)
}

/// The regional map, with outlines as fine as it can show.
/// `kind` and `unit` as in [`with_people`].
pub(crate) fn region_svg(world: &World, layers: &[MapLayer], kind: Kind, sheet: &Sheet, unit: f64, detail: Detail, title: &str) -> String {
    let ground = Ground::new(world);
    let height = |d: DVec3| ground.height_m(d) as f64;
    let margin = |d: DVec3| ground.lake_margin(d);
    // With a little around it, so that nothing changes at the frame.
    let around = sheet.size() * 0.05;
    let within = |d: DVec3| sheet.place(d).is_some_and(|p| p.cmpge(-around).all() && p.cmple(sheet.size() + around).all());
    // Pieces of 8 km become 2 km long on a large map, 1 km on a smaller one, 500 m below 200 km.
    let times = match sheet.km_per_unit(world.params.tectonics.radius_m / 1000.0) {
        km if km < 0.1 => 4,
        km if km < 1.5 => 3,
        _ => 2,
    };
    let mut layers = layers.to_vec();
    for l in &mut layers {
        let (f, contours): (&dyn Fn(DVec3) -> f64, bool) = match l.name.as_str() {
            "Land" => (&height, false),
            "Contours" => (&height, true),
            "Lakes" => (&margin, false),
            _ => continue,
        };
        for feature in &mut l.features {
            let level = if contours { feature.props.iter().find(|p| p.0 == "height_m").and_then(|p| p.1.as_f64()).unwrap_or(0.0) } else { 0.0 };
            match &mut feature.shape {
                Shape::Area(r) => r.rings.iter_mut().for_each(|ring| *ring = finer(ring, f, level, &within, times)),
                Shape::Line { points, closed: true } => *points = finer(points, f, level, &within, times),
                _ => {}
            }
        }
    }
    close_ups::put_in(world, &mut layers, &within, 1000.0 * sheet.km_per_unit(world.params.tectonics.radius_m / 1000.0));
    svg(&with_people(world, &layers, kind, sheet, unit, detail), sheet, title)
}

/// Write only a regional map, `<name>.svg` in the folder `dir`. `on_progress` as in
/// [`export_vectors`].
pub fn export_region(world: &World, region: RegionalMap, dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<PathBuf, String> {
    let sheet = region_sheet(world, region)?;
    let go_on = |share: f64| if on_progress(share) { Ok(()) } else { Err("export stopped".to_string()) };
    go_on(0.0)?;
    let layers = world_layers(world, &VectorOptions::default());
    go_on(0.6)?;
    let text = region_svg(world, &layers, Kind::State, &sheet, REGION_POINT, Detail::All, name);
    go_on(0.95)?;
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let path = dir.join(format!("{name}.svg"));
    std::fs::write(&path, text).map_err(|e| format!("can't write {}: {e}", path.display()))?;
    Ok(path)
}

/// Export the world into the folder `dir` and return the files written:
/// - `<name>_map.svg`: the world map with all layers, equirectangular;
/// - `<name>_coast.svg`: only the land, for the coast import (which takes any fill as land);
/// - `<name>_cultures.svg` and `<name>_religions.svg`: the world map with these in place of states,
///   when people live there;
/// - `<name>_climate.svg`: winds, currents and the ways of typhoons;
/// - `<name>_region.svg`: a regional map, if `options.region` asks for one;
/// - `<name>_land.geojson` and one more for each other layer except the names. Seas, lakes, ranges
///   and rivers with a name are points in `<name>_places.geojson`;
/// - `<name>_gazetteer.json`: every town in words and numbers, with travel times.
///
/// `extra` layers (borders, roads) are drawn above the world's own and get their GeoJSON too.
/// `on_progress` gets the finished share (0..1); returning false stops the export. As with the
/// images, files appear only when all of them are done.
pub fn export_vectors(world: &World, options: &VectorOptions, extra: &[MapLayer], dir: &Path, name: &str, on_progress: &dyn Fn(f64) -> bool) -> Result<Vec<PathBuf>, String> {
    let sheet = world_sheet();
    let region = options.region.map(|r| region_sheet(world, r)).transpose()?;
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let go_on = |share: f64| if on_progress(share) { Ok(()) } else { Err("export stopped".to_string()) };
    let mut files = Files::default();
    let mut write_all = || -> Result<(), String> {
        go_on(0.0)?;
        let mut ground = world_layers(world, options);
        ground.extend_from_slice(extra);
        go_on(0.4)?;
        let mut put = |file: String, text: String| -> Result<(), String> {
            let mut out = files.create(dir, &file)?;
            out.write_all(text.as_bytes()).and_then(|()| out.flush()).map_err(|e| format!("can't write {file}: {e}"))
        };
        let states = with_people(world, &ground, Kind::State, &sheet, WORLD_POINT, Detail::All);
        put(format!("{name}_map.svg"), svg(&states, &sheet, name))?;
        go_on(0.6)?;
        let mut layers = states;
        if let Some(a) = &crate::alive::as_drawn(world) {
            for (kind, file) in [(Kind::People, "cultures"), (Kind::Religion, "religions")] {
                put(format!("{name}_{file}.svg"), svg(&with_people(world, &ground, kind, &sheet, WORLD_POINT, Detail::All), &sheet, name))?;
            }
            layers.pop(); // the names: they belong to the sheet
            layers.push(atlas::areas(a, &notes(world), Kind::People, land_of(&ground)));
            layers.push(atlas::areas(a, &notes(world), Kind::Religion, land_of(&ground)));
            layers.push(atlas::areas(a, &notes(world), Kind::Region, land_of(&ground)));
            layers.push(atlas::places(a, &notes(world)));
            layers.push(atlas::armies(a));
            // On the sheet are only the more notable ones.
            layers.retain(|l| l.name != "Landmarks");
            layers.push(atlas::landmarks(a, WORLD_POINT, 0.0));
            if let Ok(text) = crate::alive::gazetteer(world, crate::alive::Scope::World, options.north_deg) {
                put(format!("{name}_gazetteer.json"), text)?;
            }
        }
        put(format!("{name}_coast.svg"), svg(&ground[..1], &Sheet { ocean: None, ..sheet.clone() }, name))?;
        let climate = climate_lines(world);
        let under = |l: &&MapLayer| ["Land", "Lakes"].contains(&l.name.as_str());
        let climate_map: Vec<MapLayer> = ground.iter().filter(under).chain(&climate).cloned().collect();
        put(format!("{name}_climate.svg"), svg(&climate_map, &sheet, name))?;
        layers.extend(climate);
        if let Some(r) = &region {
            put(format!("{name}_region.svg"), region_svg(world, &ground, Kind::State, r, REGION_POINT, Detail::All, name))?;
        }
        go_on(0.8)?;
        for l in layers.iter().filter(|l| l.name != "Coastline") {
            let kind = l.name.to_lowercase().replace(|c: char| !c.is_ascii_alphanumeric(), "-");
            put(format!("{name}_{kind}.geojson"), geojson::geojson(l))?;
        }
        go_on(1.0)
    };
    let written = write_all();
    files.finish(written.is_ok())?;
    written?;
    Ok(files.names)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::project::tests::{all_rings, area_on_sphere, crossings};
    use super::*;
    use rg_geo::DetMath;
    use crate::export_raster::RasterRows;
    use crate::{generate, WorldParams};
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

    /// The test world's layers, traced once.
    pub fn ground() -> &'static [MapLayer] {
        static LAYERS: OnceLock<Vec<MapLayer>> = OnceLock::new();
        LAYERS.get_or_init(|| ground_layers(eroded_world(), &VectorOptions { spacing_km: 20.0, contours_m: vec![500.0, 2000.0], region: None, north_deg: 0.0 }))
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
        let layers = ground();
        // At 2048 a pixel is as large as a small lake's bays: 1% off, against 0.3% here.
        let rows = RasterRows::new(world, 4096).unwrap();
        let heights = rows.heights(0, rows.height);
        let lakes = rows.lakes(0, &heights);
        // Share of the sphere's area, pixel by pixel.
        let share = |on: &dyn Fn(usize) -> bool| -> f64 {
            let cell = (std::f64::consts::TAU / rows.width as f64) * (std::f64::consts::PI / rows.height as f64);
            (0..heights.len()).filter(|&k| on(k)).map(|k| crate::layers::lat_of_row(k as u32 / rows.width, rows.height).cos_det() * cell).sum()
        };
        let (land, lake) = (share(&|k| heights[k] > 0.0), share(&|k| lakes[k]));
        assert!(lake > 0.0, "the test world needs a lake");
        for (name, raster, tolerance) in [("Land", land, 0.001), ("Lakes", lake, 0.01)] {
            let l = layer(layers, name);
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

    /// A border that comes to a river, follows it and leaves it: only that stretch is dashed, and
    /// nothing of the line is lost.
    #[test]
    fn borders_let_rivers_show() {
        let at = |east: f64, north: f64| DVec3::new(1.0, east / 6371.0, north / 6371.0).normalize();
        let river = MapLayer::lines("Rivers", Style::default(), [("".to_string(), (0..5).map(|k| at(40.0 * k as f64, 0.0)).collect())]);
        let mut line: Vec<DVec3> = (0..10).map(|k| at(20.0, 40.0 - 4.0 * k as f64)).collect();
        line.extend((0..20).map(|k| at(20.0 + 5.0 * k as f64, 0.0)));
        line.extend((1..10).map(|k| at(115.0, -4.0 * k as f64)));
        let border = MapLayer::lines("State borders", Style::default(), [("A / B".to_string(), line.clone())]);
        let mut layers = vec![river, border];
        borders_on_rivers(&mut layers);
        let points = |l: &MapLayer| l.features.iter().map(|f| if let Shape::Line { points, .. } = &f.shape { points.clone() } else { panic!() }).collect::<Vec<_>>();
        assert_eq!([&layers[1].name[..], &layers[2].name[..]], ["State borders on rivers", "State borders"]);
        let (wet, dry) = (points(&layers[1]), points(&layers[2]));
        assert_eq!((wet.len(), dry.len()), (1, 2));
        assert!(wet[0].len() >= 20 && layers[1].features[0].name == "A / B");
        let joined: Vec<DVec3> = [&dry[0][..], &wet[0][1..], &dry[1][1..]].concat();
        assert_eq!(joined, line);
    }

    #[test]
    fn export_writes_all_files_or_none() {
        let dir = std::env::temp_dir().join(format!("rg-vector-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let options = VectorOptions { spacing_km: 80.0, contours_m: vec![1000.0], region: Some(RegionalMap { centre_deg: [0.0, 0.0], size_km: [3000.0, 2000.0] }), north_deg: 0.0 };
        let stopped = export_vectors(eroded_world(), &options, &[], &dir, "w", &|share| share < 0.7);
        assert!(stopped.is_err());
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0);
        let border = MapLayer::lines("State borders", Style::default(), [("A-B".to_string(), vec![DVec3::X, DVec3::new(0.99, 0.1, 0.0).normalize()])]);
        let files = export_vectors(eroded_world(), &options, &[border], &dir, "w", &|_| true).unwrap();
        let names: Vec<_> = files.iter().map(|f| f.file_name().unwrap().to_str().unwrap()).collect();
        assert_eq!(names[..10], ["w_map.svg", "w_coast.svg", "w_climate.svg", "w_region.svg", "w_land.geojson", "w_contours.geojson", "w_rivers.geojson", "w_fjords.geojson", "w_lakes.geojson", "w_state-borders.geojson"]);
        assert!(["w_winds.geojson", "w_warm-currents.geojson", "w_typhoon.geojson"].iter().all(|n| names.contains(n)), "{names:?}");
        assert!(files.iter().all(|f| std::fs::metadata(f).unwrap().len() > 50));
        std::fs::remove_dir_all(&dir).unwrap();
        let too_big = VectorOptions { region: Some(RegionalMap { centre_deg: [0.0, 0.0], size_km: [30000.0, 2000.0] }), ..options };
        assert!(export_vectors(eroded_world(), &too_big, &[], &dir, "w", &|_| true).is_err());
    }
}
