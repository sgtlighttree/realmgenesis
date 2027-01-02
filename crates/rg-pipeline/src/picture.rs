//! Pictures of a part of the world without the app and without a GPU: for agents
//! (`docs/design/agent-api.md`) and tests. The ground is painted here, pixel by pixel; lines and
//! names come as an SVG to be drawn on top.

use crate::export_raster::Ground;
use crate::layers::{self, Layer, Over};
use crate::vector::{self, MapLayer, RegionalMap};
use crate::World;
use glam::{DVec2, DVec3};
use rg_geo::MapProjection;
use rg_names::Kind;
use rg_tectonics::util::par_map;
use vector::svg_out::Sheet;
use vector::Detail;

/// What a picture shows. North is up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct View {
    /// A flat map around a place, true to area; None: the whole world.
    pub map: Option<RegionalMap>,
    /// How a map of the whole world is flattened. `MapProjection::default()`: equirectangular.
    pub world: MapProjection,
    /// Pixels along the longer side.
    pub long_side: u32,
}

/// One pixel as good as covered by a letter is too small to read: a point of text in pixels.
const POINT: f64 = 1.2;

impl View {
    pub(crate) fn sheet(&self, world: &World) -> Result<Sheet, String> {
        let sheet = match self.map {
            Some(map) => vector::region_sheet(world, map)?,
            None => vector::world_sheet_in(self.world),
        };
        Ok(Sheet { long_side: self.long_side as f64, line: if self.map.is_some() { 1.2 } else { 0.5 }, ..sheet })
    }

    /// Width and height in pixels.
    pub fn size(&self) -> [u32; 2] {
        let [w, h] = match self.map {
            Some(m) => m.size_km,
            None => vector::world_sheet_in(self.world).size().to_array(),
        };
        let long = w.max(h);
        [w, h].map(|v| ((v / long * self.long_side as f64).round() as u32).max(1))
    }

    /// For the whole world: at the equator, or in the middle of the map.
    pub fn km_per_px(&self, world: &World) -> f64 {
        let radius_km = world.params.tectonics.radius_m / 1000.0;
        match self.map {
            Some(m) => m.size_km[0].max(m.size_km[1]) / self.long_side as f64,
            None => Sheet { long_side: self.long_side as f64, ..vector::world_sheet_in(self.world) }.km_per_unit(radius_km),
        }
    }

    /// The place (unit direction) at a pixel, counted from the top left corner.
    pub fn dir(&self, world: &World, x: f64, y: f64) -> Result<DVec3, String> {
        self.sheet(world)?.unplace(DVec2::new(x, y)).ok_or_else(|| "that point is beside the map".into())
    }

    /// The pixel of a place, if it is in the picture.
    pub fn pixel(&self, world: &World, dir: DVec3) -> Option<[f64; 2]> {
        let sheet = self.sheet(world).ok()?;
        let p = sheet.place(dir)?;
        (p.cmpge(DVec2::ZERO).all() && p.cmple(sheet.size()).all()).then(|| p.to_array())
    }
}

/// The ground at a place, in the finest version there is: a close-up's, or the planet's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GroundAt {
    /// Of a lake: its level. The sea is at 0 or below: its bed.
    pub height_m: f32,
    pub lake: bool,
    /// A close-up's fjord. (The planet's are lines: `fjords::fjord_lines`.)
    pub fjord: bool,
}

pub fn ground_at(world: &World, dir: DVec3) -> GroundAt {
    seen_at(world, &Ground::new(world), dir)
}

pub(crate) fn seen_at(world: &World, planet: &Ground, dir: DVec3) -> GroundAt {
    let shown = rg_geo::layered(world.close_ups.iter().map(|c| &c.window), dir).map(|l| &world.close_ups[l.main()]);
    if let Some((c, at)) = shown.and_then(|c| Some((c, c.window.place(dir)?))) {
        // What it is comes from the nearest sample, how high it is from the four around: in steps,
        // a picture finer than the samples was covered by the shadows of their edges.
        let (n, (x, y)) = (c.window.n, at);
        let nearest = y.round() as usize * n + x.round() as usize;
        let (x0, y0) = ((x as usize).min(n - 2), (y as usize).min(n - 2));
        let (fx, fy) = ((x - x0 as f64) as f32, (y - y0 as f64) as f32);
        let between = |f: &dyn Fn(usize) -> f32| {
            let row = |y: usize| f(y * n + x0) * (1.0 - fx) + f(y * n + x0 + 1) * fx;
            row(y0) * (1.0 - fy) + row(y0 + 1) * fy
        };
        // What is land is above 0 for every layer, however low it lies.
        let height_m = if c.is_sea(nearest) {
            between(&|k| c.height_m[k]).min(-0.01)
        } else if c.is_lake(nearest) {
            c.top_m(nearest).max(0.01)
        } else {
            between(&|k| c.top_m(k)).max(0.01)
        };
        return GroundAt { height_m, lake: c.is_lake(nearest), fjord: c.is_fjord(nearest) };
    }
    let height_m = planet.height_m(dir);
    GroundAt { height_m, lake: planet.is_lake(dir, height_m), fjord: false }
}

/// The ground of one layer with light from the upper left, RGB8, row by row, white beside the map. Not for layers of
/// people: [`map`] shows these.
pub fn ground(world: &World, view: &View, layer: Layer) -> Result<Vec<u8>, String> {
    ground_with(world, view, layer, &[])
}

/// The same with other layers over the first one, from the bottom up. The light comes last, so
/// relief shows through all of them.
pub fn ground_with(world: &World, view: &View, layer: Layer, over: &[Over]) -> Result<Vec<u8>, String> {
    if let Some(l) = over.iter().map(|o| o.layer).chain([layer]).find(|l| l.is_people() || *l == Layer::HeightBands) {
        return Err(format!("{} can't be painted here", l.label()));
    }
    let sheet = view.sheet(world)?;
    let [w, h] = view.size().map(|v| v as usize);
    let planet = Ground::new(world);
    let on_map: Vec<Option<DVec3>> = par_map(w * h, |i| sheet.unplace(DVec2::new((i % w) as f64 + 0.5, (i / w) as f64 + 0.5)));
    // Beside a round map any place will do: it is painted over.
    let places: Vec<DVec3> = on_map.iter().map(|d| d.unwrap_or(DVec3::X)).collect();
    let seen: Vec<(f32, bool)> = par_map(w * h, |i| {
        let g = seen_at(world, &planet, places[i]);
        // As the app shows them: like the coastal water they open into, however deep.
        (if g.fjord && layer == Layer::Satellite { g.height_m.max(-60.0) } else { g.height_m }, g.lake)
    });
    let mut out = layers::paint_places(world, layer, &places, &seen);
    if layer == Layer::Satellite {
        close_up_photos(world, &places, &mut out);
    }
    for o in over {
        let top = layers::paint_places(world, o.layer, &places, &seen);
        let water = o.water && !o.layer.lies_as_areas();
        for ((px, top), (height_m, lake)) in out.chunks_exact_mut(3).zip(top.chunks_exact(3)).zip(&seen) {
            if water || (*height_m > 0.0 && !lake) {
                let mixed = layers::mix_over([px[0], px[1], px[2]], [top[0], top[1], top[2]], o.strength);
                px.copy_from_slice(&mixed);
            }
        }
    }
    // Slopes look flat on a map of a continent: steeper there.
    let metres = view.km_per_px(world) * 1000.0;
    let steeper = 1.5 * (metres / 300.0).max(0.5).sqrt();
    let height = |x: usize, y: usize| seen[y * w + x].0.max(0.0) as f64;
    let light: Vec<f32> = par_map(w * h, |i| {
        let (x, y) = (i % w, i / w);
        if seen[i].0 <= 0.0 || seen[i].1 || on_map[i].is_none() {
            return 1.0;
        }
        let (mut x0, mut x1, mut y0, mut y1) = (x.saturating_sub(1), (x + 1).min(w - 1), y.saturating_sub(1), (y + 1).min(h - 1));
        // At the map's edge from one side only.
        let there = |x: usize, y: usize| on_map[y * w + x].is_some();
        if !there(x0, y) { x0 = x }
        if !there(x1, y) { x1 = x }
        if !there(x, y0) { y0 = y }
        if !there(x, y1) { y1 = y }
        let east = (height(x1, y) - height(x0, y)) / ((x1 - x0).max(1) as f64 * metres) * steeper;
        let south = (height(x, y1) - height(x, y0)) / ((y1 - y0).max(1) as f64 * metres) * steeper;
        // The light comes from half way up in the north-west; level ground keeps its colour.
        let lit = (0.5 * east + 0.5 * south + 1.0 / 2f64.sqrt()) / (1.0 + east * east + south * south).sqrt() * 2f64.sqrt();
        lit.clamp(0.35, 1.5) as f32
    });
    for ((px, l), on) in out.chunks_exact_mut(3).zip(light).zip(&on_map) {
        if on.is_none() {
            px.fill(255);
            continue;
        }
        px.iter_mut().for_each(|v| *v = (*v as f32 * l).min(255.0) as u8);
    }
    Ok(out)
}

/// Close-ups look like the app shows them: patches of growth, sand along the shore, mud in the sea.
fn close_up_photos(world: &World, places: &[DVec3], rgb: &mut [u8]) {
    let shown: Vec<Option<usize>> = par_map(places.len(), |i| rg_geo::layered(world.close_ups.iter().map(|c| &c.window), places[i]).map(|l| l.main()));
    for (k, c) in world.close_ups.iter().enumerate().filter(|(k, _)| shown.contains(&Some(*k))) {
        let photo = c.paint(world, Layer::Satellite, None);
        let n = c.window.n;
        for (i, px) in rgb.as_chunks_mut::<3>().0.iter_mut().enumerate().filter(|(i, _)| shown[*i] == Some(k)) {
            let Some((x, y)) = c.window.place(places[i]) else { continue };
            let (x0, y0) = ((x as usize).min(n - 2), (y as usize).min(n - 2));
            let (fx, fy) = (x - x0 as f64, y - y0 as f64);
            for (v, to) in px.iter_mut().enumerate() {
                let at = |x: usize, y: usize| photo[4 * (y * n + x) + v] as f64;
                let row = |y: usize| at(x0, y) * (1.0 - fx) + at(x0 + 1, y) * fx;
                *to = (row(y0) * (1.0 - fy) + row(y0 + 1) * fy).round() as u8;
            }
        }
    }
}

/// The planet's rivers, up to the close-ups, which have their own.
fn planet_rivers(world: &World) -> MapLayer {
    let mut layer = vector::rivers::river_layer(world);
    vector::close_ups::cut_out(world, &mut layer);
    layer
}

/// The colour of rivers in [`lines`].
pub const RIVER: [u8; 3] = [70, 118, 160];

/// Rivers, fjords in the colour of the sea on `layer` and, if anybody lives there and `people` says so, roads, borders, towns and names, for on
/// top of [`ground`]: an SVG as large as the picture.
pub fn lines(world: &World, view: &View, layer: Layer, people: bool) -> Result<String, String> {
    let sheet = Sheet { ocean: None, halo: Some([255, 255, 255]), ..view.sheet(world)? };
    let mut layers = vec![planet_rivers(world), vector::fjords::fjords_over(world, layer)];
    layers[0].style.stroke = Some(RIVER);
    layers.extend(close_rivers(world, view));
    if people {
        layers.extend(vector::people_on_top(world, Kind::State, &sheet, POINT, Detail::Shown));
    }
    Ok(vector::svg_out::svg(&layers, &sheet, ""))
}

/// The rivers of close-ups, as many as the scale allows.
fn close_rivers(world: &World, view: &View) -> Option<MapLayer> {
    let mut rivers = Vec::new();
    for c in &world.close_ups {
        for line in c.rivers() {
            // The first and last point are guides.
            let shown = line[1..line.len() - 1].iter().skip_while(|p| p.seen_m < 1000.0 * view.km_per_px(world) as f32);
            rivers.push((String::new(), shown.map(|p| p.dir).collect::<Vec<_>>()));
        }
    }
    rivers.retain(|r| r.1.len() > 1);
    let style = vector::Style { fill: None, stroke: Some(RIVER), stroke_width: 0.6, dash: None };
    (!rivers.is_empty()).then(|| MapLayer::lines("Rivers up close", style, rivers))
}

/// A drawn map with states, cultures (`Kind::People`) or religions in colours: an SVG as large as
/// the picture. `layers`: from [`vector::world_layers`], which takes a while; keep them.
pub fn map(world: &World, layers: &[MapLayer], view: &View, kind: Kind) -> Result<String, String> {
    let sheet = view.sheet(world)?;
    Ok(match view.map {
        Some(_) => vector::region_svg(world, layers, kind, &sheet, POINT, Detail::Shown, ""),
        None => vector::svg_out::svg(&vector::with_people(world, layers, kind, &sheet, POINT, Detail::Shown), &sheet, ""),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;
    use rg_geo::ProjectionKind;

    fn view(centre_deg: [f64; 2]) -> View {
        View { map: Some(RegionalMap { centre_deg, size_km: [1200.0, 800.0] }), world: MapProjection::default(), long_side: 300 }
    }

    #[test]
    fn a_pixel_is_a_place_and_back() {
        let w = peopled_world();
        let v = view([48.0, 170.0]);
        assert_eq!((v.size(), v.km_per_px(&w)), ([300, 200], 4.0));
        for p in [[0.5, 0.5], [150.0, 100.0], [299.0, 13.0]] {
            let back = v.pixel(&w, v.dir(&w, p[0], p[1]).unwrap()).unwrap();
            assert!((back[0] - p[0]).abs() < 1e-6 && (back[1] - p[1]).abs() < 1e-6, "{back:?}");
        }
        let middle = v.dir(&w, 150.0, 100.0).unwrap();
        assert!(middle.angle_between(layers::dir(48f64.to_radians(), 170f64.to_radians())) < 1e-9);
        assert_eq!(v.pixel(&w, -middle), None);
        let world = View { map: None, world: MapProjection::default(), long_side: 300 };
        assert_eq!(world.size(), [300, 150]);
        let p = world.pixel(&w, layers::dir(0.0, 0.0)).unwrap();
        assert!((p[0] - 150.0).abs() < 1e-6 && (p[1] - 75.0).abs() < 1e-6, "{p:?}");
    }

    #[test]
    fn a_world_map_in_any_projection() {
        let w = peopled_world();
        for kind in ProjectionKind::ALL {
            for what in [MapProjection::new(kind), MapProjection { kind, middle_deg: [35.0, 100.0], turn_deg: 20.0 }] {
                let v = View { map: None, world: what, long_side: 240 };
                let [wide, high] = v.size();
                assert!(wide.max(high) == 240 && wide.min(high) > 80, "{what:?}: {wide} x {high}");
                let rgb = ground(&w, &v, Layer::Elevation).unwrap();
                let sheet = v.sheet(&w).unwrap();
                let mut on = 0;
                for i in 0..wide * high {
                    let (x, y) = ((i % wide) as f64 + 0.5, (i / wide) as f64 + 0.5);
                    let Some(d) = sheet.unplace(DVec2::new(x, y)) else {
                        assert_eq!(rgb[i as usize * 3..][..3], [255; 3], "{what:?}: paint beside the map");
                        continue;
                    };
                    on += 1;
                    // Within a pixel; at a cut the place may be drawn on the other side of it.
                    let p = sheet.place(d).unwrap();
                    let back = sheet.unplace(p).unwrap_or(d);
                    assert!(back.angle_between(d) < 1e-6, "{what:?} at {x}, {y}: {p:?}");
                }
                assert!(on as f64 > 0.4 * (wide * high) as f64, "{what:?}: {on} pixels of map");
                let svg = lines(&w, &v, Layer::Satellite, true).unwrap();
                assert!(!svg.contains("NaN") && !svg.contains("inf"), "{what:?}");
                assert_eq!(svg.contains("Map_edge"), what != MapProjection::default(), "{what:?}");
            }
        }
    }

    #[test]
    fn close_ups_have_the_colours_of_the_app() {
        let mut w = crate::alive::tests::small_world();
        let c = crate::close_up::tests::made_up(0, 10.0);
        let photo = c.paint(&w, Layer::Satellite, None);
        w.close_ups = vec![std::sync::Arc::new(c)];
        let v = View { map: Some(RegionalMap { centre_deg: [10.0, 30.0], size_km: [30.0, 20.0] }), world: MapProjection::default(), long_side: 300 };
        let rgb = ground(&w, &v, Layer::Satellite).unwrap();
        let c = &w.close_ups[0];
        // Level water has no shading: there both are the same.
        let mut seen = 0;
        for i in (0..300 * 200).filter(|i| i % 7 == 0) {
            let (x, y) = c.window.place(v.dir(&w, (i % 300) as f64 + 0.5, (i / 300) as f64 + 0.5).unwrap()).unwrap();
            let at = y.round() as usize * c.window.n + x.round() as usize;
            let sea = [0, 1, c.window.n, c.window.n + 1].iter().all(|o| c.is_sea(y as usize * c.window.n + x as usize + o));
            if sea {
                seen += 1;
                assert!((0..3).all(|k| rgb[3 * i + k].abs_diff(photo[4 * at + k]) < 25), "{:?} {:?}", &rgb[3 * i..][..3], &photo[4 * at..][..3]);
            }
        }
        println!("{seen} of the sea");
        assert!(seen > 100);
    }

    #[test]
    fn the_ground_shows_land_and_sea_where_they_are() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let port = a.society.settlements.iter().find(|t| t.port.is_some_and(|p| p.kind == rg_settle::PortKind::Sea)).unwrap().dir;
        let v = view(crate::alive::gazetteer::degrees(port).into());
        let rgb = ground(&w, &v, Layer::Elevation).unwrap();
        assert_eq!(rgb.len(), 300 * 200 * 3);
        let surface = crate::terrain_sampler(&w);
        let (mut land, mut sea, mut wrong) = (0, 0, 0);
        for (i, px) in rgb.chunks_exact(3).enumerate() {
            let h = surface.macro_height(v.dir(&w, (i % 300) as f64 + 0.5, (i / 300) as f64 + 0.5).unwrap());
            // The sea's colours are blue.
            let blue = px[2] > px[0].saturating_add(20) && px[2] > px[1];
            if h > 0.0 { land += 1 } else { sea += 1 }
            wrong += (blue != (h <= 0.0)) as u32;
        }
        println!("{land} land, {sea} sea, {wrong} wrong");
        assert!(land > 1000 && sea > 1000 && wrong < (land + sea) / 50);
        assert!(ground(&w, &v, Layer::States).is_err());
        let svg = lines(&w, &v, Layer::Satellite, true).unwrap();
        assert!(svg.contains("id=\"Towns\"") && svg.contains("paint-order") && !svg.contains("id=\"Land\""));
    }
}
