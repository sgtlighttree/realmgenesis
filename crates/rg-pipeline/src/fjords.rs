//! Which valleys of a new world are fjords: the climate and rivers it has, handed to
//! `rg_erosion::fjords`.

use crate::layers::{sea_color, Layer};
use crate::river_lines::{mesh_height, Courses, STEPS};
use crate::{Hydrology, World};
use glam::DVec3;
use rg_climate::{ClimateFields, LatLonGrid};
use rg_erosion::fjords::{find, FjordInput, FjordReach};
use rg_erosion::RiverSegment;
use rg_erosion::glacial::{equilibrium_line_m, warmest_quarter};
use rg_geo::{CubeField, DetMath};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;
use rg_terrain::TerrainSampler;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// How fast it gets colder upwards in free air, °C/km. (Between ground stations it's 4.9.)
const LAPSE: f64 = 6.5;
/// Glaciers live lower than climate alone says: wind piles up snow and slopes shade it, °C.
const LOCAL_C: f64 = 1.6;

/// Height of the snow line when it was `colder_c` colder, m, on the climate's grid.
pub fn snow_line(heights: &LatLonGrid<f32>, climate: &ClimateFields, colder_c: f64) -> LatLonGrid<f32> {
    let line = |k: usize| {
        let rain: f64 = climate.precip_mm[k].iter().map(|&p| p as f64).sum();
        equilibrium_line_m(heights.data[k].max(0.0) as f64, warmest_quarter(&climate.temp_c[k]), rain, LAPSE, colder_c + LOCAL_C) as f32
    };
    LatLonGrid::from_vec(climate.width, climate.height, (0..climate.temp_c.len()).map(line).collect())
}

/// Whether the sea may cut fjords into this world's coast.
pub fn allowed(params: &crate::WorldParams) -> bool {
    let p = &params.erosion.fjords;
    p.enabled && (p.on_drawn_coasts || !params.tectonics.conditioning.is_drawn())
}

/// `bed_m`: height of the river bed per node of the height field's grid.
pub fn of_world(params: &crate::WorldParams, height_m: &CubeField<f32>, bed_m: Option<&[f32]>, hydrology: &Hydrology, climate_heights: &LatLonGrid<f32>, climate: &ClimateFields) -> Vec<FjordReach> {
    let p = &params.erosion.fjords;
    let Some(bed_m) = bed_m.filter(|_| allowed(params) && height_m.res == hydrology.flow_dir.res) else { return Vec::new() };
    let grid = Grid::new(height_m.res);
    let n = grid.n;
    let of = |f: &CubeField<f32>| -> Vec<f32> { par_map(n, |i| f.data[grid.node_sample[i] as usize]) };
    let height = of(height_m);
    let receiver: Vec<u32> = par_map(n, |i| {
        let way = DVec3::from(hydrology.flow_dir.data[grid.node_sample[i] as usize].map(f64::from));
        if way == DVec3::ZERO {
            return i as u32;
        }
        let along = |b: u32| {
            let d = grid.dir[b as usize] - grid.dir[i];
            (d - grid.dir[i] * d.dot(grid.dir[i])).normalize_or_zero().dot(way)
        };
        grid.neighbors(i).iter().copied().max_by(|&a, &b| along(a).total_cmp(&along(b))).unwrap_or(i as u32)
    });
    let line = snow_line(climate_heights, climate, p.colder_c);
    let rain = LatLonGrid::from_vec(climate.width, climate.height, climate.precip_mm.iter().map(|m| m.iter().sum::<f32>()).collect());
    let at = |g: &LatLonGrid<f32>, d: DVec3| g.sample(d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    let rain: Vec<f32> = par_map(n, |i| at(&rain, grid.dir[i]));
    let (sum, area) = (0..n).filter(|&i| height[i] > 0.0).fold((0.0, 0.0), |(s, a), i| (s + rain[i] as f64 * grid.weight[i] as f64, a + grid.weight[i] as f64));
    let mean = (sum / area.max(1e-12)).max(1.0) as f32;
    find(&FjordInput {
        grid: &grid,
        radius_m: params.tectonics.radius_m,
        receiver: &receiver,
        ocean: &height.iter().map(|&h| h <= 0.0).collect::<Vec<_>>(),
        lake: &par_map(n, |i| hydrology.lake_depth_m.sample(grid.dir[i]) > 2.0),
        height_m: &height,
        bed_m,
        snow_line_m: &par_map(n, |i| at(&line, grid.dir[i])),
        snow_line_now_m: &par_map(n, |i| at(&line, grid.dir[i]) + (p.colder_c / LAPSE * 1000.0) as f32),
        rain: &rain.iter().map(|r| r / mean).collect::<Vec<_>>(),
    })
}

/// Single precision, as in the file: where two reaches meet they have exactly the same point.
fn key(d: DVec3) -> [u32; 3] {
    d.as_vec3().to_array().map(f32::to_bits)
}

/// One fjord, or one arm of it.
pub struct Fjord {
    /// Its reaches (indices into `Hydrology::fjords`), from the sea inland.
    pub reaches: Vec<usize>,
    /// For an arm: the fjord it opens into (index in the same list, before this one).
    pub into: Option<usize>,
}

/// The reaches as whole fjords. Where two meet, the wider one goes on inland and the other is an arm.
pub fn whole(reaches: &[FjordReach]) -> Vec<Fjord> {
    let mut into: BTreeMap<[u32; 3], Vec<usize>> = BTreeMap::new();
    for (i, r) in reaches.iter().enumerate() {
        into.entry(key(r.to)).or_default().push(i);
    }
    let starts: BTreeSet<[u32; 3]> = reaches.iter().map(|r| key(r.from)).collect();
    let mut out: Vec<Fjord> = (0..reaches.len()).filter(|&i| !starts.contains(&key(reaches[i].to))).map(|i| Fjord { reaches: vec![i], into: None }).collect();
    let mut k = 0;
    while k < out.len() {
        while let Some(above) = into.remove(&key(reaches[out[k].reaches[out[k].reaches.len() - 1]].from)) {
            let main = above.iter().copied().reduce(|a, b| if reaches[b].width_m[0] > reaches[a].width_m[0] { b } else { a }).expect("not empty");
            out.extend(above.iter().filter(|&&i| i != main).map(|&i| Fjord { reaches: vec![i], into: Some(k) }));
            out[k].reaches.push(main);
        }
        k += 1;
    }
    out
}

/// One point of a fjord as a line on the terrain.
#[derive(Clone, Copy, Debug)]
pub struct FjordPoint {
    pub dir: DVec3,
    /// Height of the terrain mesh there, m (see `river_lines::mesh_height`).
    pub height_m: f64,
    /// Half the width of the water, m, and how deep it is in the middle.
    pub half_m: f64,
    pub depth_m: f64,
    /// The end in the open sea.
    pub fades: bool,
}

/// The fjords as lines, about one per reach, each with the sea reach at its mouth (for the water's
/// colour). They follow the curves the rivers are drawn along. As in `river_lines`, the first and
/// last point of a line are guides: they only say which way it goes on.
pub fn fjord_lines(hydrology: &Hydrology, surface: &TerrainSampler, tile_level: u8) -> Vec<(DVec3, Vec<FjordPoint>)> {
    // Fjords in valleys too small for a river line are added to the rivers.
    let same = |a: DVec3, b: DVec3| (a - b).length_squared() < 1.0e-12;
    let mut rivers = hydrology.rivers.clone();
    let mut sorted: Vec<usize> = (0..rivers.len()).collect();
    sorted.sort_by(|&a, &b| rivers[a].from.x.total_cmp(&rivers[b].from.x));
    let at: Vec<usize> = hydrology
        .fjords
        .iter()
        .map(|f| {
            let from = sorted.partition_point(|&k| rivers[k].from.x < f.from.x - 1.0e-6);
            let known = sorted[from..].iter().copied().take_while(|&k| rivers[k].from.x <= f.from.x + 1.0e-6).find(|&k| same(rivers[k].from, f.from));
            known.unwrap_or_else(|| {
                rivers.push(RiverSegment { from: f.from, to: f.to, area_km2: 0.0 });
                rivers.len() - 1
            })
        })
        .collect();
    let courses = Courses::new(&rivers, &[]);
    let is_land = |d: DVec3| surface.macro_height(d) > 0.0;
    let mut sea = DVec3::Z;
    // Two reaches that meet share the same point.
    let goes_on: BTreeSet<[u32; 3]> = hydrology.fjords.iter().map(|g| key(g.to)).collect();
    let mut out = Vec::new();
    for (f, &i) in hydrology.fjords.iter().zip(&at) {
        let reach = courses.reach(i);
        let mouth = !is_land(f.to);
        let head = !goes_on.contains(&key(f.from));
        let step = 1.0 / STEPS as f64;
        // Most of the part in the sea isn't drawn. A little is: its end is straight, the coast isn't.
        let shore = (1..=STEPS).find(|&k| !is_land(reach.at(k as f64 * step))).unwrap_or(STEPS);
        let last = if mouth { (shore + 1).min(STEPS) } else { STEPS };
        if mouth {
            // The colour of the water it opens into.
            sea = reach.at(last as f64 * step);
        }
        let point = |dir: DVec3, t: f64| {
            let width = f.width_m[0] as f64 + (f.width_m[1] - f.width_m[0]) as f64 * t;
            // Narrow at the inner end, open towards the sea.
            let shape = if head { (0.25 + 1.5 * t).min(1.0) } else { 1.0 } * if mouth { 1.0 + 0.5 * (t * STEPS as f64 / last as f64).powi_det(2) } else { 1.0 };
            FjordPoint { dir, height_m: mesh_height(surface, tile_level, dir), half_m: 0.5 * width * shape, depth_m: f.depth_m[0] as f64 + (f.depth_m[1] - f.depth_m[0]) as f64 * t, fades: mouth && t >= last as f64 * step - 1.0e-9 }
        };
        let before = courses.donor(i).filter(|_| !head).map_or(reach.at(-step), |d| courses.reach(d).at(1.0 - step));
        let after = courses.next(i).filter(|_| !mouth).map_or(reach.at((last + 1) as f64 * step), |j| courses.reach(j).at(step));
        let mut line = vec![point(before, 0.0)];
        line.extend((0..=last).map(|k| point(reach.at(k as f64 * step), k as f64 * step)));
        line.push(point(after, last as f64 * step));
        out.push((sea, line));
    }
    out
}

/// The water's colour in each line of [`fjord_lines`]; None on layers without water.
pub fn colours(world: &World, layer: Layer, lines: &[(DVec3, Vec<FjordPoint>)]) -> Option<Vec<[u8; 3]>> {
    lines.iter().map(|(sea, _)| sea_color(world, layer, *sea)).collect()
}

/// How much of each pixel of a world map (equirectangular, `w` by `h`) is fjord, 0 to 255. Pixels
/// without any aren't in it.
pub fn coverage(lines: &[(DVec3, Vec<FjordPoint>)], radius_m: f64, w: u32, h: u32) -> BTreeMap<usize, u8> {
    // Fjords are often narrower than a pixel: 4 x 4 samples in each, one bit for every hit.
    const N: i64 = 4;
    let mut hits: BTreeMap<usize, u16> = BTreeMap::new();
    let (w, h) = (w as i64, h as i64);
    let step = PI / (h * N) as f64; // between samples, radians
    let lat_of = |row: i64| PI / 2.0 - (row as f64 + 0.5) * step;
    let place = |d: DVec3| (d.y.atan2_det(d.x), d.z.clamp(-1.0, 1.0).asin_det());
    for (_, line) in lines {
        // The first and last point are guides.
        for pair in line[1..line.len() - 1].windows(2) {
            let ((lon0, lat0), (lon1, lat1)) = (place(pair[0].dir), place(pair[1].dir));
            let (half0, half1) = (pair[0].half_m / radius_m, pair[1].half_m / radius_m);
            let shrink = (0.5 * (lat0 + lat1)).cos_det().max(0.02);
            // Around the first point, in radians along the ground.
            let turn = (lon1 - lon0 + PI).rem_euclid(2.0 * PI) - PI;
            let (dx, dy) = (turn * shrink, lat1 - lat0);
            let len2 = (dx * dx + dy * dy).max(1e-18);
            let reach = half0.max(half1);
            let rows = ((PI / 2.0 - lat0.max(lat1) - reach) / step).floor() as i64..=((PI / 2.0 - lat0.min(lat1) + reach) / step).ceil() as i64;
            let col = |x: f64| (lon0 + x / shrink + PI) / step;
            let cols = (col(dx.min(0.0) - reach)).floor() as i64..=(col(dx.max(0.0) + reach)).ceil() as i64;
            for row in rows.filter(|r| (0..h * N).contains(r)) {
                let y = lat_of(row) - lat0;
                for c in cols.clone() {
                    let x = ((c as f64 + 0.5) * step - PI - lon0) * shrink;
                    let t = ((x * dx + y * dy) / len2).clamp(0.0, 1.0);
                    let (ex, ey) = (x - t * dx, y - t * dy);
                    let half = half0 + (half1 - half0) * t;
                    if ex * ex + ey * ey <= half * half {
                        let around = c.rem_euclid(w * N);
                        *hits.entry((row / N * w + around / N) as usize).or_default() |= 1 << (row % N * N + around % N);
                    }
                }
            }
        }
    }
    hits.into_iter().map(|(k, bits)| (k, (bits.count_ones() * 255 / 16) as u8)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mask_shows_as_much_water_as_there_is() {
        // 100 km across the date line at 60 degrees north, 5 km wide; then the same going north.
        let r = 6.371e6;
        let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
        let line = |lat: f64, lon: f64| {
            let point = |k: i32| FjordPoint { dir: at(60.0 + lat * k as f64, 180.0 + lon * k as f64), height_m: 0.0, half_m: 2500.0, depth_m: 300.0, fades: false };
            vec![(DVec3::Z, (-6..=6).map(point).collect::<Vec<_>>())]
        };
        for lines in [line(0.0, 0.18), line(0.09, 0.0)] {
            let (w, h) = (4096, 2048);
            let mask = coverage(&lines, r, w, h);
            let pixel = |k: &usize| (std::f64::consts::PI / h as f64 * r / 1000.0).powi_det(2) * crate::layers::lat_of_row((k / w as usize) as u32, h).cos_det();
            let km2: f64 = mask.iter().map(|(k, &c)| pixel(k) * c as f64 / 255.0).sum();
            // Its ends are round.
            let right = 100.0 * 5.0 + PI * 2.5 * 2.5;
            assert!((km2 / right - 1.0).abs() < 0.05, "{km2} km2, not {right}");
        }
    }

    #[test]
    fn arms_open_into_their_fjord() {
        let at = |x: f64, y: f64| DVec3::new(1.0, x * 1e-3, y * 1e-3).normalize();
        let reach = |a: (f64, f64), b: (f64, f64), w: f32| FjordReach { from: at(a.0, a.1), to: at(b.0, b.1), width_m: [w, w], depth_m: [300.0; 2] };
        let reaches = [
            reach((9.0, 9.0), (8.0, 8.0), 700.0), // another fjord
            reach((2.0, 1.0), (1.0, 0.0), 900.0), // an arm
            reach((3.0, 2.0), (2.0, 1.0), 800.0), // and further into it
            reach((1.0, 0.0), (0.0, 0.0), 3000.0),
            reach((2.0, 0.0), (1.0, 0.0), 2000.0),
        ];
        let found: Vec<(Vec<usize>, Option<usize>)> = whole(&reaches).into_iter().map(|f| (f.reaches, f.into)).collect();
        assert_eq!(found, [(vec![0], None), (vec![3, 4], None), (vec![1, 2], Some(1))]);
    }
}
