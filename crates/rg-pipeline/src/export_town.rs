//! A town of the world as one `.glb`, for Blender and most other 3D programs
//! (`docs/design/scenery.md`, "As a file"): the ground with its streets and fields as a picture, the
//! water, and what stands on it, in a few meshes by kind. Real meters, true heights.
//!
//! The houses are one mesh, not thousands of objects: Blender would take minutes for those. In edit mode
//! "Select Linked" picks a single house, "Separate by Loose Parts" takes them apart.

use crate::close_up::display_sampler;
use crate::export_game::glb::{self, Material, Mesh};
use crate::export_game::png_of;
use crate::export_raster::{Files, Pixels};
use crate::layers::{ClimateSample, par_rows, satellite};
use crate::scenery::{Land, Scenery, tile_at};
use crate::World;
use glam::{DMat3, DVec2, DVec3, Vec3};
use rg_geo::{DetMath, TileId};
use rg_scenery::kit::{self, id};
use rg_scenery::{Corner, Cover, Detail, Frame, Model, Piece};
use rg_terrain::TerrainSampler;
use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

/// Between points of the ground, and of the water's edge, m.
const GROUND_M: f64 = 12.0;
const WATER_M: f64 = 8.0;
/// A pixel of the ground's picture, if it isn't too large for that.
const PIXEL_M: f64 = 0.5;
const MOST_PIXELS: usize = 8192;
/// The water lies so far above the ground that is drawn beneath it.
const WATER_UP_M: f64 = 0.35;

/// The meshes, and which models go into each.
const KINDS: [(&str, &[std::ops::RangeInclusive<u32>]); 7] = [
    ("Houses", &[id::COTTAGE..=id::LONGHOUSE, id::WINDMILL..=id::GRANARY]),
    ("Walls, castle and landmarks", &[id::TOWER..=id::MARKET_HALL, id::TV_TOWER..=id::ARCOLOGY, id::WALL..=id::WALL_TOWER, id::CRAG..=id::CRAG]),
    ("Great tree", &[id::GREAT_TREE..=id::GREAT_TREE]),
    ("Home trees and towers", &[id::HOME_TREE..=id::TREE_HALL]),
    ("Bridges, piers and boats", &[id::BRIDGE..=id::BOAT, id::ROPE_BRIDGE..=id::CRANE, id::CARGO_SHIP..=id::FERRY]),
    ("Fences, wells and stalls", &[id::WELL..=id::WELL, id::FENCE..=id::STALL]),
    ("Trees and rocks", &[id::FIR..=id::ROCK]),
];

/// A square around the town, on the plane that touches the planet there.
struct Place<'a> {
    world: &'a World,
    sampler: &'a TerrainSampler,
    frame: Frame,
    half_m: f64,
    /// The lowest ground: 0 in the file.
    low_m: f64,
}

impl Place<'_> {
    fn ground(&self, at: DVec2) -> f64 {
        self.sampler.macro_height(self.frame.dir(at)).max(0.0)
    }

    /// As glTF has it: x east, y up, z south.
    fn point(&self, at: DVec2, height_m: f64) -> [f32; 3] {
        [at.x as f32, (height_m - self.low_m) as f32, -at.y as f32]
    }

    /// Point `k` of a grid with `n` points a side, row by row from the north-west.
    fn grid(&self, n: usize, k: usize) -> DVec2 {
        let c = |i: usize| (i as f64 / (n - 1) as f64 * 2.0 - 1.0) * self.half_m;
        DVec2::new(c(k % n), -c(k / n))
    }

    fn holds(&self, at: DVec2) -> bool {
        at.abs().max_element() <= self.half_m
    }
}

fn points(half_m: f64, step_m: f64) -> usize {
    (2.0 * half_m / step_m).ceil() as usize + 1
}

/// Write settlement `index` (of `society.settlements`) as `<dir>/<name>.glb` and return that file.
/// The ground is the one on the screen, so a close-up there gives it hills and banks. `report` gets the
/// finished share; returning false stops it.
pub fn export_town(world: &World, index: usize, dir: &Path, name: &str, report: &dyn Fn(f64) -> bool) -> Result<PathBuf, String> {
    let sampler = display_sampler(world);
    let scenery = Scenery::new(world);
    if world.alive.as_ref().is_none_or(|a| index >= a.society.settlements.len()) {
        return Err("this town is gone".into());
    }
    let on = |share: f64| if report(share) { Ok(()) } else { Err("export stopped".to_string()) };
    on(0.02)?;
    let town = &scenery.town(world, &sampler, index).town;
    let mut place = Place { world, sampler: &sampler, frame: town.frame, half_m: (town.size_m * 1.3 + 320.0).min(4000.0), low_m: 0.0 };
    on(0.1)?;

    // All tiles that the square touches, with everything on them.
    let step = 0.4 * TileId::cell_size_m(rg_scenery::LEVEL, town.frame.radius_m) * 256.0;
    let n = points(place.half_m, step);
    let mut lands: BTreeMap<TileId, Land> = BTreeMap::new();
    let (mut pieces, mut covers) = (Vec::new(), Vec::new());
    for k in 0..n * n {
        let tile = tile_at(place.frame.dir(place.grid(n, k)));
        if lands.contains_key(&tile) {
            continue;
        }
        lands.insert(tile, scenery.land(world, &sampler, tile));
        let scene = scenery.scene(world, &sampler, tile, Detail::Near);
        let from = Frame::of_tile(tile, town.frame.radius_m);
        // North isn't quite the same way in both frames.
        let turn = from.east.dot(place.frame.north).atan2_det(from.east.dot(place.frame.east));
        let at = |p: [f32; 2]| place.frame.at(from.dir(DVec2::new(p[0] as f64, p[1] as f64)));
        pieces.extend(scene.pieces.iter().map(|p| (at(p.at), Piece { turn: p.turn + turn as f32, ..*p })).filter(|p| place.holds(p.0)));
        covers.extend(scene.covers.chunks_exact(3).map(|t| [0, 1, 2].map(|i| (at(t[i].at), t[i]))));
        on(0.1 + 0.25 * k as f64 / (n * n) as f64)?;
    }
    let n = points(place.half_m, GROUND_M);
    let heights: Vec<f64> = (0..n * n).map(|k| place.ground(place.grid(n, k))).collect();
    place.low_m = heights.iter().copied().fold(f64::MAX, f64::min);
    on(0.4)?;
    let mut meshes = vec![ground(&place, n, &heights, covers)?];
    on(0.7)?;
    meshes.push(water(&place, &lands));
    on(0.75)?;
    meshes.extend(standing(&place, &pieces)?);
    on(0.85)?;
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let mut files = Files::default();
    let file = format!("{name}.glb");
    let mut out = files.create(dir, &file)?;
    let written = glb::write(&mut out, &meshes).and_then(|()| out.flush()).map_err(|e| format!("can't write {file}: {e}"));
    drop(out);
    files.finish(written.is_ok())?;
    written?;
    on(1.0)?;
    Ok(dir.join(file))
}

fn ground(place: &Place, n: usize, heights: &[f64], covers: Vec<[(DVec2, Cover); 3]>) -> Result<Mesh, String> {
    let cell_m = 2.0 * place.half_m / (n - 1) as f64;
    let h = |x: usize, y: usize| heights[y * n + x];
    let normal = |k: usize| {
        let (x, y) = (k % n, k / n);
        let (w, e, up, down) = (x.saturating_sub(1), (x + 1).min(n - 1), y.saturating_sub(1), (y + 1).min(n - 1));
        let (along, south) = ((h(e, y) - h(w, y)) / ((e - w) as f64 * cell_m), (h(x, down) - h(x, up)) / ((down - up) as f64 * cell_m));
        DVec3::new(-along, 1.0, -south).normalize().as_vec3().to_array()
    };
    let wide = n as u32;
    let squares = (0..wide - 1).flat_map(|y| (0..wide - 1).map(move |x| y * wide + x));
    let px = ((2.0 * place.half_m / PIXEL_M) as usize).min(MOST_PIXELS);
    Ok(Mesh {
        name: "Ground".into(),
        positions: (0..n * n).map(|k| place.point(place.grid(n, k), heights[k])).collect(),
        normals: (0..n * n).map(normal).collect(),
        uvs: (0..n * n).map(|k| [k % n, k / n].map(|v| (v as f64 / (n - 1) as f64) as f32)).collect(),
        triangles: squares.flat_map(|k| [k, k + wide, k + 1, k + 1, k + wide, k + wide + 1]).collect(),
        material: Material { color: [1.0; 4], rough: 1.0, picture: Some(png_of(px, Pixels::Color, painted(place, px, covers).as_flattened(), "Ground with streets and fields")?), normals: None, is_table: false },
    })
}

/// The ground's own color, and on it the fields, yards and streets, seen from above.
fn painted(place: &Place, px: usize, mut covers: Vec<[(DVec2, Cover); 3]>) -> Vec<[u8; 3]> {
    const COARSE: usize = 33;
    let base: Vec<Vec3> = (0..COARSE * COARSE)
        .map(|k| {
            let at = place.grid(COARSE, k);
            let d = place.frame.dir(at);
            let (lat, lon, h) = (d.z.asin_det(), d.y.atan2_det(d.x), place.ground(at) as f32);
            let c = satellite(&ClimateSample::at(place.world, lat, lon, h), h, lat);
            // A photo from orbit sees mostly trees and their shadows; the grass between them is lighter.
            Vec3::from(c.map(|v| v as f32)).lerp(Vec3::new(132.0, 136.0, 88.0), 0.35)
        })
        .collect();
    let mut out = vec![[0u8; 3]; px * px];
    par_rows(&mut out, px, |y, row| {
        for (x, to) in row.iter_mut().enumerate() {
            let c = |v: usize| (v as f32 + 0.5) / px as f32 * (COARSE - 1) as f32;
            let (u, v) = (c(x), c(y));
            let k = v as usize * COARSE + u as usize;
            let (fu, fv) = (u.fract(), v.fract());
            let c = base[k].lerp(base[k + 1], fu).lerp(base[k + COARSE].lerp(base[k + COARSE + 1], fu), fv);
            *to = c.to_array().map(|v| v as u8);
        }
    });
    // The upper ones later: streets over fields.
    covers.sort_by(|a, b| a[0].1.above_m.total_cmp(&b[0].1.above_m));
    let scale = px as f64 / (2.0 * place.half_m);
    let to_px = |p: DVec2| DVec2::new(p.x + place.half_m, place.half_m - p.y) * scale - 0.5;
    for t in covers {
        let p = t.map(|c| to_px(c.0));
        let area = (p[1] - p[0]).perp_dot(p[2] - p[0]);
        if area.abs() < 1e-9 {
            continue;
        }
        let (lo, hi) = (p[0].min(p[1]).min(p[2]), p[0].max(p[1]).max(p[2]));
        let range = |lo: f64, hi: f64| lo.ceil().max(0.0) as usize..(hi.floor() + 1.0).clamp(0.0, px as f64) as usize;
        for y in range(lo.y, hi.y) {
            for x in range(lo.x, hi.x) {
                let q = DVec2::new(x as f64, y as f64);
                let share = [0, 1, 2].map(|k| (p[(k + 1) % 3] - q).perp_dot(p[(k + 2) % 3] - q) / area);
                if share.iter().any(|s| *s < 0.0) {
                    continue;
                }
                let c: [f64; 4] = std::array::from_fn(|i| (0..3).map(|k| share[k] * t[k].1.color[i] as f64).sum());
                let to = &mut out[y * px + x];
                *to = std::array::from_fn(|i| (to[i] as f64 + (c[i] - to[i] as f64) * c[3] / 255.0) as u8);
            }
        }
    }
    out
}

/// Sea, lakes and rivers: a sheet a little above the ground, cut along the shores.
fn water(place: &Place, lands: &BTreeMap<TileId, Land>) -> Mesh {
    let n = points(place.half_m, WATER_M);
    // How far into the water each point is, m; below 0 on land.
    let mut deep = vec![0f32; n * n];
    par_rows(&mut deep, n, |y, row| {
        for (x, to) in row.iter_mut().enumerate() {
            let d = place.frame.dir(place.grid(n, y * n + x));
            let Some(land) = lands.get(&tile_at(d)) else {
                *to = -1.0;
                continue;
            };
            let at = land.frame.at(d);
            let still = if land.is_wet(land.uv(at)) { 0.5 * WATER_M } else { -0.5 * WATER_M };
            *to = still.max(-land.to_river(at)) as f32;
        }
    });
    let mut number: BTreeMap<(usize, usize), u32> = BTreeMap::new();
    let (mut positions, mut triangles) = (Vec::new(), Vec::new());
    // A corner (both the same) or the shore between two.
    let mut point = |a: usize, b: usize| {
        *number.entry((a.min(b), a.max(b))).or_insert_with(|| {
            let t = if a == b { 0.0 } else { (deep[a] / (deep[a] - deep[b])) as f64 };
            let at = place.grid(n, a).lerp(place.grid(n, b), t);
            positions.push(place.point(at, place.ground(at) + WATER_UP_M));
            positions.len() as u32 - 1
        })
    };
    for k in (0..(n - 1) * (n - 1)).map(|k| k / (n - 1) * n + k % (n - 1)) {
        for t in [[k, k + n, k + 1], [k + 1, k + n, k + n + 1]] {
            let mut sheet = Vec::with_capacity(4);
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                if deep[a] > 0.0 {
                    sheet.push(point(a, a));
                }
                if (deep[a] > 0.0) != (deep[b] > 0.0) {
                    sheet.push(point(a, b));
                }
            }
            for i in 2..sheet.len() {
                triangles.extend([sheet[0], sheet[i - 1], sheet[i]]);
            }
        }
    }
    let material = Material { color: [0.03, 0.10, 0.14, 1.0], rough: 0.08, picture: None, normals: None, is_table: false };
    Mesh { name: "Water".into(), normals: vec![[0.0, 1.0, 0.0]; positions.len()], positions, uvs: Vec::new(), triangles, material }
}

/// The colors of all houses and trees are fields of one small picture: programs agree on pictures, but
/// not on what to do with colors stored at the corners. 5 bits of red and blue, 6 of green.
const TABLE: usize = 256;

fn table() -> Result<Vec<u8>, String> {
    let wide = |v: usize, bits: u32| (v * 255 / ((1 << bits) - 1)) as u8;
    let all: Vec<u8> = (0..TABLE * TABLE).flat_map(|k| [wide(k >> 11, 5), wide(k >> 5 & 63, 6), wide(k & 31, 5)]).collect();
    png_of(TABLE, Pixels::Color, &all, "Table of colors")
}

fn in_table(c: [u8; 3]) -> [f32; 2] {
    let near = |v: u8, bits: u32| (v as usize * ((1 << bits) - 1) + 127) / 255;
    let k = near(c[0], 5) << 11 | near(c[1], 6) << 5 | near(c[2], 5);
    [k % TABLE, k / TABLE].map(|v| (v as f32 + 0.5) / TABLE as f32)
}

fn standing(place: &Place, pieces: &[(DVec2, Piece)]) -> Result<Vec<Mesh>, String> {
    let models = kit::models();
    let snowy = pieces.iter().any(|(_, p)| p.tint[3] < 255);
    let walls: Vec<Solid> = models.iter().map(|m| Solid::new(m, false, snowy)).collect();
    let glass: Vec<Solid> = models.iter().map(|m| Solid::new(m, true, false)).collect();
    // All windows are one mesh with a material of its own: for a picture at night that one has to glow.
    let material = Material { color: [0.1, 0.1, 0.11, 1.0], rough: 0.3, picture: None, normals: None, is_table: false };
    let mut windows = Mesh { name: "Windows".into(), positions: Vec::new(), normals: Vec::new(), uvs: Vec::new(), triangles: Vec::new(), material };
    for (at, p) in pieces {
        add(place, &mut windows, &glass[p.model as usize], *at, p);
    }
    windows.uvs.clear();
    let kinds = KINDS
        .iter()
        .map(|(name, which)| {
            let material = Material { color: [1.0; 4], rough: 0.9, picture: Some(table()?), normals: None, is_table: true };
            let mut mesh = Mesh { name: name.to_string(), positions: Vec::new(), normals: Vec::new(), uvs: Vec::new(), triangles: Vec::new(), material };
            for (at, p) in pieces.iter().filter(|(_, p)| which.iter().any(|r| r.contains(&p.model))) {
                add(place, &mut mesh, &walls[p.model as usize], *at, p);
            }
            Ok(mesh)
        });
    kinds.chain(std::iter::once(Ok(windows))).collect()
}

/// A model whose faces share their corners, which makes the file a third as large. The faces are flat all
/// the same: the file has no normals, and then programs take those of the faces.
struct Solid {
    corners: Vec<Corner>,
    triangles: Vec<u32>,
}

impl Solid {
    /// Only its windows, or everything else. With `snowy`, faces share corners only with those that
    /// look up as much, because they get the same snow.
    fn new(model: &Model, windows: bool, snowy: bool) -> Self {
        let mut corners: Vec<Corner> = Vec::new();
        let mut triangles = Vec::new();
        for c in model.indices.iter().map(|i| model.corners[*i as usize]).filter(|c| [kit::LIT[3], kit::NEON].contains(&c.color[3]) == windows) {
            let known = corners.iter().position(|o| o.at == c.at && o.color == c.color && (!snowy || (o.normal[2] - c.normal[2]).abs() < 0.01));
            triangles.push(known.unwrap_or_else(|| {
                corners.push(c);
                corners.len() - 1
            }) as u32);
        }
        Self { corners, triangles }
    }
}

fn add(place: &Place, mesh: &mut Mesh, model: &Solid, at: DVec2, p: &Piece) {
    let turn = DMat3::from_rotation_z(p.turn as f64);
    let size = Vec3::from(p.size).as_dvec3();
    let first = mesh.positions.len() as u32;
    for c in &model.corners {
        let v = turn * (Vec3::from(c.at).as_dvec3() * size);
        mesh.positions.push(place.point(at + v.truncate(), p.ground_m as f64 + v.z));
        let tinted = |i: usize| (c.color[i] as u32 * (255 - c.color[3] as u32) + p.tint[i] as u32 * c.color[3] as u32) / 255;
        let up = (Vec3::from(c.normal).as_dvec3() / size).normalize().z as f32;
        mesh.uvs.push(in_table(p.with_snow([0, 1, 2].map(|i| tinted(i) as u8), up)));
    }
    mesh.triangles.extend(model.triangles.iter().map(|i| first + i));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::export_game::tests::open_glb;

    #[test]
    fn a_town_stands_in_its_file() {
        let world = crate::alive::tests::peopled_world();
        let towns = &world.alive.as_ref().unwrap().society.settlements;
        // A small one with a harbor, so there is water.
        let index = towns.iter().rposition(|t| t.port.is_some()).unwrap();
        let dir = std::env::temp_dir().join(format!("rg-town-{}", std::process::id()));
        let e = export_town(&world, index, &dir, "x", &|share| share < 0.5).unwrap_err();
        assert!(e == "export stopped" && !dir.exists());
        let file = export_town(&world, index, &dir, "x", &|_| true).unwrap();
        let bytes = std::fs::read(file).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();

        let (gltf, bin) = open_glb(&bytes);
        let part = |accessor: &serde_json::Value| {
            let a = &gltf["accessors"][accessor.as_u64().unwrap() as usize];
            let v = &gltf["bufferViews"][a["bufferView"].as_u64().unwrap() as usize];
            let from = v["byteOffset"].as_u64().unwrap() as usize;
            bin[from..from + v["byteLength"].as_u64().unwrap() as usize].as_chunks::<4>().0
        };
        let mesh = |name: &str| {
            let m = gltf["meshes"].as_array().unwrap().iter().find(|m| m["name"] == name)?;
            let p = &m["primitives"][0];
            let floats: Vec<f32> = part(&p["attributes"]["POSITION"]).iter().map(|b| f32::from_le_bytes(*b)).collect();
            let points: Vec<Vec3> = floats.as_chunks::<3>().0.iter().map(|&v| v.into()).collect();
            Some(part(&p["indices"]).as_chunks::<3>().0.iter().map(|t| t.map(|b| points[u32::from_le_bytes(b) as usize])).collect::<Vec<[Vec3; 3]>>())
        };
        let up = |t: &[Vec3; 3]| (t[1] - t[0]).cross(t[2] - t[0]).y;
        let ground = mesh("Ground").unwrap();
        assert!(ground.iter().all(|t| up(t) > 0.0));
        let low = ground.iter().flatten().map(|p| p.y).fold(f32::MAX, f32::min);
        assert!(low.abs() < 0.01, "{low}");
        assert!(mesh("Water").is_none_or(|w| w.iter().all(|t| up(t) > -1e-3)));
        // Houses stand with their feet in the ground below them, and have more roof than floor.
        let houses = mesh("Houses").unwrap();
        assert!(houses.iter().map(up).sum::<f32>() > 1000.0);
        let half = ground.iter().flatten().map(|p| p.x).fold(0.0, f32::max);
        let high = ground.iter().flatten().map(|p| p.y).fold(0.0, f32::max);
        assert!(houses.iter().flatten().all(|p| p.x.abs() < half + 40.0 && p.z.abs() < half + 40.0 && p.y > -8.0 && p.y < high + 40.0));
    }

    #[test]
    fn colors_come_back_from_the_table() {
        for c in [[0, 0, 0], [255, 255, 255], [168, 92, 62], [72, 106, 72]] {
            let [u, v] = in_table(c).map(|v| (v * TABLE as f32 - 0.5).round() as usize);
            let k = v * TABLE + u;
            let back = [(k >> 11) * 255 / 31, (k >> 5 & 63) * 255 / 63, (k & 31) * 255 / 31];
            assert!(c.iter().zip(back).all(|(a, b)| (*a as i32 - b as i32).abs() <= 5), "{c:?} {back:?}");
        }
    }
}
