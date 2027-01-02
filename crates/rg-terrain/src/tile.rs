//! Render tiles: 64 × 64 cells (65² vertices) plus a skirt, generated on the CPU.
//!
//! Vertices are **unrelieved**: positions lie on the sea-level sphere, and the shader
//! raises them by `max(h, 0) × exaggeration` along the local up. That way changing the
//! exaggeration (it fades as you zoom in) never invalidates the cache.

use crate::TerrainSampler;
use glam::DVec3;
use crate::patch::is_near;
use rg_geo::{DetMath, TileId, Window};

/// Cells per render-tile edge. Data tiles are 256 (ARCHITECTURE §4); 256 = 4 × 64, so a
/// render tile at level L lines up with data tile level L − 2.
pub const TILE_CELLS: u32 = 64;
const N: usize = TILE_CELLS as usize + 1; // vertices per edge
/// Vertices per tile including the skirt.
pub const TILE_VERTS: usize = N * N + 4 * N;

/// Everything the renderer needs for one tile. Positions are **relative to `center`**
/// (metres) so they fit f32 without jitter; `center` is f64 ECEF metres on the sphere.
pub struct TileData {
    pub id: TileId,
    pub center: DVec3,
    /// Sea-level sphere positions: 65² grid vertices (row-major, v then u), then the skirt.
    pub positions: Vec<[f32; 3]>,
    /// Where each vertex sits on its cube face: (s, t) in 0..1 (the warped face uv mapped
    /// from -1..1), plus the face index. The shader looks the surface gradient up there for
    /// per-pixel lighting (`gradient.rs`).
    pub face_uv: Vec<[f32; 3]>,
    /// Height above sea level (m, negative under the sea) at this tile's level.
    pub heights: Vec<f32>,
    /// The parent tile's *mesh* surface under each vertex (parent-level heights, linearly
    /// interpolated along the parent's triangles): the geomorph target.
    pub parent_heights: Vec<f32>,
    /// 1.0 for skirt vertices, 0.0 for grid vertices.
    pub skirt: Vec<f32>,
    /// Radius around `center` containing the unrelieved patch.
    pub patch_radius_m: f64,
    /// Highest point (m above sea level, ≥ 0).
    pub max_height_m: f64,
    /// Largest height gap between this tile and its children's surface (m, unexaggerated).
    /// Drives the split decision: flat or ocean tiles stop splitting early.
    pub child_error_m: f64,
    /// Largest gap between this tile and its parent's surface (m), sizes the skirt.
    pub parent_error_m: f64,
    /// No finer tiles are worth making here: the surface has no more detail.
    pub finest: bool,
}

#[derive(Clone)]
pub struct TileGenerator {
    pub sampler: TerrainSampler,
    /// The level at which tiles are fine enough for the planet's own surface. Only patches get
    /// finer ones.
    pub planet_level: u8,
}

impl TileGenerator {
    /// Ground cell size of a render tile at `level`, metres.
    pub fn cell_size_m(&self, level: u8) -> f64 {
        cell_size_m(level, self.sampler.radius_m)
    }

    /// The level that is fine enough for a patch with this window: cells about as wide as its samples.
    pub fn patch_level(&self, window: &Window) -> u8 {
        let wide = self.cell_size_m(0) / (1.25 * window.cell_m());
        (wide.log2_det().ceil().max(0.0) as u8).max(self.planet_level)
    }

    /// The finest level anywhere.
    pub fn max_level(&self) -> u8 {
        self.sampler.patches.iter().map(|p| self.patch_level(&p.window)).max().unwrap_or(self.planet_level)
    }

    /// Whether a tile shows any of a window.
    pub fn touches(&self, id: TileId, window: &Window) -> bool {
        let (u0, v0, u1, v1) = id.uv_bounds();
        let centre = id.face.uv_to_dir((u0 + u1) * 0.5, (v0 + v1) * 0.5);
        // Half a tile's diagonal; the cube's warp makes some cells a little wider than the mean.
        let reach = 1.2 * std::f64::consts::FRAC_1_SQRT_2 * TILE_CELLS as f64 * self.cell_size_m(id.level);
        id.level < 3 || is_near(window, centre, reach)
    }

    /// Pure function of (sampler, id): safe to run on any thread.
    pub fn generate(&self, id: TileId) -> TileData {
        let r = self.sampler.radius_m;
        let (u0, v0, u1, v1) = id.uv_bounds();
        let du = (u1 - u0) / TILE_CELLS as f64;
        let dv = (v1 - v0) / TILE_CELLS as f64;

        let center_dir = id.face.uv_to_dir((u0 + u1) * 0.5, (v0 + v1) * 0.5);
        let center = center_dir * r;
        let mut out = TileData {
            id,
            center,
            positions: Vec::with_capacity(TILE_VERTS),
            face_uv: Vec::with_capacity(TILE_VERTS),
            heights: Vec::with_capacity(TILE_VERTS),
            parent_heights: Vec::with_capacity(TILE_VERTS),
            skirt: Vec::with_capacity(TILE_VERTS),
            patch_radius_m: 0.0,
            max_height_m: 0.0,
            child_error_m: 0.0,
            parent_error_m: 0.0,
            finest: true,
        };
        // In a patch each level has heights of its own; elsewhere all levels show one surface.
        let cell = self.cell_size_m(id.level);
        let mut patched = false;
        for p in self.sampler.patches.iter().filter(|p| self.touches(id, &p.window)) {
            patched = true;
            out.finest &= id.level >= self.patch_level(&p.window);
        }
        out.finest &= id.level >= self.planet_level;
        for j in 0..N {
            for i in 0..N {
                let (u, v) = (u0 + i as f64 * du, v0 + j as f64 * dv);
                let dir = id.face.uv_to_dir(u, v);
                let h = self.sampler.height_at(dir, cell);
                // Every other vertex is the parent's too (see below).
                let coarse = if patched && i % 2 == 0 && j % 2 == 0 { self.sampler.height_at(dir, 2.0 * cell) } else { h };
                let p = dir * r;
                out.positions.push((p - center).as_vec3().to_array());
                // Where the vertex sits on its face (0..1), for the gradient texture lookup.
                out.face_uv.push([((u + 1.0) * 0.5) as f32, ((v + 1.0) * 0.5) as f32, id.face as u8 as f32]);
                out.heights.push(h as f32);
                out.parent_heights.push(coarse as f32);
                out.skirt.push(0.0);
                out.patch_radius_m = out.patch_radius_m.max((p - center).length());
                out.max_height_m = out.max_height_m.max(h);
            }
        }
        // Split error: the surface is smooth between vertices, so a tile is only as wrong as
        // its triangles are flat. Compare the surface at each cell centre with the average of
        // the cell's corners (this also catches peaks a coarse tile steps over).
        let hv = |i: usize, j: usize| out.heights[j * N + i].max(0.0) as f64;
        for j in 0..N - 1 {
            for i in 0..N - 1 {
                let avg = (hv(i, j) + hv(i + 1, j) + hv(i, j + 1) + hv(i + 1, j + 1)) / 4.0;
                let mid = id.face.uv_to_dir(u0 + (i as f64 + 0.5) * du, v0 + (j as f64 + 0.5) * dv);
                let e = (self.sampler.height_at(mid, 0.5 * cell).max(0.0) - avg).abs();
                out.child_error_m = out.child_error_m.max(e);
            }
        }
        // Morph target: the *parent mesh's* surface at each vertex. Even (i, j) vertices
        // coincide with parent vertices, so they keep the parent-level height. Odd ones lie
        // on parent edges (average of the two ends) or on the parent quad's a–d diagonal,
        // which is how quads are split into triangles (average of those corners). Morphing
        // fully to this makes a fine tile identical to its coarser neighbour at the border.
        let hp: Vec<f32> = out.parent_heights.clone();
        let at = |i: usize, j: usize| hp[j * N + i];
        for j in 0..N {
            for i in 0..N {
                let v = match (i % 2, j % 2) {
                    (0, 0) => at(i, j),
                    (1, 0) => 0.5 * (at(i - 1, j) + at(i + 1, j)),
                    (0, 1) => 0.5 * (at(i, j - 1) + at(i, j + 1)),
                    _ => 0.5 * (at(i - 1, j - 1) + at(i + 1, j + 1)),
                };
                out.parent_heights[j * N + i] = v;
                // How far this tile departs from its parent's mesh: sizes the skirt.
                let gap = (out.heights[j * N + i].max(0.0) - v.max(0.0)).abs() as f64;
                out.parent_error_m = out.parent_error_m.max(gap);
            }
        }
        // Skirt: copies of the border. The shader drops them below the surface by a
        // per-tile depth, hiding cracks against coarser neighbours.
        for (i, j) in skirt_border() {
            let k = j * N + i;
            out.positions.push(out.positions[k]);
            out.face_uv.push(out.face_uv[k]);
            out.heights.push(out.heights[k]);
            out.parent_heights.push(out.parent_heights[k]);
            out.skirt.push(1.0);
        }
        out
    }
}

/// Ground cell size of a render tile at `level` on a sphere of `radius_m`.
pub fn cell_size_m(level: u8, radius_m: f64) -> f64 {
    (std::f64::consts::FRAC_PI_2 * radius_m) / (TILE_CELLS as f64 * (1u64 << level) as f64)
}

/// (i, j) of the border vertices in skirt order: bottom (j=0), right, top, left.
fn skirt_border() -> impl Iterator<Item = (usize, usize)> {
    let e = N - 1;
    (0..N)
        .map(move |i| (i, 0))
        .chain((0..N).map(move |j| (e, j)))
        .chain((0..N).rev().map(move |i| (i, e)))
        .chain((0..N).rev().map(move |j| (0, j)))
}

/// The shared index buffer for every tile: the 64² grid plus the skirt strip.
pub fn tile_indices() -> Vec<u32> {
    let n = N as u32;
    let mut idx = Vec::with_capacity((TILE_CELLS * TILE_CELLS * 6) as usize + 4 * N * 12);
    for j in 0..n - 1 {
        for i in 0..n - 1 {
            let a = j * n + i;
            let (b, c, d) = (a + 1, a + n, a + n + 1);
            idx.extend_from_slice(&[a, b, d, a, d, c]);
        }
    }
    let border: Vec<u32> = skirt_border().map(|(i, j)| (j * N + i) as u32).collect();
    let base = n * n;
    for s in 0..border.len() - 1 {
        let (a, b) = (border[s], border[s + 1]);
        let (a2, b2) = (base + s as u32, base + s as u32 + 1);
        // Both windings: a skirt is seen from either side depending on the neighbour.
        idx.extend_from_slice(&[a, a2, b, b, a2, b2, a, b, a2, b, b2, a2]);
    }
    idx
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::{CubeFace, CubeField};
    use std::sync::Arc;

    fn generator() -> TileGenerator {
        let f = Arc::new(CubeField::from_fn(32, |d| (d.z * 3000.0) as f32));
        TileGenerator { sampler: TerrainSampler::new(f, 6_371_000.0), planet_level: 3 }
    }

    /// The same with a window of rough ground at 40 N 20 E, 256 samples across 300 km.
    fn with_a_patch() -> TileGenerator {
        let mut g = generator();
        let window = rg_geo::Window::new(40.0, 20.0, 300_000.0, 256, 6_371_000.0);
        let (n, last) = (window.n, window.n - 1);
        let heights = (0..n * n).map(|k| {
            let (x, y) = (k % n, k / n);
            let planet = g.sampler.macro_height(window.dir(x as f64, y as f64)) as f32;
            let edge = x == 0 || y == 0 || x == last || y == last;
            planet + if edge { 0.0 } else { (x * 7919 + y * 104_729) as f32 % 500.0 }
        });
        let patch = crate::Patch::new(window, heights.collect());
        g.sampler.patches = Arc::new(vec![patch]);
        g
    }

    /// Down to a tile that shows a place, level by level.
    fn way_to(d: DVec3, levels: u8) -> Vec<TileId> {
        let (face, u, v) = CubeFace::from_dir(d);
        let at = |a: f64, level: u8| (((a + 1.0) * 0.5 * (1u32 << level) as f64) as u32).min((1 << level) - 1);
        (0..=levels).map(|level| TileId { face, level, x: at(u, level), y: at(v, level) }).collect()
    }

    #[test]
    fn tiles_get_finer_only_in_a_patch() {
        let g = with_a_patch();
        // 1176 m between samples: cells of 1222 m are the first that are fine enough.
        assert_eq!(g.max_level(), 7);
        let place = rg_geo::Window::new(40.0, 20.0, 1.0, 16, 1.0e6).centre;
        let finest = |d: DVec3| way_to(d, 8).into_iter().map(|id| g.generate(id).finest).collect::<Vec<_>>();
        assert_eq!(finest(place), [false, false, false, false, false, false, false, true, true]);
        assert_eq!(finest(-place), [false, false, false, true, true, true, true, true, true]);
    }

    /// A tile that is all morphed looks exactly like its parent, in a patch and at its edge.
    #[test]
    fn a_tile_can_become_its_parent_in_a_patch() {
        let g = with_a_patch();
        let window = g.sampler.patches[0].window;
        for (x, y) in [(127.0, 127.0), (0.0, 100.0), (255.0, 255.0), (40.0, 3.0)] {
            let way = way_to(window.dir(x, y), 7);
            for pair in way.windows(2) {
                let (parent, tile) = (g.generate(pair[0]), g.generate(pair[1]));
                let (dx, dy) = ((pair[1].x % 2) as usize * 32, (pair[1].y % 2) as usize * 32);
                for j in 0..=32 {
                    for i in 0..=32 {
                        let (a, b) = (tile.parent_heights[2 * j * N + 2 * i], parent.heights[(dy + j) * N + dx + i]);
                        assert!((a - b).abs() < 0.01, "level {}: {a} m, its parent has {b} m", pair[1].level);
                    }
                }
            }
        }
    }

    /// Coarser copies meet the planet at the window's edge.
    #[test]
    fn a_patch_joins_the_planet_at_every_distance() {
        let g = with_a_patch();
        let (s, bare) = (&g.sampler, g.sampler.bare());
        let w = s.patches[0].window;
        for cell_m in [0.0, 2_400.0, 5_000.0, 10_000.0, 80_000.0] {
            for t in (0..255).step_by(5).map(|t| t as f64) {
                for d in [w.dir(0.001, t), w.dir(t, 254.999), w.dir(-0.001, t)] {
                    let (a, b) = (s.height_at(d, cell_m), bare.macro_height(d));
                    assert!((a - b).abs() < 3.0, "{a} m beside {b} m, seen at {cell_m} m");
                }
            }
        }
        assert!((s.macro_height(w.centre) - bare.macro_height(w.centre)).abs() > 1.0);
    }

    #[test]
    fn tile_has_expected_shape_and_bounds() {
        let t = generator().generate(TileId { face: CubeFace::PosZ, level: 3, x: 2, y: 5 });
        assert_eq!(t.positions.len(), TILE_VERTS);
        assert_eq!(t.heights.len(), TILE_VERTS);
        assert!(t.patch_radius_m > 0.0 && t.patch_radius_m < 2.0e6);
        assert!(t.child_error_m >= 0.0 && t.max_height_m > 0.0);
        let max_idx = *tile_indices().iter().max().unwrap() as usize;
        assert!(max_idx < TILE_VERTS);
    }

    #[test]
    fn shared_edges_match_between_neighbours() {
        // Same-level neighbours must produce identical edge vertices (no cracks).
        let g = generator();
        let a = g.generate(TileId { face: CubeFace::PosX, level: 4, x: 3, y: 7 });
        let b = g.generate(TileId { face: CubeFace::PosX, level: 4, x: 4, y: 7 });
        for j in 0..N {
            let ka = j * N + (N - 1);
            let kb = j * N;
            let pa = DVec3::from(a.positions[ka].map(f64::from)) + a.center;
            let pb = DVec3::from(b.positions[kb].map(f64::from)) + b.center;
            assert!((pa - pb).length() < 0.05, "edge gap {} m", (pa - pb).length());
            assert!((a.heights[ka] - b.heights[kb]).abs() < 1e-3);
        }
    }

    #[test]
    fn ocean_tiles_are_flat_and_need_no_split() {
        let t = generator().generate(TileId { face: CubeFace::NegZ, level: 5, x: 10, y: 10 });
        assert_eq!(t.max_height_m, 0.0);
        assert_eq!(t.child_error_m, 0.0);
    }
}
