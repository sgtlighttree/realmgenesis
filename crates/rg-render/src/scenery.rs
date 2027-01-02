//! Towns, woods and fields in 3D on the globe (docs/design/scenery.md): many copies of a few dozen
//! small models, each copy an instance.
//!
//! The renderer never makes scenery. The app hands it a [`Scene`] for a tile with [`SceneryRenderer::insert`]
//! and says from which distance on it shows. Order of a picture: the ground (planet.rs), then the flat
//! covers (streets, fields), the shadows, and last the pieces, which hide each other.

use crate::rivers::LineView;
use crate::terrain::{frustum_planes, occluded_by_horizon};
use bytemuck::{Pod, Zeroable};
use glam::DVec3;
use rg_geo::TileId;
use rg_scenery::{Cover, Detail, Frame, Model, Piece, Scene};
use std::collections::HashMap;
use std::ops::Range;
use wgpu::util::DeviceExt;

/// A corner of a model as the GPU has it.
#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GpuCorner {
    at: [f32; 3],
    normal: [f32; 3],
    color: [u8; 4],
    /// Size of the whole model, m: what is smaller than a pixel isn't drawn.
    reach: f32,
}

/// `Place` in scenery.wgsl: where a tile lies.
#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Place {
    /// xyz: the middle at sea level, from the eye. w: nearer than this it doesn't show, m.
    middle: [f32; 4],
    /// w: nor further than this.
    east: [f32; 4],
    north: [f32; 4],
    up: [f32; 4],
    /// Where a shadow falls for each metre of height, towards east and north; how dark it is.
    shadow: [f32; 4],
}

/// Pieces smaller than this don't show, and have no shadow below the second. scenery.wgsl has the same
/// numbers, for each piece; here whole runs are left out.
const SMALLEST_PX: f32 = 0.8;
const SMALLEST_SHADOW_PX: f32 = 2.0;

/// Uniform buffers are bound in steps of this many bytes.
const STEP: u64 = 256;

/// Where a model is in the buffers of the kit.
struct Part {
    indices: Range<u32>,
    first_corner: i32,
}

struct Tile {
    frame: Frame,
    pieces: Option<wgpu::Buffer>,
    /// Which model each range of instances is, and how far the largest of them reaches, m.
    runs: Vec<(u32, Range<u32>, f32)>,
    covers: Option<wgpu::Buffer>,
    cover_corners: u32,
    /// A ball around everything on it: its middle as if the ground were at sea level, m.
    reach_m: f64,
    /// Lowest and highest ground, without exaggeration, m.
    grounds: [f64; 2],
    shown: Range<f32>,
}

/// What the last picture cost.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SceneryCount {
    pub tiles: usize,
    /// Without those of the shadows, like the triangles.
    pub draws: usize,
    pub pieces: usize,
    pub triangles: usize,
}

pub struct SceneryRenderer {
    covers: wgpu::RenderPipeline,
    shadows: wgpu::RenderPipeline,
    /// Darkens the picture where shadows are.
    darken: wgpu::RenderPipeline,
    pieces: wgpu::RenderPipeline,
    place_layout: wgpu::BindGroupLayout,
    places: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    corners: wgpu::Buffer,
    indices: wgpu::Buffer,
    kit: Vec<Part>,
    /// How far each model reaches from its foot, m.
    reaches: Vec<f32>,
    tiles: HashMap<(TileId, Detail), Tile>,
    /// What the next picture shows, near tiles first: those hide the most.
    /// With each, how many pixels a metre on it is at most.
    draws: Vec<((TileId, Detail), f32)>,
    /// Tiles have come or gone since the last picture.
    pub(crate) changed: bool,
    count: SceneryCount,
}

fn place_bindings(device: &wgpu::Device, layout: &wgpu::BindGroupLayout, places: &wgpu::Buffer) -> wgpu::BindGroup {
    let binding = wgpu::BufferBinding { buffer: places, offset: 0, size: wgpu::BufferSize::new(std::mem::size_of::<Place>() as u64) };
    device.create_bind_group(&wgpu::BindGroupDescriptor {
        label: Some("scenery places"),
        layout,
        entries: &[wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(binding) }],
    })
}

fn place_buffer(device: &wgpu::Device, tiles: u64) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("scenery places"),
        size: tiles * STEP,
        usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    })
}

impl SceneryRenderer {
    /// `planet_layout` is the bind group layout of `planet.wgsl` (group 0).
    pub(crate) fn new(device: &wgpu::Device, planet_layout: &wgpu::BindGroupLayout, samples: u32) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("scenery"),
            source: wgpu::ShaderSource::Wgsl(concat!(include_str!("planet.wgsl"), include_str!("scenery.wgsl")).into()),
        });
        let place_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("scenery places"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: true, min_binding_size: None },
                count: None,
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("scenery"),
            bind_group_layouts: &[Some(planet_layout), Some(&place_layout)],
            immediate_size: 0,
        });
        let corner = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Unorm8x4, 3 => Float32];
        // `model` (bytes 28 to 31) is for the CPU only.
        let attribute = |format, offset, shader_location| wgpu::VertexAttribute { format, offset, shader_location };
        use wgpu::VertexFormat::{Float32, Float32x2, Float32x3, Unorm8x4};
        let piece = [attribute(Float32x2, 0, 4), attribute(Float32, 8, 5), attribute(Float32, 12, 6), attribute(Float32x3, 16, 7), attribute(Unorm8x4, 32, 8)];
        let cover = wgpu::vertex_attr_array![0 => Float32x2, 1 => Float32, 2 => Float32, 3 => Unorm8x4];
        let slot = |size: usize, step_mode, attributes| Some(wgpu::VertexBufferLayout { array_stride: size as u64, step_mode, attributes });
        let models = [
            slot(std::mem::size_of::<GpuCorner>(), wgpu::VertexStepMode::Vertex, &corner[..]),
            slot(std::mem::size_of::<Piece>(), wgpu::VertexStepMode::Instance, &piece[..]),
        ];
        let flat = [slot(std::mem::size_of::<Cover>(), wgpu::VertexStepMode::Vertex, &cover[..])];
        let make = |vertex: &str, fragment: &str, buffers: &[Option<wgpu::VertexBufferLayout>], solid: bool, compare, blend, write_mask| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(fragment),
                layout: Some(&layout),
                vertex: wgpu::VertexState { module: &shader, entry_point: Some(vertex), compilation_options: Default::default(), buffers },
                primitive: wgpu::PrimitiveState { cull_mode: solid.then_some(wgpu::Face::Back), ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: crate::planet::DEPTH_FORMAT,
                    depth_write_enabled: Some(solid),
                    depth_compare: Some(compare),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                // Pieces fade in through the four samples of a pixel: no sorting by distance is needed.
                multisample: wgpu::MultisampleState { count: samples, alpha_to_coverage_enabled: solid, ..Default::default() },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fragment),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState { format: crate::planet::COLOR_FORMAT, blend, write_mask })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        // Reversed Z: nearer = larger depth.
        let nearer = wgpu::CompareFunction::Greater;
        let (colour, alpha) = (wgpu::ColorWrites::COLOR, wgpu::ColorWrites::ALPHA);
        // Shadows go into the picture's alpha first, where the darkest counts: two that overlap are as
        // dark as one. Then the colours are multiplied with it, and it is 1 again.
        let part = |src_factor, dst_factor, operation| wgpu::BlendComponent { src_factor, dst_factor, operation };
        use wgpu::{BlendFactor as F, BlendOperation as O};
        let darkest = wgpu::BlendState { color: part(F::One, F::One, O::Min), alpha: part(F::One, F::One, O::Min) };
        let multiply = wgpu::BlendState { color: part(F::Zero, F::DstAlpha, O::Add), alpha: part(F::One, F::Zero, O::Add) };
        let models_kit = Self::upload_kit(device, &rg_scenery::kit::models());
        let places = place_buffer(device, 64);
        Self {
            covers: make("vs_cover", "fs_cover", &flat, false, nearer, Some(wgpu::BlendState::ALPHA_BLENDING), colour),
            shadows: make("vs_shadow", "fs_shadow", &models, false, nearer, Some(darkest), alpha),
            darken: make("vs_sky", "fs_darken", &[], false, wgpu::CompareFunction::Always, Some(multiply), wgpu::ColorWrites::ALL),
            pieces: make("vs_piece", "fs_piece", &models, true, nearer, None, colour),
            bind_group: place_bindings(device, &place_layout, &places),
            place_layout,
            places,
            corners: models_kit.0,
            indices: models_kit.1,
            kit: models_kit.2,
            reaches: models_kit.3,
            tiles: HashMap::new(),
            draws: Vec::new(),
            changed: false,
            count: SceneryCount::default(),
        }
    }

    /// All models in one pair of buffers, where each is in them, and how far each reaches.
    fn upload_kit(device: &wgpu::Device, models: &[Model]) -> (wgpu::Buffer, wgpu::Buffer, Vec<Part>, Vec<f32>) {
        let (mut corners, mut indices, mut parts, mut reaches) = (Vec::<GpuCorner>::new(), Vec::<u32>::new(), Vec::new(), Vec::new());
        for m in models {
            let reach = m.corners.iter().map(|c| glam::Vec3::from(c.at).length()).fold(0.0, f32::max);
            // Below zero where people live, for the light around the house at night.
            let home = if m.corners.iter().any(|c| c.color[3] == rg_scenery::kit::LIT[3]) { -1.0 } else { 1.0 };
            parts.push(Part { indices: indices.len() as u32..(indices.len() + m.indices.len()) as u32, first_corner: corners.len() as i32 });
            corners.extend(m.corners.iter().map(|c| GpuCorner { at: c.at, normal: c.normal, color: c.color, reach: home * reach }));
            indices.extend(&m.indices);
            reaches.push(reach);
        }
        let buffer = |label, contents, usage| device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents, usage });
        (
            buffer("scenery models", bytemuck::cast_slice(&corners), wgpu::BufferUsages::VERTEX),
            buffer("scenery faces", bytemuck::cast_slice(&indices), wgpu::BufferUsages::INDEX),
            parts,
            reaches,
        )
    }

    /// Put a tile's scenery on the globe, or replace it. It shows where it is between `shown_m` metres from
    /// the eye and fades at both ends, so the two details of a tile can take over from each other: give
    /// the far one a start a little below the near one's end.
    pub fn insert(&mut self, device: &wgpu::Device, id: TileId, detail: Detail, frame: Frame, scene: &Scene, shown_m: Range<f32>) {
        // Each model has to be one run; a model that isn't in the kit is left out.
        let mut pieces: Vec<Piece> = scene.pieces.iter().filter(|p| (p.model as usize) < self.kit.len()).copied().collect();
        pieces.sort_by_key(|p| p.model);
        let size = |p: &Piece| self.reaches[p.model as usize] * p.size.into_iter().fold(0.0, f32::max);
        let mut runs: Vec<(u32, Range<u32>, f32)> = Vec::new();
        for (k, p) in pieces.iter().enumerate() {
            let k = k as u32;
            match runs.last_mut() {
                Some((model, run, most)) if *model == p.model => (run.end, *most) = (k + 1, most.max(size(p))),
                _ => runs.push((p.model, k..k + 1, size(p))),
            }
        }
        // Covers don't write their depth: the upper ones have to come later.
        let mut covers: Vec<[Cover; 3]> = scene.covers.as_chunks().0.to_vec();
        covers.sort_by(|a, b| a[0].above_m.total_cmp(&b[0].above_m));

        let mut reach_m = 0f64;
        let mut grounds = [f64::INFINITY, f64::NEG_INFINITY];
        let mut include = |at: [f32; 2], ground_m: f32, size: f32| {
            reach_m = reach_m.max((at[0].hypot(at[1]) + size) as f64);
            let ground = ground_m.max(0.0) as f64;
            grounds = [grounds[0].min(ground), grounds[1].max(ground)];
        };
        for p in &pieces {
            include(p.at, p.ground_m, size(p));
        }
        for c in covers.iter().flatten() {
            include(c.at, c.ground_m, c.above_m);
        }
        let vertices = |label, contents: &[u8]| {
            (!contents.is_empty()).then(|| device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents, usage: wgpu::BufferUsages::VERTEX }))
        };
        let tile = Tile {
            frame,
            pieces: vertices("scenery pieces", bytemuck::cast_slice(&pieces)),
            runs,
            covers: vertices("scenery covers", bytemuck::cast_slice(covers.as_flattened())),
            cover_corners: 3 * covers.len() as u32,
            reach_m,
            grounds,
            shown: shown_m,
        };
        self.tiles.insert((id, detail), tile);
        self.changed = true;
    }

    /// Change between how many metres from the eye a tile shows, if it is there.
    pub fn set_shown(&mut self, id: TileId, detail: Detail, shown_m: Range<f32>) {
        if let Some(tile) = self.tiles.get_mut(&(id, detail)) {
            self.changed |= tile.shown != shown_m;
            tile.shown = shown_m;
        }
    }

    pub fn remove(&mut self, id: TileId, detail: Detail) {
        self.changed |= self.tiles.remove(&(id, detail)).is_some();
    }

    pub fn clear(&mut self) {
        self.changed |= !self.tiles.is_empty();
        self.tiles.clear();
    }

    pub fn has(&self, id: TileId, detail: Detail) -> bool {
        self.tiles.contains_key(&(id, detail))
    }

    /// The tiles that are there, in no particular order.
    pub fn resident(&self) -> impl Iterator<Item = (TileId, Detail)> + '_ {
        self.tiles.keys().copied()
    }

    /// What the last picture cost.
    pub fn count(&self) -> SceneryCount {
        self.count
    }

    /// Choose the tiles in view and say where they are. `false`: there is nothing to draw.
    pub(crate) fn prepare(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, view: &LineView, sun: DVec3) -> bool {
        self.draws.clear();
        self.count = SceneryCount::default();
        if self.tiles.is_empty() {
            return false;
        }
        let planes = frustum_planes(&view.view_proj);
        let mut seen: Vec<(f64, (TileId, Detail), f32)> = Vec::new();
        for (key, t) in &self.tiles {
            if t.runs.is_empty() && t.covers.is_none() {
                continue;
            }
            let r = t.frame.radius_m;
            let [low, high] = t.grounds.map(|g| g * view.exaggeration);
            let centre = t.frame.up * (r + 0.5 * (low + high));
            let radius = t.reach_m + 0.5 * (high - low);
            let rel = centre - view.eye;
            let far = rel.length();
            let in_reach = far - radius < t.shown.end as f64 && far + radius > t.shown.start as f64;
            let in_view = planes.iter().all(|p| p.truncate().dot(rel) + p.w >= -radius * p.truncate().length());
            if in_reach && in_view && !occluded_by_horizon(centre, radius, view.eye, r) {
                seen.push((far, *key, (view.px_per_rad / (far - radius).max(1.0)) as f32));
            }
        }
        seen.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1 .0.cmp(&b.1 .0)));
        let mut places = vec![0u8; seen.len() * STEP as usize];
        for ((_, key, px_per_m), bytes) in seen.iter().zip(places.chunks_mut(STEP as usize)) {
            let t = &self.tiles[key];
            let f = &t.frame;
            let axis = |d: DVec3, w: f32| d.as_vec3().extend(w).to_array();
            // Low sun: shadows are as long as the height three times over at most, and fade away.
            let height = sun.dot(f.up);
            let away = -DVec3::new(sun.dot(f.east), sun.dot(f.north), 0.0) / height.max(0.05);
            let away = away.clamp_length_max(3.0);
            let dark = 0.42 * ((height - 0.03) / 0.2).clamp(0.0, 1.0);
            let place = Place {
                middle: axis(f.up * f.radius_m - view.eye, t.shown.start),
                east: axis(f.east, t.shown.end),
                north: axis(f.north, 0.0),
                up: axis(f.up, 0.0),
                shadow: [away.x as f32, away.y as f32, dark as f32, 0.0],
            };
            bytes[..std::mem::size_of::<Place>()].copy_from_slice(bytemuck::bytes_of(&place));
            self.count.tiles += 1;
            self.count.draws += t.covers.is_some() as usize;
            self.count.triangles += t.cover_corners as usize / 3;
            for (model, run, _) in t.runs.iter().filter(|r| 2.0 * r.2 * px_per_m > SMALLEST_PX) {
                self.count.draws += 1;
                self.count.pieces += run.len();
                self.count.triangles += run.len() * self.kit[*model as usize].indices.len() / 3;
            }
        }
        if self.places.size() < places.len() as u64 {
            self.places = place_buffer(device, (seen.len() * 2) as u64);
            self.bind_group = place_bindings(device, &self.place_layout, &self.places);
        }
        queue.write_buffer(&self.places, 0, &places);
        self.draws = seen.into_iter().map(|s| (s.1, s.2)).collect();
        !self.draws.is_empty()
    }

    /// Record the draws. The planet's bind group must be set as group 0.
    pub(crate) fn draw(&self, pass: &mut wgpu::RenderPass) {
        let tiles = || self.draws.iter().enumerate().map(|(k, (key, px_per_m))| (k as u32 * STEP as u32, &self.tiles[key], *px_per_m));
        pass.set_pipeline(&self.covers);
        for (offset, t, _) in tiles() {
            if let Some(covers) = &t.covers {
                pass.set_bind_group(1, &self.bind_group, &[offset]);
                pass.set_vertex_buffer(0, covers.slice(..));
                pass.draw(0..t.cover_corners, 0..1);
            }
        }
        pass.set_vertex_buffer(0, self.corners.slice(..));
        pass.set_index_buffer(self.indices.slice(..), wgpu::IndexFormat::Uint32);
        for (pipeline, from_px) in [(&self.shadows, SMALLEST_SHADOW_PX), (&self.pieces, SMALLEST_PX)] {
            pass.set_pipeline(pipeline);
            for (offset, t, px_per_m) in tiles() {
                let Some(pieces) = &t.pieces else { continue };
                pass.set_bind_group(1, &self.bind_group, &[offset]);
                pass.set_vertex_buffer(1, pieces.slice(..));
                for (model, run, _) in t.runs.iter().filter(|r| 2.0 * r.2 * px_per_m > from_px) {
                    let part = &self.kit[*model as usize];
                    pass.draw_indexed(part.indices.clone(), part.first_corner, run.clone());
                }
            }
            if std::ptr::eq(pipeline, &self.shadows) {
                pass.set_pipeline(&self.darken);
                pass.draw(0..3, 0..1);
            }
        }
    }
}
