//! The planet renderer: a 3D globe or a flat map (`flat_map.rs`), drawn offscreen.
//!
//! Both views sample the same **layer texture** (an equirectangular sRGB albedo image the
//! app bakes for the active layer: satellite, Köppen, plates…) and **height texture**
//! (metres, used for 2D hillshade). The globe additionally uses a displaced mesh: drawn first, only
//! its depth, then coloured pixel by pixel (docs/design/raster-renderer.md).

use crate::close_ups::{CloseUpColours, CloseUpImage, CloseUps};
use crate::flat_map::{block_indices, FlatMap, FlatVertex, BLOCK};
use crate::paper::{DrawnLook, DrawnStyle, Paper};
use crate::rivers::{handover, vertex_buffer, LineMode, LineView, RiverLines, RiverPoint};
use crate::scenery::SceneryRenderer;
use crate::terrain::{TileCache, TileInstance, TileVertex};
use crate::timer::{FrameTime, GpuTimer};
use crate::EarthCamera;
use bytemuck::{Pod, Zeroable};
use glam::DVec3;
use std::collections::HashMap;
use wgpu::util::DeviceExt;

pub const COLOR_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
/// What egui reads the picture as: the same bytes, taken as they are. (Reading them as sRGB made
/// everything in the window much too dark, until 2026-12-24.)
const UI_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;
pub const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;
const SAMPLES: u32 = 4;

/// An equirectangular RGBA8 (sRGB) image: row 0 = north pole, column 0 = lon -180°. Alpha is 255
/// on land, 128 in lakes and 0 at sea, so that they don't run into each other at the shore.
#[derive(Clone, Debug)]
pub struct LayerImage {
    pub width: u32,
    pub height: u32,
    pub rgba: Vec<u8>,
}

/// The river distance field (s08b): one byte per texel, equirectangular like the layer but
/// finer, so rivers stay thin lines when zoomed in. See `rg_pipeline::layers::bake_rivers`
/// for the encoding; 255 everywhere = no rivers.
#[derive(Clone, Debug)]
pub struct RiverImage {
    pub width: u32,
    pub height: u32,
    pub field: Vec<u8>,
}

/// What a layer's colours are, and so how they look close up.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum LayerLook {
    /// Colours that change gradually.
    #[default]
    Picture,
    /// Areas of one colour each, drawn with sharp borders. Sea and lakes have these colours (sRGB);
    /// the layer's alpha doesn't count.
    Areas { sea: [u8; 3], lake: [u8; 3] },
    /// Köppen's climate zones, worked out for every pixel from [`ClimateImage`]. The layer has the
    /// sea's colours.
    ClimateZones,
    /// Land as seen from space, worked out for every pixel from [`ClimateImage`]. Sea and lakes come
    /// from the layer.
    /// `lake` is the colour of one that is smaller than the texels of the layer (sRGB).
    Satellite { lake: [u8; 3] },
    /// A map drawn by hand. The layer's own colours don't count, those of close-ups do.
    Drawn(Box<DrawnLook>),
}

/// How many layers can lie over the first one.
pub const OVERLAYS: usize = 3;

/// Another layer over the one of [`PlanetRenderer::set_layer`]. Its strength is in
/// [`RenderStyle::overlays`], so a slider needs no new picture.
#[derive(Clone, Copy, Debug)]
pub struct Overlay<'a> {
    pub image: &'a LayerImage,
    pub kind: OverlayKind,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum OverlayKind {
    /// Colours that change gradually, on land only: the water stays as it is.
    #[default]
    Land,
    /// The same over water too.
    LandAndWater,
    /// Areas of one colour each on land, with sharp borders. Where the alpha is below 255 nothing
    /// lies over the ground.
    Areas,
}

/// The climate for [`LayerLook::ClimateZones`].
#[derive(Clone, Debug)]
pub struct ClimateImage {
    pub width: u32,
    pub height: u32,
    /// Seven images after each other, equirectangular: temperature of January to April, May to
    /// August and September to December (°C), rain in the same months (mm), and the height the
    /// climate was made for (m, in the first value).
    pub data: Vec<[f32; 4]>,
    /// °C less per metre up; how fast rain grows with height; mm a year from which it doesn't.
    pub rule: [f32; 3],
    /// sRGB, by the class's number; 0 is no class.
    pub colours: [[u8; 3]; 31],
    /// The ground of each as seen from space, the same way.
    pub ground: [[u8; 3]; 31],
}

/// The coast and the shores of lakes on the cube's faces, `(res + 1)²` samples each as in
/// [`GradientImage`], two bytes per sample: land against sea, lake against land, 128 on the line
/// (`rg_pipeline::layers::bake_coast`).
#[derive(Clone, Debug)]
pub struct CoastImage {
    pub res: u32,
    pub field: Vec<u8>,
}

/// Clouds on the cube's faces, `(res + 1)²` samples each as in [`GradientImage`], two bytes per
/// sample: how much they hide, and how high they stand (`rg_pipeline::clouds`).
#[derive(Clone, Debug)]
pub struct CloudImage {
    pub res: u32,
    pub data: Vec<u8>,
    /// How far they go within an hour, radians, on faces with `drift_res`.
    pub drift_res: u32,
    pub drift: Vec<[f32; 2]>,
}

/// An equirectangular height image in metres above sea level.
#[derive(Clone, Debug)]
/// The displayed surface's gradient on the cube faces (`rg_terrain::gradient`): six faces
/// of `(res + 1)²` samples, face-major then row-major, each `[d h/d east, d h/d north]`.
pub struct GradientImage {
    pub res: u32,
    pub data: Vec<[f32; 2]>,
}

pub struct HeightImage {
    pub width: u32,
    pub height: u32,
    pub metres: Vec<f32>,
    /// What makes the edges of snow ragged on [`LayerLook::Satellite`], per sample. Empty: nothing.
    pub snow_noise: Vec<f32>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ViewMode {
    Globe,
    Map,
}

/// The plain grid's viewport (longitude and latitude as x and y). For other maps see [`FlatMap`].
#[derive(Clone, Copy, Debug)]
pub struct MapView {
    pub center_lon: f64,
    pub center_lat: f64,
    /// Visible longitude span in radians (2π = whole world).
    pub width_rad: f64,
}

impl Default for MapView {
    fn default() -> Self {
        Self { center_lon: 0.0, center_lat: 0.0, width_rad: std::f64::consts::TAU }
    }
}

impl MapView {
    /// (lon, lat) radians under a point given in viewport fractions (0..1, y down).
    pub fn lonlat_at(&self, fx: f64, fy: f64, aspect: f64) -> (f64, f64) {
        let lon = self.center_lon + (fx - 0.5) * self.width_rad;
        let lat = self.center_lat - (fy - 0.5) * self.width_rad / aspect;
        (lon, lat)
    }
}

/// What is drawn decides which version of the shader draws it: one for everything would make every
/// pixel pay for everything. Each is made when it is first needed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Version {
    of: Surface,
    look: u8,
    close_ups: bool,
    overlays: bool,
    xray: Xray,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Surface {
    Globe,
    /// The plain map, longitude by latitude.
    Map,
    /// A mesh in another projection.
    FlatMesh,
}

/// Everything a picture depends on, besides the textures and tiles: who changes one of those clears it.
#[derive(PartialEq)]
struct Drawn {
    globals: Globals,
    by_hand: Option<DrawnStyle>,
    version: Version,
    map: FlatMap,
    tiles: Vec<TileInstance>,
}

/// Something else than the picture, for finding out what is wrong with it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Xray {
    #[default]
    Off,
    /// Light and shadow on white ground.
    Light,
    /// Which way the ground faces, as the light sees it: red east, green north, blue up.
    Slopes,
    /// The triangles of the shape itself, each lit as flat as it is. Only on the globe.
    Triangles,
    /// How fine the ground is that is known here: grey the planet's own, then from blue to red the
    /// finer the close-up.
    Detail,
}

#[derive(Clone, Copy, Debug)]
pub struct RenderStyle {
    pub xray: Xray,
    pub sun_dir: DVec3,
    /// 0 = flat colour, 1 = full relief shading.
    pub relief_shading: f32,
    pub ocean_specular: bool,
    /// The satellite layer as a photo: more contrast, dark water, creeks as faint as they are narrow.
    /// Off: the layer's own colours.
    pub photo: bool,
    /// How strongly the sea floor's relief shows through the water, 0..1.
    pub sea_floor: f32,
    pub radius_m: f64,
    /// Vertical exaggeration for 2D hillshade.
    pub map_exaggeration: f32,
    /// River tint (sRGB 0–255) applied over the river coverage in the layer's alpha.
    pub river_rgb: [u8; 3],
    /// Latitude/longitude grid (the degree labels are drawn by the UI).
    pub graticule: bool,
    /// Beside the flat map (sRGB).
    pub background: [u8; 3],
    /// Draw rivers as lines when zoomed in (`rivers.rs`). Off: the distance field at every zoom.
    pub river_lines: bool,
    /// How strong each overlay is (see [`PlanetRenderer::set_overlays`]), 0 to 1.
    pub overlays: [f32; OVERLAYS],
    /// Night by a full moon, 0 to 1: dark and blue, with lamps behind the windows of the 3D towns.
    pub night: f32,
    /// Clouds over the planet ([`PlanetRenderer::set_clouds`]), 0 to 1. They fade away on the way down.
    pub clouds: f32,
    /// They drift with the wind: how far through a round, 0 to 1 (`clouds_at` in `planet.wgsl`).
    /// `None`: they stand still.
    pub drift: Option<f32>,
    /// Pixels of the picture for a point of the screen: pens on [`LayerLook::Drawn`] are as wide on every
    /// screen.
    pub px_per_point: f32,
}

impl Default for RenderStyle {
    fn default() -> Self {
        Self {
            xray: Xray::Off,
            sun_dir: DVec3::new(1.0, 0.6, 0.35),
            relief_shading: 1.0,
            ocean_specular: true,
            photo: false,
            sea_floor: 0.7,
            radius_m: 6_371_000.0,
            map_exaggeration: 12.0,
            river_rgb: [46, 96, 132],
            graticule: true,
            background: [4, 5, 9],
            river_lines: true,
            overlays: [1.0; OVERLAYS],
            night: 0.0,
            clouds: 0.0,
            drift: None,
            px_per_point: 1.0,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, PartialEq)]
struct Globals {
    view_proj: [[f32; 4]; 4],
    sun_dir: [f32; 4],
    eye: [f32; 4],
    params: [f32; 4],
    map: [f32; 4],
    /// Globe LOD: x = pixels per radian, y = cell size (px) at which a tile shows its
    /// parent's surface (morph 0), z = morph range (px). See `vs_tile`.
    /// w = lat/lon grid spacing in degrees (0 = off).
    lod: [f32; 4],
    /// xyz: river tint (linear), w: viewport width (px).
    river: [f32; 4],
    /// Strength of the river field (x) and of the river lines (y), metres per field texel (z),
    /// field texels per screen pixel at the view centre (w).
    river_lod: [f32; 4],
    /// See [`LayerLook`]: which one (x), and its colours (linear). yzw: beside the flat map.
    look: [f32; 4],
    area_sea: [f32; 4],
    area_lake: [f32; 4],
    /// Overlays: strength (0 = none) and kind.
    over_strength: [f32; 4],
    over_kind: [f32; 4],
    /// Clouds: how much of them (x), how high above the ground they are drawn, m (y); 1 for [`LayerLook::Drawn`] (z);
    /// 0 if they stand still, else 1 and how far through the round of their drift (w).
    clouds: [f32; 4],
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Zones {
    rule: [f32; 4],
    colours: [[f32; 4]; 31],
    ground: [[f32; 4]; 31],
}

/// sRGB as the GPU reads it from a texture.
pub(crate) fn linear(rgb: [u8; 3]) -> [f32; 4] {
    let [r, g, b] = rgb.map(|c| {
        let c = c as f32 / 255.0;
        if c <= 0.04045 { c / 12.92 } else { ((c + 0.055) / 1.055).powf(2.4) }
    });
    [r, g, b, 1.0]
}

struct Targets {
    size: [u32; 2],
    msaa: wgpu::TextureView,
    resolve: wgpu::Texture,
    resolve_view: wgpu::TextureView,
    ui_view: wgpu::TextureView,
    depth: wgpu::TextureView,
    /// The same for the shader to read.
    depth_bind: wgpu::BindGroup,
}

/// The mesh of a flat map as the GPU has it.
struct FlatDraw {
    vertices: wgpu::Buffer,
    /// Of a whole block, then of half a block.
    indices: wgpu::Buffer,
    /// What each block is, see `FlatMesh`.
    halves: Vec<bool>,
}

fn flat_layout(attributes: &[wgpu::VertexAttribute]) -> wgpu::VertexBufferLayout<'_> {
    wgpu::VertexBufferLayout { array_stride: std::mem::size_of::<FlatVertex>() as u64, step_mode: wgpu::VertexStepMode::Vertex, attributes }
}

impl FlatDraw {
    fn draw(&self, pass: &mut wgpu::RenderPass) {
        pass.set_vertex_buffer(0, self.vertices.slice(..));
        pass.set_index_buffer(self.indices.slice(..), wgpu::IndexFormat::Uint16);
        let (whole, corners) = (6 * BLOCK * BLOCK, (BLOCK + 1) * (BLOCK + 1));
        for (k, half) in self.halves.iter().enumerate() {
            let of = if *half { whole..whole + 3 * BLOCK * BLOCK } else { 0..whole };
            pass.draw_indexed(of, (k as u32 * corners) as i32, 0..1);
        }
    }
}

/// How high clouds are drawn, by the planet's radius: 16 km on the Earth. Higher than real ones, or
/// their shadows couldn't be seen from orbit.
const CLOUD_HEIGHT: f64 = 0.0025;

/// How much of the clouds is there for an eye so high up, both by the planet's radius: all of it from
/// afar, none where they would only be in the way.
fn clouds_from(altitude: f64) -> f64 {
    let t = ((altitude - 0.12) / (0.38 - 0.12)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

pub struct PlanetRenderer {
    /// The globe's shape, depth only.
    tile_pipeline: wgpu::RenderPipeline,
    /// The colours of the globe and the maps.
    surfaces: HashMap<Version, wgpu::RenderPipeline>,
    shader: wgpu::ShaderModule,
    layout: wgpu::PipelineLayout,
    /// With the globe's depth.
    globe_layout: wgpu::PipelineLayout,
    depth_layout: wgpu::BindGroupLayout,
    /// Clouds over the globe, over the plain map, and over maps in other projections.
    cloud_pipelines: [wgpu::RenderPipeline; 3],
    flat: FlatDraw,
    bgl: wgpu::BindGroupLayout,
    globals: wgpu::Buffer,
    /// [`DrawnStyle`].
    by_hand: wgpu::Buffer,
    paper: Paper,
    sampler: wgpu::Sampler,
    albedo: wgpu::Texture,
    rivers: wgpu::Texture,
    coast: wgpu::Texture,
    climate: wgpu::Texture,
    zones: wgpu::Buffer,
    clouds: wgpu::Texture,
    cloud_drift: wgpu::Texture,
    look: LayerLook,
    overlays: [(wgpu::Texture, OverlayKind); OVERLAYS],
    /// How many of them are in use.
    overlaid: usize,
    heights: wgpu::Texture,
    /// How much the ground rises from texel to texel of `heights`, for the light on maps.
    rises: wgpu::Texture,
    /// Surface gradient per cube face (`Rg16Float`, 6 layers) for per-pixel lighting.
    gradient: wgpu::Texture,
    clamp_sampler: wgpu::Sampler,
    bind_group: wgpu::BindGroup,
    /// The streamed globe terrain.
    pub tiles: TileCache,
    /// Rivers as lines, for the near view.
    river_lines: RiverLines,
    fjords: RiverLines,
    close_ups: CloseUps,
    /// Their rivers.
    close_rivers: RiverLines,
    /// Towns and woods in 3D, on the globe only.
    pub scenery: SceneryRenderer,
    /// Split threshold (projected cell size, px) used by selection; geomorphing must use
    /// the same scale so a tile equals its parent exactly where the parent would be drawn.
    pub max_cell_px: f64,
    targets: Option<Targets>,
    /// What the picture shows, to draw only when something changes. `None`: draw in any case.
    drawn: Option<Drawn>,
    timer: Option<GpuTimer>,
}

impl PlanetRenderer {
    /// `tile_indices` / `tile_cells`: the shared tile index buffer and cells per tile edge
    /// (from rg-terrain). `tile_capacity`: max resident tiles.
    pub fn new(device: &wgpu::Device, queue: &wgpu::Queue, tile_indices: &[u32], tile_cells: u32, tile_capacity: usize) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("planet"),
            source: wgpu::ShaderSource::Wgsl(include_str!("planet.wgsl").into()),
        });
        let entry = |binding, sample_type, view_dimension| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Texture {
                sample_type,
                view_dimension,
                multisampled: false,
            },
            count: None,
        };
        let tex_entry = |binding, sample_type| entry(binding, sample_type, wgpu::TextureViewDimension::D2);
        let faces_entry = |binding| entry(binding, wgpu::TextureSampleType::Float { filterable: true }, wgpu::TextureViewDimension::D2Array);
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("planet"),
            entries: &[&[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                tex_entry(1, wgpu::TextureSampleType::Float { filterable: true }),
                wgpu::BindGroupLayoutEntry {
                    binding: 2,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
                tex_entry(3, wgpu::TextureSampleType::Float { filterable: false }),
                faces_entry(4),
                wgpu::BindGroupLayoutEntry {
                    binding: 5,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
                tex_entry(18, wgpu::TextureSampleType::Float { filterable: true }),
                tex_entry(6, wgpu::TextureSampleType::Float { filterable: true }),
                tex_entry(14, wgpu::TextureSampleType::Float { filterable: true }),
                tex_entry(15, wgpu::TextureSampleType::Float { filterable: true }),
                tex_entry(16, wgpu::TextureSampleType::Float { filterable: true }),
                faces_entry(11),
                faces_entry(17),
                faces_entry(20),
                faces_entry(12),
                wgpu::BindGroupLayoutEntry {
                    binding: 13,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                },
                wgpu::BindGroupLayoutEntry {
                    binding: 19,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                },
            ][..], &CloseUps::layout()[..]].concat(),
        });
        let globals = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("planet globals"),
            size: std::mem::size_of::<Globals>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let by_hand = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("map drawn by hand"),
            size: std::mem::size_of::<DrawnStyle>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("layer"),
            address_mode_u: wgpu::AddressMode::Repeat,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        // Cube-face textures are corner-aligned and end exactly at the face edge: clamp.
        let clamp_sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("cube faces"),
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("planet"),
            bind_group_layouts: &[Some(&bgl)],
            immediate_size: 0,
        });
        let vattrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32, 2 => Float32x3, 3 => Float32, 4 => Float32];
        let iattrs = wgpu::vertex_attr_array![5 => Float32x3, 6 => Float32, 7 => Float32, 8 => Float32];
        let tile_buffers = [
            Some(wgpu::VertexBufferLayout {
                array_stride: std::mem::size_of::<TileVertex>() as u64,
                step_mode: wgpu::VertexStepMode::Vertex,
                attributes: &vattrs,
            }),
            Some(wgpu::VertexBufferLayout {
                array_stride: std::mem::size_of::<TileInstance>() as u64,
                step_mode: wgpu::VertexStepMode::Instance,
                attributes: &iattrs,
            }),
        ];
        let depth_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("ground depth"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 5,
                visibility: wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Texture { sample_type: wgpu::TextureSampleType::Depth, view_dimension: wgpu::TextureViewDimension::D2, multisampled: true },
                count: None,
            }],
        });
        let globe_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("globe"),
            bind_group_layouts: &[Some(&bgl), Some(&depth_layout)],
            immediate_size: 0,
        });
        let tile_pipeline = make_pipeline(device, &shader, &layout, ["vs_tile", ""], &[], &tile_buffers, None);
        let attributes = wgpu::vertex_attr_array![0 => Float32x2, 1 => Float32x3];
        let mesh = [Some(flat_layout(&attributes))];
        let cloud_pipelines = [(["vs_sky", "fs_clouds"], &[][..]), (["vs_map", "fs_map_clouds"], &[][..]), (["vs_flat", "fs_flat_clouds"], &mesh[..])]
            .map(|(entries, buffers)| make_pipeline(device, &shader, &layout, entries, &[], buffers, Some(wgpu::BlendState::ALPHA_BLENDING)));
        let flat = FlatDraw {
            vertices: vertex_buffer(device, "flat map", 1),
            indices: device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("flat map blocks"),
                contents: bytemuck::cast_slice(&[block_indices(false), block_indices(true)].concat()),
                usage: wgpu::BufferUsages::INDEX,
            }),
            halves: Vec::new(),
        };

        let (albedo, heights) = Self::make_textures(device, 1, 1, 1, 1);
        let rises = Self::make_rise_texture(device, 1, 1);
        let gradient = Self::make_face_texture(device, "surface gradient", wgpu::TextureFormat::Rg16Float, 1);
        let rivers = Self::make_river_texture(device, 1, 1);
        let coast = Self::make_face_texture(device, "coast field", wgpu::TextureFormat::Rg8Unorm, 1);
        let climate = Self::make_climate_texture(device, 1, 1);
        let zones = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("climate zones"),
            size: std::mem::size_of::<Zones>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let clouds = Self::make_face_texture(device, "clouds", wgpu::TextureFormat::Rg8Unorm, 1);
        let cloud_drift = Self::make_face_texture(device, "drift of the clouds", wgpu::TextureFormat::Rg16Float, 1);
        let close_ups = CloseUps::new(device);
        let overlays = std::array::from_fn(|_| (Self::make_textures(device, 1, 1, 1, 1).0, OverlayKind::Land));
        let bind_group = Self::make_bind_group(device, &bgl, (&globals, &by_hand), &albedo, &sampler, (&heights, &rises), &gradient, &clamp_sampler, &rivers, &coast, (&climate, &zones), (&clouds, &cloud_drift), &overlays, &close_ups);
        let tiles = TileCache::new(device, tile_indices, tile_cells, tile_capacity);
        let river_lines = RiverLines::new(device, &bgl, SAMPLES, false);
        let fjords = RiverLines::new(device, &bgl, SAMPLES, true);
        let close_rivers = RiverLines::new(device, &bgl, SAMPLES, false);
        let scenery = SceneryRenderer::new(device, &bgl, SAMPLES);
        let mut r = Self {
            tile_pipeline,
            surfaces: HashMap::new(),
            shader,
            layout,
            globe_layout,
            depth_layout,
            cloud_pipelines,
            flat,
            bgl,
            globals,
            by_hand,
            paper: Paper::new(device, COLOR_FORMAT),
            sampler,
            albedo,
            rivers,
            coast,
            climate,
            zones,
            clouds,
            cloud_drift,
            look: LayerLook::Picture,
            overlays,
            overlaid: 0,
            heights,
            rises,
            gradient,
            clamp_sampler,
            bind_group,
            tiles,
            river_lines,
            fjords,
            close_ups,
            close_rivers,
            scenery,
            // The light is worked out per pixel, so the shape alone counts. (6 until 2026-12-28.)
            max_cell_px: 12.0,
            targets: None,
            drawn: None,
            timer: GpuTimer::new(device, queue),
        };
        r.set_layer(device, queue, &LayerImage { width: 1, height: 1, rgba: vec![40, 80, 120, 255] });
        r.set_coast(device, queue, &CoastImage { res: 1, field: [255, 0].repeat(6 * 4) });
        r.set_heights(device, queue, &HeightImage { width: 1, height: 1, metres: vec![0.0], snow_noise: vec![] });
        r.set_gradient(device, queue, &GradientImage { res: 1, data: vec![[0.0; 2]; 6 * 4] });
        r
    }

    fn make_surface(&self, device: &wgpu::Device, v: Version) -> wgpu::RenderPipeline {
        let on = |b: bool| if b { 1.0 } else { 0.0 };
        let constants = [("LOOK", v.look as f64), ("HAS_CLOSE_UPS", on(v.close_ups)), ("HAS_OVERLAYS", on(v.overlays)), ("XRAY", v.xray as u32 as f64)];
        let attributes = wgpu::vertex_attr_array![0 => Float32x2, 1 => Float32x3];
        let mesh = [Some(flat_layout(&attributes))];
        let (layout, entries, buffers) = match v.of {
            Surface::Globe => (&self.globe_layout, ["vs_sky", "fs_globe"], &[][..]),
            Surface::Map => (&self.layout, ["vs_map", "fs_map"], &[][..]),
            Surface::FlatMesh => (&self.layout, ["vs_flat", "fs_flat"], &mesh[..]),
        };
        make_pipeline(device, &self.shader, layout, entries, &constants, buffers, None)
    }

    /// One layer of `(res + 1)²` texels for each of the cube's faces.
    fn make_face_texture(device: &wgpu::Device, label: &str, format: wgpu::TextureFormat, res: u32) -> wgpu::Texture {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some(label),
            size: wgpu::Extent3d { width: res + 1, height: res + 1, depth_or_array_layers: 6 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        })
    }

    fn make_climate_texture(device: &wgpu::Device, width: u32, height: u32) -> wgpu::Texture {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some("climate"),
            size: wgpu::Extent3d { width, height, depth_or_array_layers: crate::year::LAYERS as u32 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba16Float,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        })
    }

    fn make_rise_texture(device: &wgpu::Device, width: u32, height: u32) -> wgpu::Texture {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some("rises"),
            size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rg16Float,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        })
    }

    fn make_river_texture(device: &wgpu::Device, w: u32, h: u32) -> wgpu::Texture {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some("river field"),
            size: wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::R8Unorm,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        })
    }

    fn make_textures(device: &wgpu::Device, aw: u32, ah: u32, hw: u32, hh: u32) -> (wgpu::Texture, wgpu::Texture) {
        let make = |label, w, h, format| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
                view_formats: &[],
            })
        };
        (
            make("layer albedo", aw, ah, wgpu::TextureFormat::Rgba8UnormSrgb),
            make("layer heights", hw, hh, wgpu::TextureFormat::Rg32Float),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn make_bind_group(
        device: &wgpu::Device,
        bgl: &wgpu::BindGroupLayout,
        (globals, by_hand): (&wgpu::Buffer, &wgpu::Buffer),
        albedo: &wgpu::Texture,
        sampler: &wgpu::Sampler,
        (heights, rises): (&wgpu::Texture, &wgpu::Texture),
        gradient: &wgpu::Texture,
        clamp_sampler: &wgpu::Sampler,
        rivers: &wgpu::Texture,
        coast: &wgpu::Texture,
        (climate, zones): (&wgpu::Texture, &wgpu::Buffer),
        (clouds, drift): (&wgpu::Texture, &wgpu::Texture),
        overlays: &[(wgpu::Texture, OverlayKind); OVERLAYS],
        close_ups: &CloseUps,
    ) -> wgpu::BindGroup {
        let close_views = close_ups.views();
        let over = overlays.each_ref().map(|(t, _)| t.create_view(&Default::default()));
        // All layers of a texture, such as the cube's faces.
        let faces = |t: &wgpu::Texture| t.create_view(&wgpu::TextureViewDescriptor { dimension: Some(wgpu::TextureViewDimension::D2Array), ..Default::default() });
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("planet"),
            layout: bgl,
            entries: &[&[
                wgpu::BindGroupEntry { binding: 0, resource: globals.as_entire_binding() },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: wgpu::BindingResource::TextureView(&albedo.create_view(&Default::default())),
                },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Sampler(sampler) },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: wgpu::BindingResource::TextureView(&heights.create_view(&Default::default())),
                },
                wgpu::BindGroupEntry { binding: 18, resource: wgpu::BindingResource::TextureView(&rises.create_view(&Default::default())) },
                wgpu::BindGroupEntry { binding: 4, resource: wgpu::BindingResource::TextureView(&faces(gradient)) },
                wgpu::BindGroupEntry { binding: 5, resource: wgpu::BindingResource::Sampler(clamp_sampler) },
                wgpu::BindGroupEntry {
                    binding: 6,
                    resource: wgpu::BindingResource::TextureView(&rivers.create_view(&Default::default())),
                },
                wgpu::BindGroupEntry {
                    binding: 11,
                    resource: wgpu::BindingResource::TextureView(&faces(coast)),
                },
                wgpu::BindGroupEntry { binding: 12, resource: wgpu::BindingResource::TextureView(&faces(climate)) },
                wgpu::BindGroupEntry { binding: 13, resource: zones.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 19, resource: by_hand.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 14, resource: wgpu::BindingResource::TextureView(&over[0]) },
                wgpu::BindGroupEntry { binding: 15, resource: wgpu::BindingResource::TextureView(&over[1]) },
                wgpu::BindGroupEntry { binding: 16, resource: wgpu::BindingResource::TextureView(&over[2]) },
                wgpu::BindGroupEntry { binding: 17, resource: wgpu::BindingResource::TextureView(&faces(clouds)) },
                wgpu::BindGroupEntry { binding: 20, resource: wgpu::BindingResource::TextureView(&faces(drift)) },
            ][..], &close_ups.entries(&close_views)[..]].concat(),
        })
    }

    fn rebind(&mut self, device: &wgpu::Device) {
        self.bind_group = Self::make_bind_group(
            device,
            &self.bgl,
            (&self.globals, &self.by_hand),
            &self.albedo,
            &self.sampler,
            (&self.heights, &self.rises),
            &self.gradient,
            &self.clamp_sampler,
            &self.rivers,
            &self.coast,
            (&self.climate, &self.zones),
            (&self.clouds, &self.cloud_drift),
            &self.overlays,
            &self.close_ups,
        );
    }

    /// Replace the coast field. `[255, 0]` everywhere makes everything land.
    pub fn set_coast(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &CoastImage) {
        self.redraw();
        let n = img.res + 1;
        assert_eq!(img.field.len(), (2 * 6 * n * n) as usize);
        if self.coast.width() != n {
            self.coast = Self::make_face_texture(device, "coast field", wgpu::TextureFormat::Rg8Unorm, img.res);
            self.rebind(device);
        }
        write_faces(queue, &self.coast, n, 2, &img.field);
    }

    /// Replace the clouds. How much of them is shown is up to [`RenderStyle::clouds`].
    pub fn set_clouds(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &CloudImage) {
        self.redraw();
        let n = img.res + 1;
        assert_eq!(img.data.len(), (2 * 6 * n * n) as usize);
        if self.clouds.width() != n {
            self.clouds = Self::make_face_texture(device, "clouds", wgpu::TextureFormat::Rg8Unorm, img.res);
            self.rebind(device);
        }
        write_faces(queue, &self.clouds, n, 2, &img.data);
        let n = img.drift_res + 1;
        assert_eq!(img.drift.len(), (6 * n * n) as usize);
        if self.cloud_drift.width() != n {
            self.cloud_drift = Self::make_face_texture(device, "drift of the clouds", wgpu::TextureFormat::Rg16Float, img.drift_res);
            self.rebind(device);
        }
        let halves: Vec<[u16; 2]> = img.drift.iter().map(|v| v.map(|x| half::f16::from_f32(x).to_bits())).collect();
        write_faces(queue, &self.cloud_drift, n, 4, bytemuck::cast_slice(&halves));
    }

    /// Replace the river distance field (a 1×1 image of 255 switches rivers off).
    pub fn set_rivers(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &RiverImage) {
        self.redraw();
        assert_eq!(img.field.len(), (img.width * img.height) as usize);
        if self.rivers.width() != img.width || self.rivers.height() != img.height {
            self.rivers = Self::make_river_texture(device, img.width, img.height);
            self.rebind(device);
        }
        write_texture(queue, &self.rivers, img.width, img.height, 1, &img.field);
    }

    /// Replace the fjords: lines as in [`Self::set_river_lines`], whose points have `water`.
    pub fn set_fjords(&mut self, device: &wgpu::Device, lines: &[Vec<RiverPoint>], radius_m: f64) {
        self.redraw();
        self.fjords.set(device, lines, radius_m);
    }

    /// Replace the river lines (see `rivers.rs`): one list of points per line, whose first and
    /// last points only give the direction there. They show only over a river field
    /// (`set_rivers`), which they take over from when zooming in. Empty = field only.
    pub fn set_river_lines(&mut self, device: &wgpu::Device, lines: &[Vec<RiverPoint>], radius_m: f64) {
        self.redraw();
        self.river_lines.set(device, lines, radius_m);
    }

    /// Replace the close-ups and their rivers (lines as in [`Self::set_river_lines`], whose points
    /// have `close`). Their colours follow with [`Self::set_close_up_colours`]. `planet_cell_m`: how far apart the planet's own heights are.
    pub fn set_close_ups(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, images: &[CloseUpImage], rivers: &[Vec<RiverPoint>], radius_m: f64, planet_cell_m: f64) {
        self.redraw();
        self.close_ups.set(device, queue, images, planet_cell_m);
        self.close_rivers.set(device, rivers, radius_m);
        self.rebind(device);
    }

    /// How much close-up `k` shows, 0..1, for one that comes in softly. [`Self::set_close_ups`] shows all.
    pub fn fade_close_up(&mut self, queue: &wgpu::Queue, k: usize, share: f32) {
        self.redraw();
        self.close_ups.fade(queue, k, share);
    }

    /// The layer's colours for close-up `k`.
    pub fn set_close_up_colours(&mut self, queue: &wgpu::Queue, k: usize, colours: &CloseUpColours) {
        self.redraw();
        self.close_ups.set_colours(queue, k, colours);
    }

    /// Replace the climate, for [`LayerLook::ClimateZones`].
    pub fn set_climate(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &ClimateImage) {
        self.redraw();
        assert_eq!(img.data.len(), 7 * (img.width * img.height) as usize);
        let years = crate::year::years(img);
        if self.climate.width() != years.width || self.climate.height() != years.height {
            self.climate = Self::make_climate_texture(device, years.width, years.height);
            self.rebind(device);
        }
        write_layers(queue, &self.climate, [years.width, years.height, crate::year::LAYERS as u32], 8, bytemuck::cast_slice(&years.data));
        let [lapse, rain, wet] = img.rule;
        let zones = Zones { rule: [lapse, rain, wet, 0.0], colours: img.colours.map(linear), ground: img.ground.map(|rgb| [rgb[0], rgb[1], rgb[2], 255].map(|c| c as f32 / 255.0)) };
        queue.write_buffer(&self.zones, 0, bytemuck::bytes_of(&zones));
    }

    /// How the layer set with [`Self::set_layer`] is to be drawn.
    pub fn set_look(&mut self, look: LayerLook) {
        self.redraw();
        self.look = look;
    }

    /// The layers over the first one, from the bottom up; at most [`OVERLAYS`]. Each keeps its own
    /// size. They stay when the first layer changes.
    pub fn set_overlays(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, overlays: &[Overlay]) {
        self.redraw();
        assert!(overlays.len() <= OVERLAYS, "at most {OVERLAYS} overlays");
        let mut resized = false;
        for (k, slot) in self.overlays.iter_mut().enumerate() {
            // One that is no longer there gives its memory back.
            let (w, h) = overlays.get(k).map_or((1, 1), |o| (o.image.width, o.image.height));
            if slot.0.width() != w || slot.0.height() != h {
                slot.0 = Self::make_textures(device, w, h, 1, 1).0;
                resized = true;
            }
            if let Some(o) = overlays.get(k) {
                assert_eq!(o.image.rgba.len(), (w * h * 4) as usize);
                write_texture(queue, &slot.0, w, h, 4, &o.image.rgba);
                slot.1 = o.kind;
            }
        }
        self.overlaid = overlays.len();
        if resized {
            self.rebind(device);
        }
    }

    /// Replace the layer (albedo) texture.
    pub fn set_layer(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &LayerImage) {
        self.redraw();
        assert_eq!(img.rgba.len(), (img.width * img.height * 4) as usize);
        if self.albedo.width() != img.width || self.albedo.height() != img.height {
            self.albedo = Self::make_textures(device, img.width, img.height, 1, 1).0;
            self.rebind(device);
        }
        write_texture(queue, &self.albedo, img.width, img.height, 4, &img.rgba);
    }

    /// Replace the height texture used for 2D hillshade and for what depends on the climate.
    pub fn set_heights(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &HeightImage) {
        self.redraw();
        assert_eq!(img.metres.len(), (img.width * img.height) as usize);
        if self.heights.width() != img.width || self.heights.height() != img.height {
            self.heights = Self::make_textures(device, 1, 1, img.width, img.height).1;
            self.rises = Self::make_rise_texture(device, img.width, img.height);
            self.rebind(device);
        }
        let noise = img.snow_noise.iter().copied().chain(std::iter::repeat(0.0));
        let both: Vec<[f32; 2]> = img.metres.iter().zip(noise).map(|(&m, n)| [m, n]).collect();
        write_texture(queue, &self.heights, img.width, img.height, 8, bytemuck::cast_slice(&both));
        write_texture(queue, &self.rises, img.width, img.height, 4, bytemuck::cast_slice(&rises(img)));
    }

    /// Replace the surface-gradient texture (per-pixel lighting on the globe). Stored as
    /// half floats: ~3 significant digits, plenty for slopes.
    pub fn set_gradient(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, img: &GradientImage) {
        self.redraw();
        let n = img.res + 1;
        assert_eq!(img.data.len(), (6 * n * n) as usize);
        if self.gradient.width() != n {
            self.gradient = Self::make_face_texture(device, "surface gradient", wgpu::TextureFormat::Rg16Float, img.res);
            self.rebind(device);
        }
        let halves: Vec<u16> =
            img.data.iter().flat_map(|g| g.map(|x| half::f16::from_f32(x).to_bits())).collect();
        write_faces(queue, &self.gradient, n, 4, bytemuck::cast_slice(&halves));
    }

    /// Draw the next picture even if nothing has changed.
    pub fn redraw(&mut self) {
        self.drawn = None;
    }

    /// What the graphics card took for a frame a moment ago. `None`: it doesn't say.
    pub fn frame_time(&mut self) -> Option<FrameTime> {
        self.timer.as_mut().map(|t| t.last())
    }

    /// Of the picture, in pixels.
    pub fn size(&self) -> Option<[u32; 2]> {
        self.targets.as_ref().map(|t| t.size)
    }

    /// Ensure the offscreen targets match `size`. Returns true if they were recreated, in
    /// which case the caller must re-register `output_view()` with its UI.
    pub fn resize(&mut self, device: &wgpu::Device, size: [u32; 2]) -> bool {
        let size = [size[0].max(1), size[1].max(1)];
        if self.targets.as_ref().is_some_and(|t| t.size == size) {
            return false;
        }
        self.redraw();
        let extent = wgpu::Extent3d { width: size[0], height: size[1], depth_or_array_layers: 1 };
        let make = |label, format, samples, usage, view_formats| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: extent,
                mip_level_count: 1,
                sample_count: samples,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage,
                view_formats,
            })
        };
        let msaa = make("planet msaa", COLOR_FORMAT, SAMPLES, wgpu::TextureUsages::RENDER_ATTACHMENT, &[]);
        let resolve = make(
            "planet output",
            COLOR_FORMAT,
            1,
            wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_SRC,
            &[UI_FORMAT],
        );
        let depth = make("planet depth", DEPTH_FORMAT, SAMPLES, wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING, &[]);
        let depth = depth.create_view(&Default::default());
        let depth_bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("ground depth"),
            layout: &self.depth_layout,
            entries: &[wgpu::BindGroupEntry { binding: 5, resource: wgpu::BindingResource::TextureView(&depth) }],
        });
        self.targets = Some(Targets {
            size,
            msaa: msaa.create_view(&Default::default()),
            resolve_view: resolve.create_view(&Default::default()),
            ui_view: resolve.create_view(&wgpu::TextureViewDescriptor { format: Some(UI_FORMAT), ..Default::default() }),
            resolve,
            depth,
            depth_bind,
        });
        true
    }

    /// Read the last rendered frame back from the GPU: (width, height, RGBA8 sRGB rows).
    /// Blocks until the GPU is done, so it's for screenshots, not per frame. The app's own
    /// screenshot works without macOS screen-recording permission (s03).
    pub fn read_output(&self, device: &wgpu::Device, queue: &wgpu::Queue) -> Option<(u32, u32, Vec<u8>)> {
        let t = self.targets.as_ref()?;
        let [w, h] = t.size;
        // Rows in a texture-to-buffer copy must be padded to 256 bytes.
        let row = w * 4;
        let padded = row.div_ceil(wgpu::COPY_BYTES_PER_ROW_ALIGNMENT) * wgpu::COPY_BYTES_PER_ROW_ALIGNMENT;
        let buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("screenshot"),
            size: (padded * h) as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("screenshot") });
        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &t.resolve,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &buf,
                layout: wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(padded), rows_per_image: Some(h) },
            },
            wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
        );
        queue.submit([enc.finish()]);
        buf.map_async(wgpu::MapMode::Read, .., |_| {});
        device.poll(wgpu::PollType::Wait { submission_index: None, timeout: None }).ok()?;
        let data = buf.get_mapped_range(..).ok()?;
        let mut out = Vec::with_capacity((row * h) as usize);
        for y in 0..h as usize {
            let start = y * padded as usize;
            out.extend_from_slice(&data[start..start + row as usize]);
        }
        drop(data);
        buf.unmap();
        Some((w, h, out))
    }

    pub fn output_view(&self) -> Option<&wgpu::TextureView> {
        self.targets.as_ref().map(|t| &t.ui_view)
    }

    /// Draw one frame into the offscreen target. Call `resize` first, and for the globe,
    /// `tiles.select(..)` first (it decides what gets drawn).
    #[allow(clippy::too_many_arguments)]
    pub fn render(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        mode: ViewMode,
        cam: &EarthCamera,
        clearance_m: f64,
        exaggeration: f64,
        map: impl Into<FlatMap>,
        style: &RenderStyle,
    ) {
        let Some(t) = &self.targets else { return };
        let map: FlatMap = map.into();
        let aspect = t.size[0] as f64 / t.size[1] as f64;
        let eye = cam.eye();
        let s = style.sun_dir.normalize();
        let w = match mode {
            ViewMode::Globe => exaggeration as f32,
            ViewMode::Map => style.map_exaggeration,
        };
        // Rivers: the distance field from afar, lines up close, judged at the view centre.
        let field_rows = self.rivers.height();
        let grid = map.plain();
        // Radians of ground from left to right: at the equator of the plain grid, else in the middle.
        let on = map.on(aspect);
        let map_across = grid.map_or_else(|| map.width_rad() / map.scale_at(on.middle()), |g| g.width_rad);
        let lines_as = match (mode, &grid) {
            (ViewMode::Globe, _) => LineMode::Globe,
            (ViewMode::Map, Some(g)) => LineMode::Grid(*g),
            (ViewMode::Map, None) => LineMode::Flat { map: &map, size: t.size, m_per_px: map_across * style.radius_m / t.size[0] as f64 },
        };
        let texel_m = std::f64::consts::PI * style.radius_m / field_rows as f64;
        let m_per_px = match mode {
            ViewMode::Globe => cam.metres_per_px(t.size[1] as f64),
            ViewMode::Map => map_across * style.radius_m / t.size[0] as f64,
        };
        let texels_per_px = m_per_px / texel_m;
        // (A 1×1 field means this layer shows no rivers.)
        let has_lines = style.river_lines && field_rows > 1 && !self.river_lines.is_empty();
        let (field_on, lines_on) = if has_lines { handover(texels_per_px) } else { (1.0, 0.0) };
        let view = LineView { mode: lines_as, eye, view_proj: cam.view_proj_f64(aspect, clearance_m), exaggeration, aspect, px_per_rad: t.size[1] as f64 / (2.0 * (0.5 * cam.fov_y).tan()), m_per_px };
        let none = [0.0; 4];
        let beside = linear(style.background);
        let (look, area_sea, area_lake) = match &self.look {
            LayerLook::Picture => (0, none, none),
            LayerLook::Areas { sea, lake } => (1, linear(*sea), linear(*lake)),
            LayerLook::ClimateZones => (2, none, none),
            LayerLook::Satellite { lake } => (3, none, linear(*lake)),
            LayerLook::Drawn(_) => (4, none, none),
        };
        let mut over_strength = [0.0; 4];
        let mut over_kind = [0.0; 4];
        for (k, (_, kind)) in self.overlays[..self.overlaid].iter().enumerate() {
            over_strength[k] = style.overlays[k].clamp(0.0, 1.0);
            over_kind[k] = match kind {
                OverlayKind::Land => 0.0,
                OverlayKind::Areas => 1.0,
                OverlayKind::LandAndWater => 2.0,
            };
        }
        // A map counts as seen from where the globe would show as much from top to bottom.
        let from = match mode {
            ViewMode::Globe => eye.length() / style.radius_m - 1.0,
            ViewMode::Map => map_across / aspect / (2.0 * (0.5 * cam.fov_y).tan()),
        };
        let cloudy = if style.xray == Xray::Off { style.clouds.clamp(0.0, 1.0) * clouds_from(from) as f32 } else { 0.0 };
        // With an x-ray the globe is a globe again.
        let by_hand = match &self.look {
            LayerLook::Drawn(l) if style.xray == Xray::Off => Some(DrawnStyle::new(l, style.px_per_point)),
            _ => None,
        };
        let g = Globals {
            clouds: [cloudy, (CLOUD_HEIGHT * style.radius_m) as f32, if by_hand.is_some() { 1.0 } else { 0.0 }, style.drift.filter(|_| cloudy > 0.0).map_or(0.0, |t| 1.0 + t.rem_euclid(1.0))],
            look: [style.night, beside[0], beside[1], beside[2]],
            area_sea,
            area_lake,
            over_strength,
            over_kind,
            view_proj: cam.view_proj(aspect, clearance_m).to_cols_array_2d(),
            sun_dir: [s.x as f32, s.y as f32, s.z as f32, style.sea_floor],
            eye: [eye.x as f32, eye.y as f32, eye.z as f32, if style.photo && look == 3 && style.xray == Xray::Off { 1.0 } else { 0.0 }],
            params: [style.relief_shading, if style.ocean_specular { 1.0 } else { 0.0 }, style.radius_m as f32, w],
            map: grid.map_or([0.0, 0.0, map_across as f32, aspect as f32], |g| [g.center_lon as f32, g.center_lat as f32, g.width_rad as f32, aspect as f32]),
            lod: [
                (t.size[1] as f64 / (2.0 * (0.5 * cam.fov_y).tan())) as f32,
                (self.max_cell_px * 0.5) as f32,
                (self.max_cell_px * 0.35) as f32,
                if style.graticule { crate::graticule::step_deg(mode, cam, &map, t.size) as f32 } else { 0.0 },
            ],
            river: {
                let lin = |c: u8| (c as f32 / 255.0).powf(2.2);
                [lin(style.river_rgb[0]), lin(style.river_rgb[1]), lin(style.river_rgb[2]), t.size[0] as f32]
            },
            river_lod: [field_on as f32, lines_on as f32, texel_m as f32, texels_per_px as f32],
        };
        let version = Version {
            of: match mode {
                ViewMode::Globe => Surface::Globe,
                ViewMode::Map if grid.is_some() => Surface::Map,
                ViewMode::Map => Surface::FlatMesh,
            },
            look,
            close_ups: !self.close_ups.is_empty(),
            overlays: over_strength.iter().any(|s| *s > 0.0),
            xray: style.xray,
        };
        let tiles = if mode == ViewMode::Globe { self.tiles.chosen() } else { Vec::new() };
        let drawn = Drawn { globals: g, by_hand, version, map: map.clone(), tiles };
        if self.drawn.as_ref() == Some(&drawn) && (mode == ViewMode::Map || !self.tiles.changed() && !self.scenery.changed) {
            return;
        }
        self.drawn = Some(drawn);
        self.scenery.changed = false;
        queue.write_buffer(&self.globals, 0, bytemuck::bytes_of(&g));
        if let Some(style_of) = &by_hand {
            queue.write_buffer(&self.by_hand, 0, bytemuck::bytes_of(style_of));
            self.paper.prepare(device, t.size, COLOR_FORMAT, &self.by_hand, style_of.coarser());
        } else {
            self.paper.forget();
        }
        if lines_on > 0.0 {
            self.river_lines.prepare(device, queue, &view);
        }
        self.fjords.prepare(device, queue, &view);
        if field_rows > 1 {
            self.close_rivers.prepare(device, queue, &view);
        }
        // Not on maps drawn by hand, whose alpha means something else, nor under an x-ray.
        let has_scenery = mode == ViewMode::Globe && by_hand.is_none() && style.xray == Xray::Off && self.scenery.prepare(device, queue, &view, s);
        if mode == ViewMode::Map && grid.is_none() {
            let mesh = crate::flat_map::mesh(&on, t.size[0] as f64);
            let bytes: &[u8] = bytemuck::cast_slice(&mesh.vertices);
            if self.flat.vertices.size() < bytes.len() as u64 {
                self.flat.vertices = vertex_buffer(device, "flat map", bytes.len() + bytes.len() / 2);
            }
            queue.write_buffer(&self.flat.vertices, 0, bytes);
            self.flat.halves = mesh.halves;
        }
        if !self.surfaces.contains_key(&version) {
            let pipeline = self.make_surface(device, version);
            self.surfaces.insert(version, pipeline);
        }

        // Beside the map; behind the globe the sky is drawn over it.
        let clear = wgpu::Color { r: beside[0] as f64, g: beside[1] as f64, b: beside[2] as f64, a: if by_hand.is_some() { 0.0 } else { 1.0 } };
        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("planet") });
        let t = self.targets.as_ref().unwrap();
        let size = t.size;
        let slot = self.timer.as_mut().and_then(|t| {
            t.last(); // frees slots
            t.begin([mode == ViewMode::Globe, true], size)
        });
        let timed = |pass, begins, ends| slot.and_then(|_| self.timer.as_ref().map(|t| t.of_pass(pass, begins, ends)));
        // The map lies flat: nothing hides anything.
        if mode == ViewMode::Globe {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("shape of the globe"),
                color_attachments: &[],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &t.depth,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Store }),
                    stencil_ops: None,
                }),
                timestamp_writes: timed(0, true, true),
                occlusion_query_set: None,
                multiview_mask: None,
            });
            pass.set_bind_group(0, &self.bind_group, &[]);
            pass.set_pipeline(&self.tile_pipeline);
            self.tiles.draw(device, queue, &mut pass);
        }
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("planet"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &t.msaa,
                    depth_slice: None,
                    resolve_target: (!has_scenery).then(|| self.paper.flat().unwrap_or(&t.resolve_view)),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(clear),
                        store: if has_scenery { wgpu::StoreOp::Store } else { wgpu::StoreOp::Discard },
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &t.depth,
                    // Only read on the globe, by the shader too.
                    depth_ops: match mode {
                        ViewMode::Globe => None,
                        ViewMode::Map => Some(wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Discard }),
                    },
                    stencil_ops: None,
                }),
                timestamp_writes: timed(1, true, by_hand.is_none() && !has_scenery),
                occlusion_query_set: None,
                multiview_mask: None,
            });
            pass.set_blend_constant(wgpu::Color { a: if by_hand.is_some() { crate::paper::WATER } else { 1.0 }, ..wgpu::Color::BLACK });
            pass.set_bind_group(0, &self.bind_group, &[]);
            pass.set_pipeline(&self.surfaces[&version]);
            match version.of {
                Surface::Globe => {
                    pass.set_bind_group(1, &t.depth_bind, &[]);
                    pass.draw(0..3, 0..1);
                }
                Surface::Map => pass.draw(0..3, 0..1),
                Surface::FlatMesh => self.flat.draw(&mut pass),
            }
            if lines_on > 0.0 {
                self.river_lines.draw(&mut pass);
            }
            if field_rows > 1 {
                self.close_rivers.draw(&mut pass);
            }
            // Over the rivers that run where the water is now.
            self.fjords.draw(&mut pass);
            if cloudy > 0.0 {
                match version.of {
                    Surface::Globe | Surface::Map => {
                        pass.set_pipeline(&self.cloud_pipelines[(version.of == Surface::Map) as usize]);
                        pass.draw(0..3, 0..1);
                    }
                    Surface::FlatMesh => {
                        pass.set_pipeline(&self.cloud_pipelines[2]);
                        self.flat.draw(&mut pass);
                    }
                }
            }
        }
        // A pass of its own: it goes on with the depth that the shader of the globe has just read.
        if has_scenery {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("scenery"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &t.msaa,
                    depth_slice: None,
                    resolve_target: Some(&t.resolve_view),
                    ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Discard },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &t.depth,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Discard }),
                    stencil_ops: None,
                }),
                timestamp_writes: timed(1, false, true),
                occlusion_query_set: None,
                multiview_mask: None,
            });
            pass.set_bind_group(0, &self.bind_group, &[]);
            self.scenery.draw(&mut pass);
        }
        self.paper.draw(&mut enc, &t.resolve_view, timed(1, false, true));
        if let (Some(slot), Some(timer)) = (slot, &self.timer) {
            timer.collect(&mut enc, slot);
        }
        queue.submit([enc.finish()]);
        if let (Some(slot), Some(timer)) = (slot, &self.timer) {
            timer.ask(slot);
        }
    }
}

/// How much the ground rises from texel to texel, eastwards and northwards, as half floats.
fn rises(img: &HeightImage) -> Vec<[u16; 2]> {
    let (w, h) = (img.width as usize, img.height as usize);
    let half = |a: f32, b: f32| half::f16::from_f32(0.5 * (a - b)).to_bits();
    let mut out = Vec::with_capacity(w * h);
    for y in 0..h {
        let row = |y: usize| &img.metres[y * w..][..w];
        let (north, here, south) = (row(y.saturating_sub(1)), row(y), row((y + 1).min(h - 1)));
        out.extend((0..w).map(|x| [half(here[(x + 1) % w], here[(x + w - 1) % w]), half(north[x], south[x])]));
    }
    out
}

/// `entries`: the vertex shader, and the fragment shader. Without one only the shape is drawn, into the depth
/// buffer; with one, over everything that is there.
fn make_pipeline(
    device: &wgpu::Device,
    shader: &wgpu::ShaderModule,
    layout: &wgpu::PipelineLayout,
    [vertex, fragment]: [&str; 2],
    constants: &[(&str, f64)],
    buffers: &[Option<wgpu::VertexBufferLayout>],
    blend: Option<wgpu::BlendState>,
) -> wgpu::RenderPipeline {
    let shape = fragment.is_empty();
    let targets = [Some(wgpu::ColorTargetState { format: COLOR_FORMAT, blend, write_mask: wgpu::ColorWrites::ALL })];
    let compilation_options = wgpu::PipelineCompilationOptions { constants, ..Default::default() };
    device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
        label: Some(if shape { vertex } else { fragment }),
        layout: Some(layout),
        vertex: wgpu::VertexState { module: shader, entry_point: Some(vertex), compilation_options: compilation_options.clone(), buffers },
        primitive: wgpu::PrimitiveState { cull_mode: shape.then_some(wgpu::Face::Back), ..Default::default() },
        depth_stencil: Some(wgpu::DepthStencilState {
            format: DEPTH_FORMAT,
            depth_write_enabled: Some(shape),
            // Reversed Z: nearer = larger depth.
            depth_compare: Some(if shape { wgpu::CompareFunction::Greater } else { wgpu::CompareFunction::Always }),
            stencil: Default::default(),
            bias: Default::default(),
        }),
        multisample: wgpu::MultisampleState { count: SAMPLES, ..Default::default() },
        fragment: (!shape).then_some(wgpu::FragmentState { module: shader, entry_point: Some(fragment), compilation_options, targets: &targets }),
        multiview_mask: None,
        cache: None,
    })
}

fn write_texture(queue: &wgpu::Queue, tex: &wgpu::Texture, w: u32, h: u32, bpp: u32, data: &[u8]) {
    write_layers(queue, tex, [w, h, 1], bpp, data);
}

fn write_faces(queue: &wgpu::Queue, tex: &wgpu::Texture, n: u32, bpp: u32, data: &[u8]) {
    write_layers(queue, tex, [n, n, 6], bpp, data);
}

fn write_layers(queue: &wgpu::Queue, tex: &wgpu::Texture, [w, h, layers]: [u32; 3], bpp: u32, data: &[u8]) {
    queue.write_texture(
        wgpu::TexelCopyTextureInfo { texture: tex, mip_level: 0, origin: wgpu::Origin3d::ZERO, aspect: wgpu::TextureAspect::All },
        data,
        wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(w * bpp), rows_per_image: Some(h) },
        wgpu::Extent3d { width: w, height: h, depth_or_array_layers: layers },
    );
}
