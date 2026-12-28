//! Maps drawn by hand, as they are looked at: what `LayerLook::Drawn` looks like, and the last step
//! that puts coasts, water lines and paper on the picture (`paper.wgsl`).

use crate::planet::linear;
use bytemuck::{Pod, Zeroable};

/// sRGB.
type Rgb = [u8; 3];

/// How many colours for heights, and for depths.
pub const TINTS: usize = 12;

/// A map drawn by hand. Widths are in points of the screen ([`crate::RenderStyle::px_per_point`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DrawnLook {
    pub paper: Rgb,
    /// Spots, fibres and darker edges, 0 = clean.
    pub age: f32,
    /// Where there are no `heights`.
    pub land: Rgb,
    /// Colours from this height upward, m, from low to high; at most [`TINTS`].
    pub heights: Vec<(f32, Rgb)>,
    pub sea: Rgb,
    /// The same downward, from shallow to deep.
    pub depths: Vec<(f32, Rgb)>,
    pub lake: Rgb,
    /// How much the ground is exaggerated for the light, whose strength is [`crate::RenderStyle::relief_shading`].
    pub relief: f32,
    pub coast: (Rgb, f32),
    /// Lines in the water along the coast: how many, how far apart.
    pub ripples: (usize, f32, Rgb),
    /// A soft band along the coast, and how strong it is.
    pub shore: Option<(Rgb, f32)>,
    /// Latitudes and longitudes.
    pub grid: Rgb,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, PartialEq)]
pub(crate) struct DrawnStyle {
    paper: [f32; 4],
    land: [f32; 4],
    sea: [f32; 4],
    lake: [f32; 4],
    coast: [f32; 4],
    ripple: [f32; 4],
    shore: [f32; 4],
    grid: [f32; 4],
    size: [f32; 4],
    relief: [f32; 4],
    heights: [[f32; 4]; TINTS],
    depths: [[f32; 4]; TINTS],
}

/// How wide the band along the shore is, points.
const SHORE: f32 = 11.0;

impl DrawnStyle {
    pub fn new(l: &DrawnLook, px_per_point: f32) -> Self {
        let with = |rgb: Rgb, w: f32| {
            let [r, g, b, _] = linear(rgb);
            [r, g, b, w]
        };
        // What isn't used begins where no ground is.
        let tints = |of: &[(f32, Rgb)], never: f32| std::array::from_fn(|k| of.get(k).map_or([0.0, 0.0, 0.0, never], |t| with(t.1, t.0)));
        let (n, step, ripple) = l.ripples;
        let (shore, strength) = l.shore.unwrap_or_default();
        Self {
            paper: with(l.paper, l.age),
            land: linear(l.land),
            sea: linear(l.sea),
            lake: linear(l.lake),
            coast: with(l.coast.0, l.coast.1 * px_per_point),
            ripple: with(ripple, n as f32),
            shore: with(shore, strength),
            grid: linear(l.grid),
            size: [step * px_per_point, SHORE * px_per_point, px_per_point, l.coarser(px_per_point) as f32],
            relief: [0.0, l.relief, 0.0, 0.0],
            heights: tints(&l.heights, 1e9),
            depths: tints(&l.depths, -1e9),
        }
    }
}

impl DrawnStyle {
    /// See [`DrawnLook::coarser`].
    pub(crate) fn coarser(&self) -> u32 {
        self.size[3] as u32
    }
}

impl DrawnLook {
    /// Distances to the coast are worked out on larger pixels, this many of the screen's wide: so
    /// that the furthest ripple is at most 14 of them away.
    pub(crate) fn coarser(&self, px_per_point: f32) -> u32 {
        let furthest = SHORE.max((self.ripples.0 as f32 + 0.7) * self.ripples.1) * px_per_point;
        ((furthest / 14.0).ceil() as u32).clamp(1, 6)
    }
}

struct Sheets {
    size: [u32; 2],
    coarser: u32,
    /// The picture in flat colours.
    flat: wgpu::TextureView,
    land: wgpu::TextureView,
    along: wgpu::TextureView,
    far: wgpu::TextureView,
    binds: [wgpu::BindGroup; 4],
}

/// The land's share is in the alpha; water has this much ([`crate::planet`], `WATER` in the shaders).
pub(crate) const WATER: f64 = 0.3;

pub(crate) struct Paper {
    layout: wgpu::BindGroupLayout,
    pipelines: [wgpu::RenderPipeline; 4],
    sampler: wgpu::Sampler,
    sheets: Option<Sheets>,
}

impl Paper {
    pub fn new(device: &wgpu::Device, color: wgpu::TextureFormat) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("paper"), source: wgpu::ShaderSource::Wgsl(include_str!("paper.wgsl").into()) });
        let entry = |binding, ty| wgpu::BindGroupLayoutEntry { binding, visibility: wgpu::ShaderStages::FRAGMENT, ty, count: None };
        let texture = wgpu::BindingType::Texture { sample_type: wgpu::TextureSampleType::Float { filterable: true }, view_dimension: wgpu::TextureViewDimension::D2, multisampled: false };
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("paper"),
            entries: &[
                entry(0, wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None }),
                entry(1, texture),
                entry(2, wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering)),
                entry(3, texture),
            ],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("paper"), bind_group_layouts: &[Some(&layout)], immediate_size: 0 });
        let pipelines = [("fs_shrink", LAND_FORMAT), ("fs_along", LAND_FORMAT), ("fs_down", FAR_FORMAT), ("fs_paper", color)].map(|(entry, format)| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(entry),
                layout: Some(&pipeline_layout),
                vertex: wgpu::VertexState { module: &shader, entry_point: Some("vs_all"), compilation_options: Default::default(), buffers: &[] },
                primitive: Default::default(),
                depth_stencil: None,
                multisample: Default::default(),
                fragment: Some(wgpu::FragmentState { module: &shader, entry_point: Some(entry), compilation_options: Default::default(), targets: &[Some(format.into())] }),
                multiview_mask: None,
                cache: None,
            })
        });
        let sampler = device.create_sampler(&wgpu::SamplerDescriptor { label: Some("paper"), mag_filter: wgpu::FilterMode::Linear, min_filter: wgpu::FilterMode::Linear, ..Default::default() });
        Self { layout, pipelines, sampler, sheets: None }
    }

    /// Where the flat picture goes: as large as the finished one.
    pub fn prepare(&mut self, device: &wgpu::Device, size: [u32; 2], color: wgpu::TextureFormat, style: &wgpu::Buffer, coarser: u32) {
        if self.sheets.as_ref().is_some_and(|s| s.size == size && s.coarser == coarser) {
            return;
        }
        let make = |label, [width, height]: [u32; 2], format| {
            let texture = device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            });
            texture.create_view(&Default::default())
        };
        let small = size.map(|n| n.div_ceil(coarser));
        let (flat, land) = (make("flat map picture", size, color), make("land", small, LAND_FORMAT));
        let (along, far) = (make("land along the rows", small, LAND_FORMAT), make("way to the land", small, FAR_FORMAT));
        let bind = |second: &wgpu::TextureView| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("paper"),
                layout: &self.layout,
                entries: &[
                    wgpu::BindGroupEntry { binding: 0, resource: style.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&flat) },
                    wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Sampler(&self.sampler) },
                    wgpu::BindGroupEntry { binding: 3, resource: wgpu::BindingResource::TextureView(second) },
                ],
            })
        };
        // The first one doesn't read what it is given; it must not be what it writes.
        let binds = [bind(&far), bind(&land), bind(&along), bind(&far)];
        self.sheets = Some(Sheets { size, coarser, flat, land, along, far, binds });
    }

    pub fn flat(&self) -> Option<&wgpu::TextureView> {
        self.sheets.as_ref().map(|s| &s.flat)
    }

    /// From the flat picture to the finished one.
    pub fn draw(&self, enc: &mut wgpu::CommandEncoder, out: &wgpu::TextureView, mut timed: Option<wgpu::RenderPassTimestampWrites>) {
        let Some(s) = &self.sheets else { return };
        for (k, ((pipeline, bind), to)) in self.pipelines.iter().zip(&s.binds).zip([&s.land, &s.along, &s.far, out]).enumerate() {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("paper"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment { view: to, depth_slice: None, resolve_target: None, ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::BLACK), store: wgpu::StoreOp::Store } })],
                timestamp_writes: if k == 3 { timed.take() } else { None },
                ..Default::default()
            });
            pass.set_pipeline(pipeline);
            pass.set_bind_group(0, bind, &[]);
            pass.draw(0..3, 0..1);
        }
    }

    /// Give the memory back.
    pub fn forget(&mut self) {
        self.sheets = None;
    }
}

const LAND_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rg8Unorm;
const FAR_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;
