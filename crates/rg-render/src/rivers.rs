//! Rivers as lines on the terrain, for the near view (`docs/design/river-lines.md`).
//!
//! The far view draws rivers from a distance field (`planet.wgsl`, `albedo`), whose lines get
//! fat once a texel spans several pixels. From there these ribbons take over: real geometry
//! along the same courses, with a width set in screen pixels. The shader is `rivers.wgsl`.

use crate::terrain::{frustum_planes, occluded_by_horizon};
use crate::{MapView, ViewMode};
use bytemuck::{Pod, Zeroable};
use glam::{DMat4, DVec3};
use rg_geo::{CubeFace, TileId};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use wgpu::util::DeviceExt;

/// One point of a river line, as the app hands it over.
#[derive(Clone, Copy, Debug)]
pub struct RiverPoint {
    /// Unit direction from the planet's centre.
    pub dir: DVec3,
    /// Height of the terrain mesh there, metres above sea level.
    pub height_m: f32,
    /// Half-width added to the thinnest line, in river-field texels.
    pub bonus: f32,
    /// For water with a width of its own (fjords). The bonus doesn't count then.
    pub water: Option<WideWater>,
    /// For the rivers of a close-up.
    pub close: Option<CloseRiver>,
}

#[derive(Clone, Copy, Debug)]
pub struct WideWater {
    pub half_m: f32,
    /// sRGB.
    pub rgb: [u8; 3],
    /// It fades out towards this point (in the open sea).
    pub fades: bool,
}

/// A river of a close-up: drawn inside the close-ups only, where the planet's aren't.
#[derive(Clone, Copy, Debug)]
pub struct CloseRiver {
    /// Half its real width, m. It shows when that is more than the line's.
    pub half_m: f32,
    /// It appears where a pixel covers fewer metres than this.
    pub seen_m: f32,
}

/// Lines are grouped by the cube tile (of this level) they start in: a group is culled and
/// drawn as one, and its points are stored relative to its centre so they fit f32.
const GROUP_LEVEL: u8 = 3;
/// 6 faces × 8 × 8 tiles. `rivers.wgsl` holds the same number.
const GROUPS: usize = 6 * 64;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GpuPoint {
    /// Sea-level position relative to the group's centre, metres.
    pos: [f32; 3],
    height_m: f32,
    /// Size bonus; −1 marks a guide point (the first and last of each line).
    bonus: f32,
    /// Half-width, m; 0 for the planet's rivers.
    half_m: f32,
    group: u32,
    /// sRGB, of water with a colour of its own (alpha 255).
    colour: [u8; 4],
    /// `CloseRiver::seen_m`; 0 for others.
    seen_m: f32,
}

struct Group {
    /// Index into the shader's table of group centres.
    slot: u32,
    centre: DVec3,
    radius_m: f64,
    max_height_m: f64,
    /// Instances to draw.
    pieces: std::ops::Range<u32>,
}

/// What the renderer knows about the view when it draws the lines.
pub(crate) struct LineView<'a> {
    pub mode: ViewMode,
    pub eye: DVec3,
    /// View-projection with the eye at the origin.
    pub view_proj: DMat4,
    pub exaggeration: f64,
    pub map: &'a MapView,
    pub aspect: f64,
}

pub(crate) struct RiverLines {
    globe: wgpu::RenderPipeline,
    map: wgpu::RenderPipeline,
    centres: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    points: Option<wgpu::Buffer>,
    groups: Vec<Group>,
    radius_m: f64,
    /// This frame's draws: (group index, vertices). On the map a group can be drawn up to
    /// three times (see `vs_river_map`).
    draws: Vec<(usize, std::ops::Range<u32>)>,
}

/// How strongly to draw the distance field and the lines when one screen pixel covers `tpp`
/// field texels: (field, lines). The lines fade in first, then the field fades out under them,
/// so one of the two is always at full strength.
pub fn handover(tpp: f64) -> (f64, f64) {
    let ramp = |from: f64, to: f64| {
        let t = ((tpp - from) / (to - from)).clamp(0.0, 1.0);
        t * t * (3.0 - 2.0 * t)
    };
    (1.0 - ramp(1.1, 0.75), ramp(1.6, 1.1))
}

impl RiverLines {
    /// `planet_layout` is the bind group layout of `planet.wgsl` (group 0).
    pub fn new(device: &wgpu::Device, planet_layout: &wgpu::BindGroupLayout, samples: u32) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("river lines"),
            source: wgpu::ShaderSource::Wgsl(concat!(include_str!("planet.wgsl"), include_str!("rivers.wgsl")).into()),
        });
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("river groups"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });
        let centres = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("river group centres"),
            size: (GROUPS * 16) as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("river groups"),
            layout: &layout,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: centres.as_entire_binding() }],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("river lines"),
            bind_group_layouts: &[Some(planet_layout), Some(&layout)],
            immediate_size: 0,
        });
        // The same buffer in four slots, each reading one point further on (see `draw`).
        let before = wgpu::vertex_attr_array![0 => Float32x4];
        let start = wgpu::vertex_attr_array![1 => Float32x4, 4 => Float32, 7 => Float32, 6 => Uint32, 9 => Unorm8x4, 10 => Float32];
        let end = wgpu::vertex_attr_array![2 => Float32x4, 5 => Float32, 8 => Float32];
        let after = wgpu::vertex_attr_array![3 => Float32x4];
        let slot = |attributes| {
            Some(wgpu::VertexBufferLayout {
                array_stride: std::mem::size_of::<GpuPoint>() as u64,
                step_mode: wgpu::VertexStepMode::Instance,
                attributes,
            })
        };
        let buffers = [slot(&before[..]), slot(&start[..]), slot(&end[..]), slot(&after[..])];
        let make = |label, vs, fs, compare| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&pipeline_layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vs),
                    compilation_options: Default::default(),
                    buffers: &buffers,
                },
                primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleStrip, ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: crate::planet::DEPTH_FORMAT,
                    // Lines lie on the ground: hidden by it, but never hiding anything.
                    depth_write_enabled: Some(false),
                    depth_compare: Some(compare),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: samples, ..Default::default() },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format: crate::planet::COLOR_FORMAT,
                        blend: Some(wgpu::BlendState {
                            color: wgpu::BlendComponent {
                                src_factor: wgpu::BlendFactor::SrcAlpha,
                                dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha,
                                operation: wgpu::BlendOperation::Add,
                            },
                            // The picture stays opaque.
                            alpha: wgpu::BlendComponent {
                                src_factor: wgpu::BlendFactor::Zero,
                                dst_factor: wgpu::BlendFactor::One,
                                operation: wgpu::BlendOperation::Add,
                            },
                        }),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        // Reversed Z: nearer = larger depth. The map has no depth.
        let globe = make("river lines (globe)", "vs_river", "fs_river", wgpu::CompareFunction::Greater);
        let map = make("river lines (map)", "vs_river_map", "fs_river_map", wgpu::CompareFunction::Always);
        Self { globe, map, centres, bind_group, points: None, groups: Vec::new(), radius_m: 0.0, draws: Vec::new() }
    }

    /// Replace all lines. The first and last point of each line are guides: they aren't drawn,
    /// they only say which way the river goes on.
    pub fn set(&mut self, device: &wgpu::Device, lines: &[Vec<RiverPoint>], radius_m: f64) {
        let mut by_group: Vec<Vec<&Vec<RiverPoint>>> = vec![Vec::new(); GROUPS];
        for line in lines.iter().filter(|l| l.len() >= 4) {
            by_group[group_of(line[1].dir)].push(line);
        }
        let mut points: Vec<GpuPoint> = Vec::new();
        self.groups.clear();
        for (slot, lines) in by_group.iter().enumerate().filter(|(_, l)| !l.is_empty()) {
            let centre = group_centre(slot) * radius_m;
            let first = points.len() as u32;
            let (mut radius, mut max_height) = (0f64, 0f64);
            for line in lines {
                for (k, p) in line.iter().enumerate() {
                    let guide = k == 0 || k == line.len() - 1;
                    let rel = p.dir * radius_m - centre;
                    radius = radius.max(rel.length());
                    max_height = max_height.max(p.height_m as f64);
                    points.push(GpuPoint {
                        pos: rel.as_vec3().to_array(),
                        height_m: p.height_m,
                        bonus: if guide { -1.0 } else { p.bonus },
                        half_m: p.water.map_or(p.close.map_or(0.0, |c| c.half_m), |w| w.half_m.max(1.0) * if w.fades { -1.0 } else { 1.0 }),
                        seen_m: p.close.map_or(0.0, |c| c.seen_m),
                        colour: p.water.map_or([0; 4], |w| [w.rgb[0], w.rgb[1], w.rgb[2], 255]),
                        group: slot as u32,
                    });
                }
            }
            // Instance i draws from point i + 1 to i + 2, and reads up to i + 3.
            let pieces = first..points.len() as u32 - 3;
            self.groups.push(Group { slot: slot as u32, centre, radius_m: radius, max_height_m: max_height, pieces });
        }
        self.radius_m = radius_m;
        self.draws.clear();
        self.points = (!points.is_empty()).then(|| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("river points"),
                contents: bytemuck::cast_slice(&points),
                usage: wgpu::BufferUsages::VERTEX,
            })
        });
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_none()
    }

    /// Pick the groups in view and send their centres. Call before `draw`.
    pub fn prepare(&mut self, queue: &wgpu::Queue, view: &LineView) {
        self.draws.clear();
        let mut centres = vec![[0f32; 4]; GROUPS];
        for (i, group) in self.groups.iter().enumerate() {
            match view.mode {
                ViewMode::Globe => {
                    if self.on_globe(group, view) {
                        self.draws.push((i, 0..4));
                    }
                    centres[group.slot as usize] = (group.centre - view.eye).as_vec3().extend(0.0).to_array();
                }
                ViewMode::Map => {
                    for copy in 0..3u32 {
                        if self.on_map(group, view, copy as f64 - 1.0) {
                            self.draws.push((i, copy * 4..copy * 4 + 4));
                        }
                    }
                    centres[group.slot as usize] = group.centre.as_vec3().extend(0.0).to_array();
                }
            }
        }
        if !self.draws.is_empty() {
            queue.write_buffer(&self.centres, 0, bytemuck::cast_slice(&centres));
        }
    }

    /// The tile cache's visibility test, for a group.
    fn on_globe(&self, group: &Group, view: &LineView) -> bool {
        let lift = group.max_height_m * view.exaggeration;
        let centre = group.centre + group.centre.normalize() * (0.5 * lift);
        let radius = group.radius_m + 0.5 * lift;
        let rel = centre - view.eye;
        let in_frustum = frustum_planes(&view.view_proj)
            .iter()
            .all(|p| p.truncate().dot(rel) + p.w >= -radius * p.truncate().length());
        in_frustum && !occluded_by_horizon(centre, radius, view.eye, self.radius_m)
    }

    /// Does a group show on the map, `copy` world-widths east of its place nearest the view?
    fn on_map(&self, group: &Group, view: &LineView, copy: f64) -> bool {
        let d = group.centre.normalize();
        let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x));
        // The group's angular radius, and how far that reaches in longitude at its latitude.
        let r = 2.0 * (0.5 * group.radius_m / self.radius_m).min(1.0).asin();
        let r_lon = if lat.abs() + r < FRAC_PI_2 - 1e-6 { (r.sin() / lat.cos()).min(1.0).asin() } else { PI };
        let (half_w, half_h) = (0.5 * view.map.width_rad, 0.5 * view.map.width_rad / view.aspect);
        let away = lon - view.map.center_lon;
        let away = away - TAU * (away / TAU).round();
        let shows = |x: f64| (x + copy * TAU).abs() < half_w + r_lon;
        // The shader wraps each piece by itself, so a group across the wrap is in two places.
        let split = (away + r_lon > PI && shows(away - TAU)) || (away - r_lon < -PI && shows(away + TAU));
        (shows(away) || split)
            && (lat - view.map.center_lat).abs() < half_h + r
    }

    /// Record this frame's draws. The planet's bind group must be set as group 0.
    pub fn draw(&self, pass: &mut wgpu::RenderPass, mode: ViewMode) {
        let Some(points) = &self.points else { return };
        if self.draws.is_empty() {
            return;
        }
        pass.set_pipeline(match mode {
            ViewMode::Globe => &self.globe,
            ViewMode::Map => &self.map,
        });
        pass.set_bind_group(1, &self.bind_group, &[]);
        for slot in 0..4 {
            pass.set_vertex_buffer(slot, points.slice(slot as u64 * std::mem::size_of::<GpuPoint>() as u64..));
        }
        for (i, vertices) in &self.draws {
            pass.draw(vertices.clone(), self.groups[*i].pieces.clone());
        }
    }
}

fn group_of(dir: DVec3) -> usize {
    let (face, u, v) = CubeFace::from_dir(dir);
    let n = 1u32 << GROUP_LEVEL;
    let cell = |a: f64| (((a + 1.0) * 0.5 * n as f64) as u32).min(n - 1);
    face as usize * (n * n) as usize + (cell(v) * n + cell(u)) as usize
}

/// Unit direction to the middle of a group's tile.
fn group_centre(slot: usize) -> DVec3 {
    let n = 1u32 << GROUP_LEVEL;
    let k = slot as u32 % (n * n);
    let id = TileId { face: CubeFace::ALL[slot / (n * n) as usize], level: GROUP_LEVEL, x: k % n, y: k / n };
    let (u0, v0, u1, v1) = id.uv_bounds();
    id.face.uv_to_dir(0.5 * (u0 + u1), 0.5 * (v0 + v1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_of_the_two_drawings_is_always_at_full_strength() {
        for k in 0..400 {
            let (field, lines) = handover(k as f64 * 0.01);
            assert!(field.max(lines) > 0.999, "at {}", k as f64 * 0.01);
        }
        assert_eq!(handover(5.0), (1.0, 0.0)); // far: the field alone
        assert_eq!(handover(0.2), (0.0, 1.0)); // near: the lines alone
    }

    #[test]
    fn groups_contain_what_is_put_in_them() {
        for k in 0..500 {
            let t = k as f64 * 0.77;
            let d = DVec3::new(t.sin(), (t * 1.3).cos(), (t * 0.7).sin()).normalize();
            // A level-3 tile spans about 11°, so its corners are within 9° of the middle.
            assert!(d.angle_between(group_centre(group_of(d))).to_degrees() < 9.0);
        }
    }
}
