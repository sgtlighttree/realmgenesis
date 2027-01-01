//! Rivers as lines on the terrain, for the near view (`docs/design/river-lines.md`).
//!
//! The far view draws rivers from a distance field (`planet.wgsl`, `albedo`), whose lines get
//! fat once a texel spans several pixels. From there these ribbons take over: real geometry
//! along the same courses, with a width set in screen pixels. The shader is `rivers.wgsl`.

use crate::terrain::{frustum_planes, occluded_by_horizon};
use crate::flat_map::lat_lon;
use crate::{FlatMap, MapView};
use bytemuck::{Pod, Zeroable};
use glam::{DMat4, DVec3};
use rg_geo::{CubeFace, TileId};
use std::collections::BTreeMap;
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

/// Half the real width, m, 0 without one; negative where the water fades out.
fn signed_half_m(p: &RiverPoint) -> f32 {
    let (half_m, fades) = p.water.map(|w| (w.half_m.max(1.0), w.fades)).or(p.close.map(|c| (c.half_m, c.fades))).unwrap_or((0.0, false));
    if fades { -half_m } else { half_m }
}

/// A river of a close-up: drawn inside the close-ups only, where the planet's aren't.
#[derive(Clone, Copy, Debug)]
pub struct CloseRiver {
    /// Half its real width, m. It shows when that is more than the line's.
    pub half_m: f32,
    /// It appears where a pixel covers fewer metres than this.
    pub seen_m: f32,
    /// What it looks like in a photo, sRGB.
    pub rgb: [u8; 3],
    /// A sand bar beside the water. Only photos show those.
    pub sand: bool,
    /// In a photo it fades out towards this point (in the open sea).
    pub fades: bool,
}

/// The colour's alpha says what a line is: the shader has the same steps.
fn colour(p: &RiverPoint) -> [u8; 4] {
    let (rgb, a) = match (p.water, p.close) {
        (Some(w), _) => (w.rgb, 255),
        (_, Some(c)) => (c.rgb, if c.sand { 60 } else { 100 }),
        _ => ([0; 3], 0),
    };
    [rgb[0], rgb[1], rgb[2], a]
}

/// Lines are grouped by the cube tile (of this level) they start in: a group is culled and
/// drawn as one, and its points are stored relative to its centre so they fit f32.
const GROUP_LEVEL: u8 = 3;
/// 6 faces × 8 × 8 tiles. `rivers.wgsl` holds the same number.
const GROUPS: usize = 6 * 64;
/// The rivers of close-ups, which are only seen from near, in smaller groups (39 km).
const CLOSE_GROUP_LEVEL: u8 = 8;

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

/// One point of a line on a map that isn't the plain grid (`FlatRiverIn` in the shader).
#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
struct FlatPoint {
    /// Pixels from the middle of the view, y up.
    px: [f32; 2],
    bonus: f32,
    half_px: f32,
    /// Longitude and latitude.
    place: [f32; 2],
    colour: [u8; 4],
    seen_m: f32,
    /// Which way north is on the screen, y up.
    north: [f32; 2],
}

struct Group {
    /// Index into the shader's table of group centres.
    slot: u32,
    /// The points are relative to this.
    origin: DVec3,
    /// All of them lie within `radius_m` of this.
    centre: DVec3,
    radius_m: f64,
    max_height_m: f64,
    /// Its first instance.
    first: u32,
    /// Those that show from farthest away come first: `CloseRiver::seen_m` (infinity for others), and
    /// the last instance (plus 1) up to there.
    sizes: Vec<(f32, u32)>,
    /// For maps other than the plain grid.
    lines: Vec<Vec<RiverPoint>>,
}

impl Group {
    /// The instances that show where a pixel covers so many metres (`too_small` in the shader).
    fn pieces(&self, m_per_px: f64) -> std::ops::Range<u32> {
        let shown = self.sizes.partition_point(|(seen, _)| *seen as f64 > m_per_px);
        self.first..shown.checked_sub(1).map_or(self.first, |k| self.sizes[k].1)
    }
}

/// On what the lines are drawn.
#[derive(Clone, Copy)]
pub(crate) enum LineMode<'a> {
    Globe,
    /// The plain grid.
    Grid(MapView),
    /// Another map, in so many pixels, and how much ground a pixel shows in the middle.
    Flat { map: &'a FlatMap, size: [u32; 2], m_per_px: f64 },
}

/// What the renderer knows about the view when it draws the lines.
pub(crate) struct LineView<'a> {
    pub mode: LineMode<'a>,
    pub eye: DVec3,
    /// View-projection with the eye at the origin.
    pub view_proj: DMat4,
    pub exaggeration: f64,
    pub aspect: f64,
    /// How many pixels one radian takes in the middle of the globe's view.
    pub px_per_rad: f64,
    /// On maps: metres that a pixel covers.
    pub m_per_px: f64,
}

#[derive(Clone, Copy)]
enum Shown {
    Globe,
    Grid,
    Flat,
}

pub(crate) struct RiverLines {
    globe: wgpu::RenderPipeline,
    map: wgpu::RenderPipeline,
    flat: wgpu::RenderPipeline,
    /// This frame's points on a map other than the plain grid.
    flat_points: wgpu::Buffer,
    flat_count: u32,
    /// Which of the three pipelines this frame needs.
    shown_on: Shown,
    centres: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    points: Option<wgpu::Buffer>,
    groups: Vec<Group>,
    radius_m: f64,
    /// This frame's draws: (group index, vertices, instances). On the map a group can be drawn up to
    /// three times (see `vs_river_map`).
    draws: Vec<(usize, std::ops::Range<u32>, std::ops::Range<u32>)>,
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
    /// `is_sea`: they are arms of the sea, so the alpha beneath them becomes that of water where a map
    /// is drawn by hand ([`Self::draw`]).
    pub fn new(device: &wgpu::Device, planet_layout: &wgpu::BindGroupLayout, samples: u32, is_sea: bool) -> Self {
        let (src_factor, dst_factor) = if is_sea { (wgpu::BlendFactor::Constant, wgpu::BlendFactor::OneMinusSrcAlpha) } else { (wgpu::BlendFactor::Zero, wgpu::BlendFactor::One) };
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
        let make = |label, vs, fs, compare, buffers: &[Option<wgpu::VertexBufferLayout>]| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&pipeline_layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vs),
                    compilation_options: Default::default(),
                    buffers,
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
                            alpha: wgpu::BlendComponent { src_factor, dst_factor, operation: wgpu::BlendOperation::Add },
                        }),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        // Reversed Z: nearer = larger depth. The map has no depth.
        let globe = make("river lines (globe)", "vs_river", "fs_river", wgpu::CompareFunction::Greater, &buffers);
        let map = make("river lines (map)", "vs_river_map", "fs_river_map", wgpu::CompareFunction::Always, &buffers);
        // The same in four slots. Bytes: 0 px, 8 bonus, 12 half_px, 16 place, 24 colour, 28 seen_m, 32 north.
        let attribute = |format, offset, shader_location| wgpu::VertexAttribute { format, offset, shader_location };
        use wgpu::VertexFormat::{Float32, Float32x2, Unorm8x4};
        let before = [attribute(Float32x2, 0, 0)];
        let start = [attribute(Float32x2, 0, 1), attribute(Float32, 8, 4), attribute(Float32, 12, 6), attribute(Float32x2, 16, 8), attribute(Unorm8x4, 24, 10), attribute(Float32, 28, 11), attribute(Float32x2, 32, 12)];
        let end = [attribute(Float32x2, 0, 2), attribute(Float32, 8, 5), attribute(Float32, 12, 7), attribute(Float32x2, 16, 9)];
        let after = [attribute(Float32x2, 0, 3)];
        let slot = |attributes| Some(wgpu::VertexBufferLayout { array_stride: std::mem::size_of::<FlatPoint>() as u64, step_mode: wgpu::VertexStepMode::Instance, attributes });
        let flat = make("river lines (other maps)", "vs_river_flat", "fs_river_map", wgpu::CompareFunction::Always, &[slot(&before[..]), slot(&start[..]), slot(&end[..]), slot(&after[..])]);
        let flat_points = vertex_buffer(device, "river points on the map", 256);
        Self { globe, map, flat, flat_points, flat_count: 0, shown_on: Shown::Globe, centres, bind_group, points: None, groups: Vec::new(), radius_m: 0.0, draws: Vec::new() }
    }

    /// Replace all lines. The first and last point of each line are guides: they aren't drawn,
    /// they only say which way the river goes on.
    pub fn set(&mut self, device: &wgpu::Device, lines: &[Vec<RiverPoint>], radius_m: f64) {
        // Sand comes first, in groups of its own: it lies under the water of all rivers.
        let mut by_group: BTreeMap<(bool, usize, usize), Vec<&Vec<RiverPoint>>> = BTreeMap::new();
        for line in lines.iter().filter(|l| l.len() >= 4) {
            let smaller = line[1].close.map_or(0, |_| cell_of(line[1].dir, CLOSE_GROUP_LEVEL));
            let is_water = line[1].close.is_none_or(|c| !c.sand);
            by_group.entry((is_water, cell_of(line[1].dir, GROUP_LEVEL), smaller)).or_default().push(line);
        }
        let mut points: Vec<GpuPoint> = Vec::new();
        self.groups.clear();
        for ((_, slot, _), mut lines) in by_group {
            let seen = |l: &[RiverPoint]| l.iter().map(|p| p.close.map_or(f32::INFINITY, |c| c.seen_m)).fold(0.0, f32::max);
            lines.sort_by(|a, b| seen(b).total_cmp(&seen(a)));
            let origin = group_centre(slot) * radius_m;
            let all = || lines.iter().flat_map(|l| l.iter());
            let centre = all().map(|p| p.dir).sum::<DVec3>() / all().count() as f64 * radius_m;
            let first = points.len() as u32;
            let mut sizes = Vec::with_capacity(lines.len());
            for line in &lines {
                for (k, p) in line.iter().enumerate() {
                    let guide = k == 0 || k == line.len() - 1;
                    points.push(GpuPoint {
                        pos: (p.dir * radius_m - origin).as_vec3().to_array(),
                        height_m: p.height_m,
                        bonus: if guide { -1.0 } else { p.bonus },
                        half_m: signed_half_m(p),
                        seen_m: p.close.map_or(0.0, |c| c.seen_m),
                        colour: colour(p),
                        group: slot as u32,
                    });
                }
                // Instance i draws from point i + 1 to i + 2, and reads up to i + 3.
                sizes.push((seen(line), points.len() as u32 - 3));
            }
            self.groups.push(Group {
                slot: slot as u32,
                origin,
                centre,
                radius_m: all().map(|p| (p.dir * radius_m - centre).length()).fold(0.0, f64::max),
                max_height_m: all().map(|p| p.height_m as f64).fold(0.0, f64::max),
                first,
                sizes,
                lines: lines.iter().map(|l| l.to_vec()).collect(),
            });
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
    pub fn prepare(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, view: &LineView) {
        self.draws.clear();
        self.shown_on = match view.mode {
            LineMode::Globe => Shown::Globe,
            LineMode::Grid(_) => Shown::Grid,
            LineMode::Flat { map, size, m_per_px } => {
                let points = self.on_flat(map, size, m_per_px);
                self.flat_count = (points.len() as u32).saturating_sub(3);
                let bytes: &[u8] = bytemuck::cast_slice(&points);
                if self.flat_points.size() < bytes.len() as u64 {
                    self.flat_points = vertex_buffer(device, "river points on the map", bytes.len() + bytes.len() / 2);
                }
                queue.write_buffer(&self.flat_points, 0, bytes);
                self.shown_on = Shown::Flat;
                return;
            }
        };
        let mut centres = vec![[0f32; 4]; GROUPS];
        for (i, group) in self.groups.iter().enumerate() {
            match view.mode {
                LineMode::Grid(map) => {
                    let pieces = group.pieces(view.m_per_px);
                    for copy in 0..3u32 {
                        if !pieces.is_empty() && self.on_map(group, &map, view.aspect, copy as f64 - 1.0) {
                            self.draws.push((i, copy * 4..copy * 4 + 4, pieces.clone()));
                        }
                    }
                    centres[group.slot as usize] = group.origin.as_vec3().extend(0.0).to_array();
                }
                _ => {
                    // Where it is nearest to the eye.
                    let nearest = (group.centre - view.eye).length() - group.radius_m - group.max_height_m * view.exaggeration;
                    let pieces = group.pieces(nearest.max(0.0) / view.px_per_rad);
                    if !pieces.is_empty() && self.on_globe(group, view) {
                        self.draws.push((i, 0..4, pieces));
                    }
                    centres[group.slot as usize] = (group.origin - view.eye).as_vec3().extend(0.0).to_array();
                }
            }
        }
        if !self.draws.is_empty() {
            queue.write_buffer(&self.centres, 0, bytemuck::cast_slice(&centres));
        }
    }

    /// The lines in view on a map that isn't the plain grid, cut where the map is.
    fn on_flat(&self, map: &FlatMap, size: [u32; 2], m_per_px: f64) -> Vec<FlatPoint> {
        let size = size.map(f64::from);
        let on = map.on(size[0] / size[1]);
        let (middle, reach) = (on.middle(), on.reach());
        let px = |p: [f64; 2]| [((p[0] - 0.5) * size[0]) as f32, ((0.5 - p[1]) * size[1]) as f32];
        // In the middle of the view the map's scale is this.
        let scale = map.scale_at(middle);
        let mut out: Vec<FlatPoint> = Vec::new();
        for group in &self.groups {
            let centre = group.centre.normalize();
            let r = 2.0 * (0.5 * group.radius_m / self.radius_m).min(1.0).asin();
            if centre.angle_between(middle) > reach + r {
                continue;
            }
            // With an edge in view `reach` is no help: then where on paper does the group lie?
            let pieces = on.pieces_shown(centre, r);
            if pieces == 0 {
                continue;
            }
            // No cut near: that saves looking for one between any two points.
            let uncut = pieces == 1 && !on.is_round();
            let m_per_px = m_per_px * scale / map.scale_at(centre);
            for line in &group.lines {
                // Too small to show from here: they cost nothing then (`too_small` in the shader).
                if line[1].close.is_some_and(|c| m_per_px >= c.seen_m as f64) {
                    continue;
                }
                if uncut && on.hides([line[0].dir, line[line.len() / 2].dir, line[line.len() - 1].dir]) {
                    continue;
                }
                // Lines are short: north is worked out once for each, and again beyond a gap.
                let mut north = on.north(line[0].dir).as_vec2().to_array();
                let point = |p: &RiverPoint, at: [f64; 2], guide: bool, north: [f32; 2]| {
                    let (lat, lon) = lat_lon(p.dir);
                    let half_m = signed_half_m(p);
                    FlatPoint {
                        px: px(at),
                        bonus: if guide { -1.0 } else { p.bonus },
                        half_px: (half_m as f64 / m_per_px) as f32,
                        place: [lon as f32, lat as f32],
                        colour: colour(p),
                        seen_m: p.close.map_or(0.0, |c| c.seen_m),
                        north,
                    }
                };
                let last = line.len() - 1;
                // From afar the points lie less than a pixel apart: then only every so many.
                let px_apart = line[1].dir.distance(line[last - 1].dir) * self.radius_m / m_per_px / (last - 1).max(1) as f64;
                let stride = (1.2 / px_apart.max(1e-6)).clamp(1.0, 64.0) as usize;
                // (The guides at the ends and the points next to them stay.)
                let after = |k: usize| if k == 0 || k + 1 == last { k + 1 } else { (k + stride).min(last - 1) };
                let mut before = on.at(line[0].dir);
                if let Some(at) = before {
                    out.push(point(&line[0], at, true, north));
                }
                let mut next = 0;
                while next < last {
                    let k = next;
                    next = after(k);
                    let pair = [&line[k], &line[next]];
                    let guide = next == last;
                    let here = on.at(pair[1].dir);
                    // (A long way on the screen: `pieces` can have missed a sliver beyond a cut.)
                    let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 0.02;
                    if let (Some(from), Some(at)) = (before, here)
                        && (uncut && near(from, at) || !on.parted(pair[0].dir, pair[1].dir))
                    {
                        out.push(point(pair[1], at, guide, north));
                    } else if before.is_some() || here.is_some() {
                        // Up to the edge, and on from there on the other side. A guide point at each end.
                        let is_piece = k > 0 && !guide;
                        let beyond = on.north(pair[1].dir).as_vec2().to_array();
                        for part in on.line([pair[0].dir, pair[1].dir], f64::INFINITY).iter().filter(|p| p.len() > 1) {
                            if before.is_none_or(|b| b != part[0]) {
                                out.extend([true, !is_piece].map(|g| point(pair[0], part[0], g, beyond)));
                            }
                            let end = part[part.len() - 1];
                            if here == Some(end) {
                                out.push(point(pair[1], end, guide, beyond));
                            } else {
                                out.extend([!is_piece, true].map(|g| point(pair[1], end, g, north)));
                            }
                        }
                        north = beyond;
                    }
                    before = here;
                }
            }
        }
        out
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
    fn on_map(&self, group: &Group, map: &MapView, aspect: f64, copy: f64) -> bool {
        let d = group.centre.normalize();
        let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x));
        // The group's angular radius, and how far that reaches in longitude at its latitude.
        let r = 2.0 * (0.5 * group.radius_m / self.radius_m).min(1.0).asin();
        let r_lon = if lat.abs() + r < FRAC_PI_2 - 1e-6 { (r.sin() / lat.cos()).min(1.0).asin() } else { PI };
        let (half_w, half_h) = (0.5 * map.width_rad, 0.5 * map.width_rad / aspect);
        let away = lon - map.center_lon;
        let away = away - TAU * (away / TAU).round();
        let shows = |x: f64| (x + copy * TAU).abs() < half_w + r_lon;
        // The shader wraps each piece by itself, so a group across the wrap is in two places.
        let split = (away + r_lon > PI && shows(away - TAU)) || (away - r_lon < -PI && shows(away + TAU));
        (shows(away) || split)
            && (lat - map.center_lat).abs() < half_h + r
    }

    /// Record this frame's draws. The planet's bind group must be set as group 0.
    pub fn draw(&self, pass: &mut wgpu::RenderPass) {
        let Some(points) = &self.points else { return };
        let pipeline = match self.shown_on {
            Shown::Globe => &self.globe,
            Shown::Grid => &self.map,
            Shown::Flat => {
                if self.flat_count > 0 {
                    pass.set_pipeline(&self.flat);
                    pass.set_bind_group(1, &self.bind_group, &[]);
                    for slot in 0..4 {
                        pass.set_vertex_buffer(slot, self.flat_points.slice(slot as u64 * std::mem::size_of::<FlatPoint>() as u64..));
                    }
                    pass.draw(0..4, 0..self.flat_count);
                }
                return;
            }
        };
        if self.draws.is_empty() {
            return;
        }
        pass.set_pipeline(pipeline);
        pass.set_bind_group(1, &self.bind_group, &[]);
        for slot in 0..4 {
            pass.set_vertex_buffer(slot, points.slice(slot as u64 * std::mem::size_of::<GpuPoint>() as u64..));
        }
        for (_, vertices, pieces) in &self.draws {
            pass.draw(vertices.clone(), pieces.clone());
        }
    }
}

/// A buffer for vertices that are written anew as the view moves.
pub(crate) fn vertex_buffer(device: &wgpu::Device, label: &str, bytes: usize) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: bytes.next_multiple_of(4).max(256) as u64,
        usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    })
}

/// Number of the cube tile of this level.
fn cell_of(dir: DVec3, level: u8) -> usize {
    let (face, u, v) = CubeFace::from_dir(dir);
    let n = 1u32 << level;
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
    fn only_lines_that_show_are_drawn() {
        let sizes = vec![(f32::INFINITY, 7), (800.0, 17), (800.0, 27), (100.0, 40)];
        let g = Group { slot: 0, origin: DVec3::X, centre: DVec3::X, radius_m: 1.0, max_height_m: 0.0, first: 3, sizes, lines: Vec::new() };
        assert_eq!([50.0, 100.0, 799.0, 800.0].map(|m| g.pieces(m)), [3..40, 3..27, 3..27, 3..7]);
        let small = Group { sizes: vec![(100.0, 12)], ..g };
        assert!(small.pieces(100.0).is_empty());
    }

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
            assert!(d.angle_between(group_centre(cell_of(d, GROUP_LEVEL))).to_degrees() < 9.0);
        }
    }
}
