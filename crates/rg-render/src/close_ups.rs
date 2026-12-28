//! Close-ups (`docs/design/close-ups.md`): windows of the planet with finer ground and colours of
//! their own, as two texture arrays with one layer per window. `planet.wgsl` looks them up by
//! place, on the globe and on the map.

use bytemuck::{Pod, Zeroable};
use rg_geo::Window;

/// As many as the shader's table holds (`planet.wgsl` has the same number).
pub const MOST_CLOSE_UPS: usize = 8;

/// One window as the app hands it over. All windows must have as many samples.
pub struct CloseUpImage {
    pub window: Window,
    /// The ground and its halves, quarters, … as the texture holds them, with their sizes.
    levels: Vec<(usize, Vec<u16>)>,
}

impl CloseUpImage {
    /// `ground`, per sample: slope towards the window's east and north (m per m), height (m), and 1
    /// where there is water, else 0.
    pub fn new(window: Window, ground: &[[f32; 4]]) -> Self {
        assert_eq!(ground.len(), window.n * window.n);
        let halves = |texels: &[[f32; 4]]| texels.iter().flatten().map(|&v| half::f16::from_f32(v).to_bits()).collect();
        Self { window, levels: mips(window.n, ground, mean).iter().map(|(size, texels)| (*size, halves(texels))).collect() }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Item {
    /// Direction of the centre; w: samples per radian there.
    centre: [f32; 4],
    /// The window's axes; w: sine (east) and cosine (north) of the centre's latitude.
    east: [f32; 4],
    north: [f32; 4],
    /// Latitude and longitude of the centre, metres between samples, and how much it shows, 0..1.
    place: [f32; 4],
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Table {
    /// How many, samples along a side, the planet's own cell (m).
    info: [f32; 4],
    items: [Item; MOST_CLOSE_UPS],
}

pub(crate) struct CloseUps {
    table: wgpu::Buffer,
    ground: wgpu::Texture,
    colour: wgpu::Texture,
    sampler: wgpu::Sampler,
    count: usize,
}

impl CloseUps {
    /// Bindings 7 to 10 of the planet's bind group.
    pub fn layout() -> [wgpu::BindGroupLayoutEntry; 4] {
        let entry = |binding, visibility, ty| wgpu::BindGroupLayoutEntry { binding, visibility, ty, count: None };
        let layers = wgpu::BindingType::Texture {
            sample_type: wgpu::TextureSampleType::Float { filterable: true },
            view_dimension: wgpu::TextureViewDimension::D2Array,
            multisampled: false,
        };
        let uniform = wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None };
        let fragment = wgpu::ShaderStages::FRAGMENT;
        [
            entry(7, fragment, uniform),
            entry(8, fragment, layers),
            entry(9, fragment, layers),
            entry(10, fragment, wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering)),
        ]
    }

    pub fn new(device: &wgpu::Device) -> Self {
        let table = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("close-ups"),
            size: std::mem::size_of::<Table>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("close-ups"),
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            mipmap_filter: wgpu::MipmapFilterMode::Linear,
            ..Default::default()
        });
        let [ground, colour] = textures(device, 1, 1);
        Self { table, ground, colour, sampler, count: 0 }
    }

    pub fn views(&self) -> [wgpu::TextureView; 2] {
        [&self.ground, &self.colour].map(|t| t.create_view(&wgpu::TextureViewDescriptor { dimension: Some(wgpu::TextureViewDimension::D2Array), ..Default::default() }))
    }

    pub fn entries<'a>(&'a self, [ground, colour]: &'a [wgpu::TextureView; 2]) -> [wgpu::BindGroupEntry<'a>; 4] {
        [
            wgpu::BindGroupEntry { binding: 7, resource: self.table.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 8, resource: wgpu::BindingResource::TextureView(ground) },
            wgpu::BindGroupEntry { binding: 9, resource: wgpu::BindingResource::TextureView(colour) },
            wgpu::BindGroupEntry { binding: 10, resource: wgpu::BindingResource::Sampler(&self.sampler) },
        ]
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Replace them all; `set_colours` must follow. The textures are new, so the bind group must be made again.
    pub fn set(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, images: &[CloseUpImage], planet_cell_m: f64) {
        assert!(images.len() <= MOST_CLOSE_UPS);
        self.count = images.len();
        let n = images.first().map_or(1, |i| i.window.n);
        [self.ground, self.colour] = textures(device, n as u32, images.len().max(1) as u32);
        let mut table = Table { info: [images.len() as f32, n as f32, planet_cell_m as f32, 0.0], items: [Item::zeroed(); MOST_CLOSE_UPS] };
        for (k, image) in images.iter().enumerate() {
            let w = &image.window;
            assert!(w.n == n, "close-ups must be of one size");
            let (east, north) = w.axes();
            let lat = w.centre.z.clamp(-1.0, 1.0).asin();
            table.items[k] = Item {
                centre: w.centre.extend(w.radius_m / w.cell_m()).as_vec4().to_array(),
                east: east.extend(lat.sin()).as_vec4().to_array(),
                north: north.extend(lat.cos()).as_vec4().to_array(),
                // From the axes, because longitude means nothing at a pole.
                place: [lat as f32, (-east.x).atan2(east.y) as f32, w.cell_m() as f32, 1.0],
            };
            for (level, (size, halves)) in image.levels.iter().enumerate() {
                write(queue, &self.ground, level, k, *size, bytemuck::cast_slice(halves));
            }
        }
        queue.write_buffer(&self.table, 0, bytemuck::bytes_of(&table));
    }

    /// How much window `k` covers the planet, 0..1.
    pub fn fade(&self, queue: &wgpu::Queue, k: usize, share: f32) {
        let at = std::mem::offset_of!(Table, items) + k * size_of::<Item>() + std::mem::offset_of!(Item, place) + 3 * size_of::<f32>();
        queue.write_buffer(&self.table, at as u64, bytemuck::bytes_of(&share));
    }

    /// The layer's colours (RGBA8, sRGB) for window `k`.
    pub fn set_colours(&self, queue: &wgpu::Queue, k: usize, rgba: &[u8]) {
        let n = self.colour.width() as usize;
        assert_eq!(rgba.len(), 4 * n * n);
        // Averaged as light: squares are near enough to sRGB.
        let light = |t: [[u8; 4]; 4]| mean(t.map(|c| c.map(|v| (v as f32).powi(2)))).map(|v| v.sqrt().round() as u8);
        for (level, (size, texels)) in mips(n, rgba.as_chunks::<4>().0, light).iter().enumerate() {
            write(queue, &self.colour, level, k, *size, texels.as_flattened());
        }
    }
}

fn mean(t: [[f32; 4]; 4]) -> [f32; 4] {
    std::array::from_fn(|c| t.iter().map(|v| v[c]).sum::<f32>() / 4.0)
}

/// A picture and its halves, quarters, … down to one texel, with their sizes.
fn mips<T: Copy>(n: usize, image: &[T], mix: impl Fn([T; 4]) -> T) -> Vec<(usize, Vec<T>)> {
    let mut out = vec![(n, image.to_vec())];
    loop {
        let (n, last) = &out[out.len() - 1];
        let half = n / 2;
        if half == 0 {
            return out;
        }
        let texel = |k: usize| {
            let at = 2 * (k / half) * n + 2 * (k % half);
            mix([last[at], last[at + 1], last[at + n], last[at + n + 1]])
        };
        let next = (0..half * half).map(texel).collect();
        out.push((half, next));
    }
}

fn textures(device: &wgpu::Device, n: u32, layers: u32) -> [wgpu::Texture; 2] {
    [("close-up ground", wgpu::TextureFormat::Rgba16Float), ("close-up colour", wgpu::TextureFormat::Rgba8UnormSrgb)].map(|(label, format)| {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some(label),
            size: wgpu::Extent3d { width: n, height: n, depth_or_array_layers: layers },
            mip_level_count: n.ilog2() + 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        })
    })
}

fn write(queue: &wgpu::Queue, texture: &wgpu::Texture, level: usize, layer: usize, size: usize, bytes: &[u8]) {
    let size = size as u32;
    queue.write_texture(
        wgpu::TexelCopyTextureInfo {
            texture,
            mip_level: level as u32,
            origin: wgpu::Origin3d { x: 0, y: 0, z: layer as u32 },
            aspect: wgpu::TextureAspect::All,
        },
        bytes,
        wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(bytes.len() as u32 / size), rows_per_image: Some(size) },
        wgpu::Extent3d { width: size, height: size, depth_or_array_layers: 1 },
    );
}
