//! How long the graphics card takes, by its own clock. Not every card has one the app may read.

use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::Arc;

/// Needed for it; ask for it when the device is made, if the card has it.
pub const FEATURE: wgpu::Features = wgpu::Features::TIMESTAMP_QUERY;

/// The globe's shape, then the colours.
pub const PASSES: usize = 2;
const BYTES: u64 = 2 * PASSES as u64 * 8;
/// Where times may be written: every so many bytes.
const STEP: u64 = wgpu::QUERY_RESOLVE_BUFFER_ALIGNMENT;

const FREE: u8 = 0;
const WAITING: u8 = 1;
const READY: u8 = 2;

/// What one frame took.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FrameTime {
    /// Milliseconds for the globe's shape (0 on maps) and for the colours.
    pub ms: [f32; PASSES],
    /// The picture's size, pixels.
    pub size: [u32; 2],
}

impl FrameTime {
    pub fn total(&self) -> f32 {
        self.ms.iter().sum()
    }
}

pub struct GpuTimer {
    times: wgpu::QuerySet,
    resolved: wgpu::Buffer,
    /// Answers come a few frames later, so there are several.
    slots: Vec<(wgpu::Buffer, Arc<AtomicU8>)>,
    ns_per_tick: f32,
    /// Which passes the frame in each slot had, and its size.
    had: Vec<([bool; PASSES], [u32; 2])>,
    last: FrameTime,
}

impl GpuTimer {
    pub fn new(device: &wgpu::Device, queue: &wgpu::Queue) -> Option<Self> {
        if !device.features().contains(FEATURE) {
            return None;
        }
        let buffer = |size, usage| device.create_buffer(&wgpu::BufferDescriptor { label: Some("times"), size, usage, mapped_at_creation: false });
        Some(Self {
            times: device.create_query_set(&wgpu::QuerySetDescriptor { label: Some("times"), ty: wgpu::QueryType::Timestamp, count: 2 * PASSES as u32 }),
            resolved: buffer(STEP * PASSES as u64, wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC),
            slots: (0..4).map(|_| (buffer(BYTES, wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ), Arc::new(AtomicU8::new(FREE)))).collect(),
            ns_per_tick: queue.get_timestamp_period(),
            had: vec![Default::default(); 4],
            last: Default::default(),
        })
    }

    /// The last frame whose times are in.
    pub fn last(&mut self) -> FrameTime {
        for (slot, (buffer, state)) in self.slots.iter().enumerate() {
            if state.load(Ordering::Acquire) != READY {
                continue;
            }
            if let Ok(bytes) = buffer.get_mapped_range(..) {
                let (had, size) = self.had[slot];
                self.last.size = size;
                let ticks: &[u64] = bytemuck::cast_slice(&bytes);
                for pass in 0..PASSES {
                    let ms = ticks[2 * pass + 1].saturating_sub(ticks[2 * pass]) as f32 * self.ns_per_tick * 1e-6;
                    // Some drivers now and then give nonsense.
                    if !had[pass] {
                        self.last.ms[pass] = 0.0;
                    } else if ms < 10_000.0 {
                        self.last.ms[pass] = ms;
                    }
                }
            }
            buffer.unmap();
            state.store(FREE, Ordering::Release);
        }
        self.last
    }

    /// A slot for this frame, if one is free.
    pub fn begin(&mut self, had: [bool; PASSES], size: [u32; 2]) -> Option<usize> {
        let slot = self.slots.iter().position(|s| s.1.load(Ordering::Acquire) == FREE)?;
        self.had[slot] = (had, size);
        Some(slot)
    }

    /// The render pass that is `pass`; one of several has only its beginning or its end.
    pub fn of_pass(&self, pass: u32, begins: bool, ends: bool) -> wgpu::RenderPassTimestampWrites<'_> {
        wgpu::RenderPassTimestampWrites { query_set: &self.times, beginning_of_pass_write_index: begins.then_some(2 * pass), end_of_pass_write_index: ends.then_some(2 * pass + 1) }
    }

    /// After the passes, before the commands go off.
    pub fn collect(&self, enc: &mut wgpu::CommandEncoder, slot: usize) {
        for pass in (0..PASSES as u32).filter(|p| self.had[slot].0[*p as usize]) {
            enc.resolve_query_set(&self.times, 2 * pass..2 * pass + 2, &self.resolved, STEP * pass as u64);
            enc.copy_buffer_to_buffer(&self.resolved, STEP * pass as u64, &self.slots[slot].0, 16 * pass as u64, 16);
        }
    }

    /// After they have gone off.
    pub fn ask(&self, slot: usize) {
        let (buffer, state) = &self.slots[slot];
        let state = state.clone();
        state.store(WAITING, Ordering::Release);
        buffer.map_async(wgpu::MapMode::Read, .., move |r| state.store(if r.is_ok() { READY } else { FREE }, Ordering::Release));
    }
}
