//! What a year's weather comes to. The shader needs warmth and rain by month only for a few
//! questions: how warm the warmest month is, how much it rains in summer. Asked in every pixel of
//! every frame that took most of the graphics card's time (Matt's M1, 2026-12-28: 3 to 6 frames per
//! second), so they are answered once, on a grid `FINER` times as fine as the climate's, and the
//! shader only fits the answers to the ground's height.

use crate::ClimateImage;

/// Between the climate's cells every month changes evenly, but the warmest of them doesn't.
const FINER: usize = 4;
/// Images after each other.
pub const LAYERS: usize = 4;
/// How much higher than the climate's the ground is, m, where the drought is worked out; as
/// `drought_at` in planet.wgsl.
const STEPS: [f32; 5] = [0.0, -1200.0, 1200.0, 2800.0, 5000.0];

pub struct Years {
    pub width: u32,
    pub height: u32,
    /// Half floats.
    /// 1. °C: the mean, the warmest and the coldest month, the fourth warmest.
    /// 2. mm of rain from April to September and in the other half; the height it is for, m; drought there.
    /// 3. mm in the driest month of each half, in the wettest of each.
    /// 4. Drought at the other `STEPS`.
    pub data: Vec<[u16; 4]>,
}

pub fn years(img: &ClimateImage) -> Years {
    let (w, h) = (img.width as usize, img.height as usize);
    // One pixel is what an empty renderer has.
    let finer = if w > 1 { FINER } else { 1 };
    let (nw, nh) = (w * finer, h * finer);
    let mut layers: [Vec<[u16; 4]>; LAYERS] = std::array::from_fn(|_| vec![[0; 4]; nw * nh]);
    let workers = if cfg!(target_arch = "wasm32") { 1 } else { std::thread::available_parallelism().map_or(1, |n| n.get()) };
    let share = nh.div_ceil(workers);
    let [a, b, c, d] = &mut layers;
    let parts = a.chunks_mut(share * nw).zip(b.chunks_mut(share * nw)).zip(c.chunks_mut(share * nw)).zip(d.chunks_mut(share * nw));
    let work = |k: usize, mut out: [&mut [[u16; 4]]; LAYERS]| {
        for i in 0..out[0].len() {
            let (x, y) = (i % nw, k * share + i / nw);
            let year = year(img, (x as f32 + 0.5) / finer as f32 - 0.5, (y as f32 + 0.5) / finer as f32 - 0.5);
            for (image, v) in out.iter_mut().zip(year) {
                image[i] = v.map(|x| half::f16::from_f32(x).to_bits());
            }
        }
    };
    if workers == 1 {
        parts.enumerate().for_each(|(k, (((a, b), c), d))| work(k, [a, b, c, d]));
    } else {
        let priority = rg_geo::Priority::here();
        std::thread::scope(|s| {
            for (k, (((a, b), c), d)) in parts.enumerate() {
                let work = &work;
                s.spawn(move || {
                    priority.take_on();
                    work(k, [a, b, c, d])
                });
            }
        });
    }
    Years { width: nw as u32, height: nh as u32, data: layers.concat() }
}

/// The year at a place between the climate's cells.
fn year(img: &ClimateImage, x: f32, y: f32) -> [[f32; 4]; LAYERS] {
    let (w, h) = (img.width as usize, img.height as usize);
    let (fx, fy) = (x - x.floor(), y - y.floor());
    let (x0, y0) = (x.floor() as i64, y.floor() as i64);
    let mut got = [[0.0f32; 4]; 7];
    for (dx, dy, share) in [(0, 0, (1.0 - fx) * (1.0 - fy)), (1, 0, fx * (1.0 - fy)), (0, 1, (1.0 - fx) * fy), (1, 1, fx * fy)] {
        let cell = (y0 + dy).clamp(0, h as i64 - 1) as usize * w + (x0 + dx).rem_euclid(w as i64) as usize;
        for (k, sum) in got.iter_mut().enumerate() {
            for (sum, v) in sum.iter_mut().zip(img.data[k * w * h + cell]) {
                *sum += v * share;
            }
        }
    }
    let t: [f32; 12] = std::array::from_fn(|m| got[m / 4][m % 4]);
    let p: [f32; 12] = std::array::from_fn(|m| got[3 + m / 4][m % 4].max(0.0));
    let mut warm = t;
    warm.sort_by(|a, b| b.total_cmp(a));
    let half = |april: bool| p.iter().enumerate().filter(move |(m, _)| (3..=8).contains(m) == april).map(|(_, p)| *p);
    let sum = [half(true).sum::<f32>(), half(false).sum::<f32>()];
    let least = |april| half(april).fold(f32::MAX, f32::min);
    let most = |april| half(april).fold(0.0, f32::max);
    // As `at_height` in planet.wgsl.
    let [lapse, rain, wet] = img.rule;
    let grows = rain * (1.0 - (sum[0] + sum[1]) / wet.max(1.0)).max(0.0);
    let drought = STEPS.map(|up| {
        let more = (grows * up.clamp(-2000.0, 2000.0)).exp();
        t.iter().zip(p).map(|(t, p)| (t - lapse * up, p * more)).map(|(t, p)| ((2.0 * t - p) / (t.max(5.0) + 10.0)).clamp(0.0, 1.0)).sum::<f32>() / 12.0
    });
    [
        [t.iter().sum::<f32>() / 12.0, warm[0], warm[11], warm[3]],
        [sum[0], sum[1], got[6][0], drought[0]],
        [least(true), least(false), most(true), most(false)],
        [drought[1], drought[2], drought[3], drought[4]],
    ]
}
