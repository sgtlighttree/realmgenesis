//! Trees, bushes and rocks on a tile, wherever no town keeps the ground for itself.

use crate::kit::id;
use crate::land::{vary, Climate, Dice, Land};
use crate::{Detail, Frame, Piece};
use glam::DVec3;
use rg_geo::TileId;

/// Places for trees along a tile's side: 9 m apart on an Earth, at most 17,000 on a tile.
const NEAR: u32 = 130;
/// The same for clumps, 29 m apart.
const FAR: u32 = 42;

/// A tree that grows there: model, size (a little random) and color.
pub fn tree(climate: Climate, dice: &mut Dice) -> (u32, [f32; 3], [u8; 4]) {
    use Climate::*;
    let r = dice.roll();
    let (model, tint) = match climate {
        Cold if r < 0.72 => (id::FIR, [58, 92, 66]),
        Cold if r < 0.9 => (id::PINE, [70, 104, 68]),
        Cold => (id::TALL_TREE, [138, 156, 82]),
        Mild if r < 0.52 => (id::ROUND_TREE, [104, 136, 62]),
        Mild if r < 0.84 => (id::TALL_TREE, [88, 124, 58]),
        Mild if r < 0.94 => (id::FIR, [62, 98, 62]),
        Mild => (id::BUSH, [112, 138, 70]),
        DrySummer if r < 0.3 => (id::CYPRESS, [66, 96, 58]),
        DrySummer if r < 0.55 => (id::PINE, [90, 118, 62]),
        DrySummer if r < 0.85 => (id::ROUND_TREE, [136, 148, 92]),
        DrySummer => (id::BUSH, [132, 138, 82]),
        Hot if r < 0.5 => (id::TALL_TREE, [62, 116, 54]),
        Hot if r < 0.8 => (id::ROUND_TREE, [80, 130, 54]),
        Hot => (id::PALM, [112, 148, 64]),
        Savanna if r < 0.7 => (id::ACACIA, [134, 144, 76]),
        Savanna if r < 0.95 => (id::BUSH, [150, 146, 84]),
        Savanna => (id::DEAD_TREE, [134, 120, 104]),
        Desert if r < 0.3 => (id::CACTUS, [96, 126, 82]),
        Desert if r < 0.6 => (id::BUSH, [156, 146, 96]),
        Desert if r < 0.65 => (id::DEAD_TREE, [134, 120, 104]),
        Desert => (id::ROCK, [188, 160, 124]),
        Bare if r < 0.6 => (id::ROCK, [142, 138, 130]),
        Bare => (id::BUSH, [120, 128, 82]),
    };
    let wide = dice.between(0.75, 1.2);
    let high = wide * dice.between(0.88, 1.16);
    (model, [wide as f32, wide as f32, high as f32], vary(tint, 0.13, dice))
}

fn clump(climate: Climate, dice: &mut Dice) -> (u32, [u8; 4]) {
    use Climate::*;
    let (model, tint) = match climate {
        Cold => (id::FAR_FIRS, [60, 94, 64]),
        Mild if dice.chance(0.15) => (id::FAR_FIRS, [64, 98, 62]),
        Mild => (id::FAR_TREES, [96, 130, 60]),
        DrySummer => (id::FAR_TREES, [122, 138, 80]),
        Hot => (id::FAR_TREES, [70, 122, 54]),
        Savanna | Desert | Bare => (id::FAR_DRY_TREES, [138, 144, 80]),
    };
    (model, vary(tint, 0.1, dice))
}

/// `taken` says where a town, its fields or a road lie. At most `most` pieces.
pub fn trees(tile: TileId, radius_m: f64, detail: Detail, land: &dyn Land, taken: &dyn Fn(DVec3) -> bool, most: usize) -> Vec<Piece> {
    let frame = Frame::of_tile(tile, radius_m);
    let (u0, v0, u1, v1) = tile.uv_bounds();
    let n = if detail == Detail::Near { NEAR } else { FAR };
    // Each tile rolls its own dice; clearings come from noise in space and go on across the edges.
    let mut dice = Dice::new((tile.x as u64) << 32 | tile.y as u64, 0x7ee5 + tile.face as u32);
    let mut out = Vec::new();
    for j in 0..n {
        for i in 0..n {
            // Rows are shifted by half a step, each place moves a little within its cell.
            let (a, b, keep) = (dice.between(-0.38, 0.38), dice.between(-0.38, 0.38), dice.roll());
            let mut own = Dice::new(dice.roll().to_bits(), i ^ j << 8);
            let x = ((i as f64 + 0.5 + 0.5 * (j % 2) as f64 + a) / n as f64).fract();
            let y = (j as f64 + 0.5 + b) / n as f64;
            let d = tile.face.uv_to_dir(u0 + (u1 - u0) * x, v0 + (v1 - v0) * y);
            let cover = land.woods(d) as f64;
            let p = d * radius_m;
            let gaps = rg_noise::gradient3(p / 170.0, 0x91a5) + 0.5 * rg_noise::gradient3(p / 55.0, 0x91a6);
            // A cover of 1 leaves hardly a gap, one of 0.3 makes groves, 0 still has a tree here and there.
            let stand = (cover * 1.9 - 0.45 + gaps * 1.1 * (1.0 - 0.6 * cover)).clamp(0.0, 1.0).max(0.012 * (1.0 + cover * 4.0));
            if keep >= stand || land.water(d) || taken(d) {
                continue;
            }
            let climate = land.climate(d);
            let (model, size, tint) = match detail {
                Detail::Near => tree(climate, &mut own),
                Detail::Far if stand < 0.1 => continue,
                Detail::Far => {
                    let (model, tint) = clump(climate, &mut own);
                    let s = own.between(0.85, 1.1) as f32;
                    (model, [s, s, s], tint)
                }
            };
            let at = frame.at(d);
            out.push(Piece {
                at: at.as_vec2().to_array(),
                ground_m: land.height_m(d) as f32,
                turn: own.between(0.0, std::f64::consts::TAU) as f32,
                size,
                model,
                tint,
            });
        }
    }
    // Too many together with a town: leave some out evenly.
    if out.len() > most {
        let all = out.len();
        out = out.into_iter().enumerate().filter(|(k, _)| k * most / all != (k + 1) * most / all).map(|(_, p)| p).collect();
    }
    out
}

