//! The planet in the look of a drawn map (`docs/design/map-looks.md`), live on the globe and on maps:
//! the colors, coasts and paper come from the renderer (`rg_render::paper`), names and lines from
//! `ui::people`. The finished map (`finished_maps.rs`) is the careful version of the same look.

use rg_pipeline::close_up::CloseUp;
use rg_pipeline::looks::Look;
use rg_render::{DrawnLook, TINTS};

/// Looks are made for a page, measured in points of 1/72 inch. Points of a screen are smaller, and
/// it is looked at from further away.
pub const LARGER: f64 = 1.3;

/// How much the ground is exaggerated for the light on it.
const RELIEF: f32 = 9.0;

pub fn for_renderer(l: &Look) -> DrawnLook {
    let wide = |points: f64| (points * LARGER) as f32;
    let tints = |of: &[(f64, [u8; 3])]| of.iter().take(TINTS).map(|t| (t.0 as f32, t.1)).collect();
    let grid = l.degrees.as_ref().map_or(l.frame_ink, |d| d.color);
    DrawnLook {
        paper: l.paper,
        age: l.age as f32,
        land: l.land,
        heights: tints(&l.heights),
        sea: l.sea,
        depths: tints(&l.depths),
        lake: l.lake,
        relief: RELIEF,
        coast: (l.coast.color, wide(l.coast.width)),
        ripples: (l.ripples, wide(l.ripple_step), l.ripple),
        shore: l.shore.map(|(c, strength)| (c, strength as f32)),
        grid,
    }
}

/// The colors of a close-up in this look, RGBA8.
pub fn colours_of(c: &CloseUp, l: &Look) -> Vec<u8> {
    // Those that hold from their height upward, or from their depth downward.
    let land = |h: f64| l.heights.iter().take(TINTS).rfind(|t| h >= t.0).map_or(l.land, |t| t.1);
    let sea = |h: f64| l.depths.iter().take(TINTS).rfind(|t| h <= t.0).map_or(l.sea, |t| t.1);
    (0..c.height_m.len())
        .flat_map(|i| {
            let h = c.height_m[i] as f64;
            let [r, g, b] = if c.is_fjord(i) {
                l.sea
            } else if c.is_sea(i) {
                sea(h)
            } else if c.is_lake(i) {
                l.lake
            } else {
                land(h)
            };
            [r, g, b, 0]
        })
        .collect()
}
