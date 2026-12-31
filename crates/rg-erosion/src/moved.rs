//! The uplift history of land that the author moved (`docs/design/move-land.md`): it is worked out where
//! the land was, and then goes with it, mountains, ages, rock and folds.

use crate::transient::{AgeParams, History, history};
use rg_geo::DetMath;
use rg_tectonics::grid::Grid;
use rg_tectonics::moved::{Moved, Step};
use rg_tectonics::plates::PlateModel;
use rg_tectonics::{TectonicSnapshot, TectonicsParams};

/// [`history`] of a world with moved land.
pub fn moved_history(tp: &TectonicsParams, grid: &Grid, snap: &TectonicSnapshot, moved: &Moved, pm: &PlateModel, p: &AgeParams) -> History {
    let was = TectonicSnapshot { height_m: moved.height_m.clone(), crust: moved.crust.clone(), untouched_m: None, moved: None, ..snap.clone() };
    let ocean: Vec<bool> = grid.node_sample.iter().map(|&s| was.height_m.data[s as usize] <= 0.0).collect();
    let (mut hist, _) = history(tp, grid, &was, pm, &ocean, p);
    let mut land: Vec<bool> = ocean.iter().map(|&o| !o).collect();
    moved.steps.steps.iter().for_each(|s| set_down(s, &mut hist, &mut land));
    hist
}

/// One move. `land`: where there is any, before and then after it.
fn set_down(step: &Step, hist: &mut History, land: &mut [bool]) {
    // Where it lay is sea now. What this leaves behind there is never read again.
    step.bare.iter().filter(|b| b.1 >= 1.0).for_each(|b| land[b.0 as usize] = false);
    // How much of a node is the moved land's: all, unless other land is there too.
    let shares: Vec<f64> = step.land.iter().map(|s| if land[s.node as usize] { s.share as f64 } else { 1.0 }).collect();
    let numbers = |field: &mut Vec<f32>| {
        let old = field.clone();
        for (s, share) in step.land.iter().zip(&shares) {
            let to = &mut field[s.node as usize];
            *to += ((s.read(&|a| old[a] as f64) - *to as f64) * share) as f32;
        }
    };
    hist.uplift.iter_mut().for_each(numbers);
    let old = hist.start_m.clone();
    for (s, share) in step.land.iter().zip(&shares) {
        let to = &mut hist.start_m[s.node as usize];
        *to += (s.read(&|a| old[a]) - *to) * share;
    }
    // Rock differs by factors, so it is mixed that way.
    let old = hist.softness.clone();
    for (s, share) in step.land.iter().zip(&shares) {
        let to = &mut hist.softness[s.node as usize];
        *to = (to.ln_det() * (1.0 - share) + s.read(&|a| old[a].ln_det()) * share).exp_det();
    }
    let old = hist.grain.clone();
    for (s, share) in step.land.iter().zip(&shares) {
        let to = &mut hist.grain[s.node as usize];
        for k in [0, 2] {
            let strong = s.read(&|a| old[a][k] as f64) * share;
            let left = to[k] as f64 * (1.0 - share);
            // The place across a belt is a distance: it can't be mixed, so the stronger belt decides.
            if strong >= left {
                to[k + 1] = (s.read(&|a| old[a][k + 1] as f64) * s.grown as f64) as f32;
            }
            to[k] = (strong + left) as f32;
        }
    }
    step.land.iter().for_each(|s| land[s.node as usize] = true);
}
