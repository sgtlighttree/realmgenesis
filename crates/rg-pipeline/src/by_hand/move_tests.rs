//! Landmasses moved by hand, through everything a real world goes through, but coarse.

use super::*;
use crate::{WorldParams, generate};
use rg_tectonics::by_hand::landmass::find;
use rg_tectonics::mask::{Stroke, StrokeOp};

fn params() -> WorldParams {
    let mut p = WorldParams::default();
    (p.tectonics.seed, p.tectonics.res, p.erosion.canonical_res) = (1, 96, 96);
    p
}

fn grid() -> Grid {
    Grid::new(96)
}

fn heights(w: &World, grid: &Grid) -> Vec<f32> {
    grid.dir.iter().map(|&d| w.tectonics.height_m.sample(d)).collect()
}

fn move_of(w: &World, at: DVec3, to: DVec3, turn_deg: f64, size: f64) -> Move {
    let f = find(&w.tectonics.height_m, at, w.params.tectonics.radius_m).unwrap();
    Move { land: f.land, from: f.middle, to, turn_deg, size }
}

/// The land nearest to a place. The middle of a landmass can be a bay.
fn land_near(w: &World, d: DVec3) -> DVec3 {
    let grid = grid();
    let far = |a: &DVec3| -a.dot(d);
    let inland = |a: usize| std::iter::once(&(a as u32)).chain(grid.neighbors(a)).all(|&b| w.tectonics.height_m.sample(grid.dir[b as usize]) > 0.0);
    (0..grid.n).filter(|&a| inland(a)).map(|a| grid.dir[a]).min_by(|a, b| far(a).total_cmp(&far(b))).unwrap()
}

fn with(mut p: WorldParams, m: &Move) -> WorldParams {
    p.tectonics.by_hand.add(Shape::Move(m.clone()), p.tectonics.seed).unwrap();
    p
}

/// World 1's northern continent, and a free place in the ocean west of it.
fn places() -> (DVec3, DVec3) {
    (rg_tectonics::mask::dir_of(45.0, 30.0), rg_tectonics::mask::dir_of(12.0, -45.0))
}

/// Land that stands in both worlds, on landmasses with the same coast: the largest change, m.
fn change_elsewhere(grid: &Grid, a: &[f32], b: &[f32]) -> (usize, f32) {
    let land: Vec<bool> = b.iter().map(|h| *h > 0.0).collect();
    let (piece, km2) = landmass::pieces(grid, &land, 6.371e6);
    let mut same = vec![true; km2.len()];
    (0..grid.n).filter(|&k| land[k]).for_each(|k| same[piece[k] as usize] &= a[k] > 0.0);
    let there: Vec<f32> = (0..grid.n).filter(|&k| land[k] && same[piece[k] as usize]).map(|k| (a[k] - b[k]).abs()).collect();
    (there.len(), there.into_iter().fold(0.0, f32::max))
}

#[test]
fn a_continent_goes_elsewhere_and_leaves_open_sea() {
    let grid = grid();
    let plain = generate(&params());
    let (at, to) = places();
    let mut m = move_of(&plain, at, to, 40.0, 1.0);
    // Something drawn on it before, and a coast painted after.
    let mut p = params();
    p.tectonics.by_hand.add(Shape::Relief(Relief { kind: ReliefKind::Plateau, path: vec![m.from], width_km: 700.0, height_m: 2500.0, age: Age::Young }), 1).unwrap();
    m.size = 1.2;
    let p = with(p, &m);
    let w = generate(&p);
    assert!(w.tectonics.moved.is_none() && w.tectonics.not_moved.is_empty());
    let (was, is) = (heights(&plain, &grid), heights(&w, &grid));

    let (inside, way) = (m.land.open(), landmass::Way::of(&m));
    let old: Vec<usize> = (0..grid.n).filter(|&a| was[a] > 0.0 && inside.holds(grid.dir[a])).collect();
    assert!(old.len() > 500);
    // Its place is deep sea like the rest: no shelf, no bank.
    let mut left: Vec<f32> = old.iter().map(|&a| is[a]).filter(|h| *h <= 0.0).collect();
    left.sort_by(f32::total_cmp);
    assert!(left.len() > old.len() * 9 / 10 && left[left.len() / 2] < -3000.0, "{} of {} are sea, median {:.0} m", left.len(), old.len(), left[left.len() / 2]);
    // Where it went there is land.
    let there = old.iter().filter(|&&a| w.tectonics.height_m.sample(way.there(grid.dir[a])) > 0.0).count();
    assert!(there > old.len() * 9 / 10, "{there} of {} arrived", old.len());
    // The plateau went along.
    let stands = reached(&w)[0].1.unwrap();
    assert!((stands / 2500.0 - 1.0).abs() < 0.25, "stands at {stands:.0} m");
    // Other continents don't notice.
    let (n, most) = change_elsewhere(&grid, &was, &is);
    assert!(n > 5000 && most < 5.0, "{n} cells, most {most} m");

    let file = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
    assert_eq!(file.params.tectonics.by_hand, p.tectonics.by_hand);

    // Switched off, and on a world of another seed: as if it had never been.
    let mut off = p.clone();
    off.tectonics.by_hand.edits.iter_mut().for_each(|e| e.enabled = false);
    assert_eq!(generate(&off).tectonics.height_m.data, plain.tectonics.height_m.data);
    let mut other = params();
    other.tectonics.seed = 2;
    let without = generate(&other);
    other.tectonics.by_hand = p.tectonics.by_hand.clone();
    assert_eq!(generate(&other).tectonics.height_m.data, without.tectonics.height_m.data);
}

/// Onto another continent and on from there: what a second move takes is what stood there after the
/// first, and nothing is left behind.
#[test]
fn moves_stack() {
    let grid = grid();
    let plain = generate(&params());
    let (at, to) = places();
    let first = move_of(&plain, at, to, 0.0, 1.0);
    let p = with(params(), &first);
    let once = generate(&p);
    let back = move_of(&once, land_near(&once, to), first.from, 0.0, 1.0);
    let twice = generate(&with(p.clone(), &back));
    let (was, is) = (heights(&plain, &grid), heights(&twice, &grid));
    let land = |h: &[f32]| (0..grid.n).filter(|&a| h[a] > 0.0).count() as f64;
    assert!((land(&is) / land(&was) - 1.0).abs() < 0.03, "{} cells of land, {} before", land(&is), land(&was));
    // There and back again, some of the coast is a cell off; nearly all of it isn't.
    let off = (0..grid.n).filter(|&a| (was[a] > 0.0) != (is[a] > 0.0)).count() as f64;
    assert!(off < 0.06 * land(&was), "{off} cells changed between land and sea");
    // A move of land that isn't there (any more) is left out, and said.
    let gone = generate(&with(p, &first));
    assert_eq!(gone.tectonics.not_moved, [(2, rg_tectonics::moved::Refused::NoLand)]);
    assert_eq!(gone.tectonics.height_m.data, once.tectonics.height_m.data);
}

#[test]
fn a_supercontinent_moves_and_lands_on_others() {
    let grid = grid();
    let mut p = params();
    p.tectonics.land_fraction = 0.6;
    let plain = generate(&p);
    let h = heights(&plain, &grid);
    let land: Vec<bool> = h.iter().map(|h| *h > 0.0).collect();
    let (piece, km2) = landmass::pieces(&grid, &land, 6.371e6);
    let largest = (1..km2.len()).max_by(|&a, &b| km2[a].total_cmp(&km2[b])).unwrap();
    let at = grid.dir[(0..grid.n).find(|&a| piece[a] as usize == largest).unwrap()];
    for (to, size) in [(-at, 1.0), (DVec3::Z, 2.0)] {
        let w = generate(&with(p.clone(), &move_of(&plain, at, to, 130.0, size)));
        let h = heights(&w, &grid);
        assert!(h.iter().all(|h| h.is_finite() && (-12_000.0..9_500.0).contains(h)));
        assert!(h.iter().any(|h| *h > 0.0) && h.iter().any(|h| *h < 0.0));
        assert_eq!(pits(&w, &grid), 0);
    }
}

fn pits(w: &World, grid: &Grid) -> usize {
    let h = |a: usize| w.tectonics.height_m.data[grid.node_sample[a] as usize];
    let hy = w.hydrology.as_ref().unwrap();
    (0..grid.n).filter(|&a| h(a) > 0.0 && hy.lake_depth_m.sample(grid.dir[a]) <= 0.0 && grid.neighbors(a).iter().all(|&b| h(b as usize) >= h(a))).count()
}

/// The same land at a finer preset, and coasts painted on it after the move.
#[test]
fn finer_presets_and_painted_coasts_follow() {
    let grid = grid();
    let plain = generate(&params());
    let (at, to) = places();
    let m = move_of(&plain, at, to, 90.0, 1.0);
    let mut p = with(params(), &m);
    let coarse = generate(&p);
    p.tectonics.res = 192;
    let fine = generate(&p);
    let (a, b) = (heights(&coarse, &grid), heights(&fine, &grid));
    let off = (0..grid.n).filter(|&k| (a[k] > 0.0) != (b[k] > 0.0)).count();
    let land = a.iter().filter(|h| **h > 0.0).count();
    assert!(off * 20 < land, "{off} of {land} cells differ");

    // Water painted over its middle.
    let middle = land_near(&coarse, to);
    p.tectonics.res = 96;
    p.tectonics.conditioning.strict = true;
    p.tectonics.conditioning.strokes.push(Stroke { seed: Some(1), after: p.tectonics.by_hand.last_move(1), ..Stroke::new(vec![middle], 500.0, StrokeOp::Sea) });
    let painted = generate(&p);
    assert!(painted.tectonics.height_m.sample(middle) < 0.0);
    let file = crate::file::from_file(&crate::file::to_file(&painted)).unwrap();
    assert!(file.params.tectonics.conditioning.strokes[0].after.is_some());
    assert_eq!(file.params.tectonics.conditioning.strokes, p.tectonics.conditioning.strokes);
}
