//! The one search behind cultures and states: everybody spreads at once, and a cell goes to
//! whoever gets there first. The method is Azgaar's (Fantasy Map Generator, MIT); no code is
//! taken from it.

use crate::ground::{Ground, Step};
use crate::NOBODY;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Not decided by hand (in a list of locks, see `edits::paint_locks`).
pub const FREE: u16 = u16::MAX - 1;
pub const FAR: u32 = u32::MAX;

pub struct Rules<'a> {
    /// Hours for `(owner, from, to, step)` between two land cells.
    pub walk: &'a dyn Fn(u16, usize, usize, &Step) -> f64,
    /// For an owner at sea: hours to put to sea and land again, hours per km, longest hop in km.
    pub sail: &'a dyn Fn(u16) -> Sail,
    /// Nobody goes on after this many hours.
    pub limit_h: f64,
    /// May this owner go through this cell? `None` = all may everywhere.
    pub may_enter: Option<&'a dyn Fn(u16, usize) -> bool>,
}

#[derive(Clone, Copy, Debug)]
pub struct Sail {
    pub embark_h: f64,
    pub h_per_km: f64,
    pub hop_km: f64,
}

pub struct Spread {
    pub owner: Vec<u16>,
    /// Seconds.
    pub time: Vec<u32>,
}

/// Spread from `sources` (cell, owner). Whole seconds, ties to the lower cell: the same result
/// on every machine.
pub fn flood(ground: &Ground, sources: &[(usize, u16)], rules: &Rules) -> Spread {
    let n = ground.grid.n;
    let mut s = Spread { owner: vec![NOBODY; n], time: vec![FAR; n] };
    // Kilometres of water behind each front since it last touched land.
    let mut at_sea = vec![0f32; n];
    let mut heap = BinaryHeap::new();
    for &(a, o) in sources {
        if s.time[a] != 0 {
            s.time[a] = 0;
            s.owner[a] = o;
            heap.push(Reverse((0u32, a as u32)));
        }
    }
    let limit = (rules.limit_h * 3600.0).min(4.0e9) as u32;
    while let Some(Reverse((t, a))) = heap.pop() {
        let a = a as usize;
        if t > s.time[a] {
            continue;
        }
        let o = s.owner[a];
        for (b, step) in ground.around(a) {
            if rules.may_enter.is_some_and(|may| !may(o, b)) {
                continue;
            }
            let (from, to) = (ground.cells[a].is_land, ground.cells[b].is_land);
            let mut hop = 0.0;
            let hours = if from && to {
                (rules.walk)(o, a, b, step)
            } else {
                let sail = (rules.sail)(o);
                hop = at_sea[a] + step.km;
                if hop as f64 > sail.hop_km {
                    continue;
                }
                step.km as f64 * sail.h_per_km + if from || to { 0.5 * sail.embark_h } else { 0.0 }
            };
            let next = (t as f64 + hours * 3600.0).round();
            if next <= limit as f64 && (next as u32) < s.time[b] {
                s.time[b] = next as u32;
                s.owner[b] = o;
                at_sea[b] = if to { 0.0 } else { hop };
                heap.push(Reverse((next as u32, b as u32)));
            }
        }
    }
    s
}
