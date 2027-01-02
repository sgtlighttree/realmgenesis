//! Where large rivers meet the sea. They have built low land out into it, they split into arms on
//! the last flat stretch, and their mud drifts on in the water. The new land is part of the
//! close-up when it is made; arms and mud are worked out when it is drawn.

use crate::close_up::{CloseUp, Water};
use crate::meanders::Place;
use rg_geo::DetMath;
use glam::DVec3;
use rg_noise::{gradient3, salt};
use rg_tectonics::util::smoothstep;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Smaller rivers build no land and don't split, km² of land above them.
const LEAST_KM2: f32 = 12_000.0;
/// How far the new land reaches out, km per root of the river's land, at least and at most. The coast of
/// the planet stays recognisable.
const LOBE_KM: (f64, f64, f64) = (0.013, 1.5, 14.0);
/// Deeper sea isn't filled, m.
const DEEPEST_M: f32 = 70.0;
/// How far from the sea a river splits, likewise.
const FAN_KM: (f64, f64, f64) = (0.05, 4.0, 45.0);
/// The plain behind the coast that the river has built up and levelled rises so much, m per km. Ground
/// that was below the first height is part of it, above the second it is hills.
const PLAIN_RISES: f64 = 0.13;
const HILLS_M: (f64, f64) = (24.0, 48.0);
/// Ground this much higher than the river holds its arms, m.
const LOW_M: f32 = 9.0;
/// How far mud drifts, likewise.
const MUD_KM: (f64, f64, f64) = (0.035, 2.0, 40.0);
const MUDDY_LEAST_KM2: f32 = 1_500.0;

fn km(of: (f64, f64, f64), area_km2: f32) -> f64 {
    (of.0 * (area_km2 as f64).sqrt()).clamp(of.1, of.2)
}

impl CloseUp {
    fn open_sea(&self, i: usize) -> bool {
        self.water[i] == Water::Sea
    }

    fn around(&self, i: usize) -> impl Iterator<Item = usize> + use<> {
        let n = self.window.n as i64;
        let (x, y) = (i as i64 % n, i as i64 / n);
        (0..9).filter(|k| *k != 4).map(move |k| (x + k % 3 - 1, y + k / 3 - 1)).filter(move |(u, v)| (0..n).contains(u) && (0..n).contains(v)).map(move |(u, v)| (v * n + u) as usize)
    }

    /// The last sample on land of each river that ends in the open sea, the largest first.
    fn mouths(&self, least_km2: f32) -> Vec<usize> {
        let mouth = |i: &usize| self.drainage_km2[*i] >= least_km2 && !self.is_sea(*i) && self.open_sea(self.receiver[*i] as usize);
        let mut all: Vec<usize> = (0..self.receiver.len()).filter(mouth).collect();
        all.sort_by(|&a, &b| self.drainage_km2[b].total_cmp(&self.drainage_km2[a]).then(a.cmp(&b)));
        all
    }

    /// The land that large rivers have built out into shallow sea.
    pub(crate) fn build_deltas(&mut self, seed: u64) {
        let (n, cell_km) = (self.window.n, self.window.cell_m() / 1000.0);
        let at = |i: usize| ((i % n) as f64, (i / n) as f64);
        let mut built: Vec<(Place, f64)> = Vec::new();
        for mouth in self.mouths(LEAST_KM2) {
            let (first, area) = (self.receiver[mouth] as usize, self.drainage_km2[mouth]);
            let (reach, (x0, y0)) = (km(LOBE_KM, area) / cell_km, at(first));
            if !self.open_sea(first) {
                continue; // a larger river has built land there
            }
            // Where the window fades into the planet, the coast stays the planet's.
            let clear = self.band_m / 1000.0 / cell_km + 2.0 * reach;
            if (self.window.from_edge(first) as f64) < clear || built.iter().any(|(b, far)| (b.0 - x0).hypot_det(b.1 - y0) < reach + far) {
                continue;
            }
            built.push(((x0, y0), reach));
            self.level_plain((x0, y0), km(FAN_KM, area) / cell_km, seed);
            let r = (2.2 * reach) as i64 + 1;
            let near: Vec<usize> = (-r..=r).flat_map(|dy| (-r..=r).map(move |dx| (dx, dy))).map(|(dx, dy)| ((y0 as i64 + dy) * n as i64 + x0 as i64 + dx) as usize).filter(|&i| self.open_sea(i)).collect();
            let far = |i: usize| (at(i).0 - x0).hypot_det(at(i).1 - y0);
            // Out: to where most of the sea is.
            let (sx, sy) = near.iter().filter(|&&i| far(i) < 1.5 * reach).fold((0.0, 0.0), |s, &i| (s.0 + at(i).0 - x0, s.1 + at(i).1 - y0));
            let long = sx.hypot_det(sy).max(1e-9);
            let (ox, oy) = (sx / long, sy / long);
            // Its edge reaches further out along the arms than between them.
            let edge = |i: usize| {
                let d = self.window.dir(at(i).0, at(i).1) * (self.window.radius_m / 1000.0 / cell_km);
                let lobes = gradient3(d / (0.55 * reach), salt(seed, 0xDE17)) + 0.5 * gradient3(d / (0.2 * reach), salt(seed, 0xDE18));
                let ahead = ((at(i).0 - x0) * ox + (at(i).1 - y0) * oy) / far(i).max(1.0);
                reach * (0.62 + 0.25 * ahead + 0.75 * lobes).max(0.12)
            };
            let mut new: Vec<(usize, f32)> = near
                .iter()
                .filter_map(|&i| {
                    let past = far(i) - edge(i);
                    if past < 0.0 && self.height_m[i] > -DEEPEST_M {
                        return Some((i, 0.75 + 0.75 * (1.0 - far(i) / (1.5 * reach)).max(0.0) as f32));
                    }
                    // Before it the sea is shallow: that is the rest of what it brought.
                    let floor = -1.0 - (past.max(0.0) * cell_km * 5.0) as f32;
                    (past < 1.2 * reach && self.height_m[i] > -DEEPEST_M && floor > self.height_m[i]).then_some((i, floor))
                })
                .collect();
            // No ponds of a sample or two.
            let mut land: std::collections::BTreeSet<usize> = new.iter().filter(|c| c.1 > 0.0).map(|c| c.0).collect();
            for _ in 0..2 {
                let holes: Vec<usize> = near.iter().copied().filter(|&i| !land.contains(&i) && self.around(i).filter(|j| land.contains(j) || !self.is_sea(*j)).count() >= 6).collect();
                new.retain(|c| !holes.contains(&c.0));
                new.extend(holes.iter().map(|&i| (i, 0.75)));
                land.extend(holes);
            }
            for &(i, h) in &new {
                self.height_m[i] = h;
                if h > 0.0 {
                    self.water[i] = Water::None;
                }
            }
            // The river goes on through it, straight out with a few turns.
            let mut course = vec![first];
            let mut i = first;
            let mut turn = 0.0;
            while !self.is_sea(i) {
                let d = self.window.dir(at(i).0, at(i).1) * (self.window.radius_m / 1000.0 / cell_km);
                turn = 0.8 * turn + 0.5 * gradient3(d / 9.0, salt(seed, 0xDE19));
                let (tx, ty) = (ox - turn * oy, oy + turn * ox);
                let ahead = |j: usize| ((at(j).0 - at(i).0) * tx + (at(j).1 - at(i).1) * ty) / (at(j).0 - at(i).0).hypot_det(at(j).1 - at(i).1);
                // Always further out, so it can't go round in circles.
                let out = |j: usize| (at(j).0 - x0) * ox + (at(j).1 - y0) * oy;
                let on = self.around(i).filter(|&j| out(j) > out(i) + 0.1 && self.height_m[j] < 2.0 && !self.is_lake(j)).max_by(|&a, &b| ahead(a).total_cmp(&ahead(b)));
                (self.height_m[i], self.receiver[i], self.drainage_km2[i]) = (0.5, on.unwrap_or(i) as u32, area);
                match on {
                    Some(j) => {
                        course.push(j);
                        i = j;
                    }
                    None => break,
                }
            }
            // It builds banks beside itself, up to a little before its mouth.
            let wide = crate::close_up::RiverPoint::new(DVec3::X, 0.0, area).width_m as f64 / 1000.0 / cell_km;
            let end = at(course[course.len() - 1]);
            for (k, &at_river) in course.iter().enumerate() {
                // Thinner towards the end, which stays open.
                let left = (course.len() - k) as f64;
                let d = self.window.dir(at(at_river).0, at(at_river).1) * (self.window.radius_m / 1000.0 / cell_km);
                let uneven = 1.0 + 1.2 * gradient3(d / (2.0 * wide + 3.0), salt(seed, 0xDE1C));
                let wide = 0.5 * wide + 1.0 + (0.7 * wide + 1.5) * uneven * (left / (3.0 * wide + 4.0)).min(1.0);
                let r = wide as i64 + 1;
                for (dx, dy) in (-r..=r).flat_map(|dy| (-r..=r).map(move |dx| (dx, dy))).filter(|(dx, dy)| ((dx * dx + dy * dy) as f64) < wide * wide) {
                    let i = (at_river as i64 + dy * n as i64 + dx) as usize;
                    let open = (at(i).0 - end.0).hypot_det(at(i).1 - end.1) < 2.5 + 0.7 * wide || (at(i).0 - end.0) * ox + (at(i).1 - end.1) * oy > 0.0;
                    if !open && self.open_sea(i) && self.height_m[i] > -DEEPEST_M {
                        (self.height_m[i], self.water[i]) = (0.75, Water::None);
                        land.insert(i);
                    }
                }
            }
            // Water that all this has cut off becomes land, too, unless it is a real lagoon.
            for i in self.cut_off(&near, (0.05 * reach * reach) as usize + 12) {
                (self.height_m[i], self.water[i]) = (0.6, Water::None);
                land.insert(i);
            }
            // The rest of the new land drains to the nearest sea and rises a little from there.
            let mut wet: Vec<usize> = near.iter().copied().filter(|&i| self.is_sea(i)).collect();
            let mut dry: std::collections::BTreeSet<usize> = land.iter().copied().filter(|i| !course.contains(i)).collect();
            for &i in &dry {
                (self.receiver[i], self.drainage_km2[i]) = (i as u32, (cell_km * cell_km) as f32);
            }
            let mut height = 0.4;
            while !wet.is_empty() {
                let mut next = Vec::new();
                for &i in &wet {
                    for j in self.around(i).filter(|j| dry.remove(j)) {
                        (self.receiver[j], self.height_m[j]) = (i as u32, height);
                        next.push(j);
                    }
                }
                height = (height + 0.08f32).min(1.6);
                wet = next;
            }
            // Smaller rivers that ended there run on through it.
            let ended: Vec<usize> = near.iter().flat_map(|&i| self.around(i)).filter(|&j| !land.contains(&j) && !self.is_sea(j) && land.contains(&(self.receiver[j] as usize)) && j != mouth).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
            for j in ended.into_iter().chain([mouth]) {
                let more = if j == mouth { 0.0 } else { self.drainage_km2[j] };
                let (mut from, mut k) = (j, self.receiver[j] as usize);
                while land.contains(&k) {
                    self.drainage_km2[k] += more;
                    // Never uphill onto the new land.
                    self.height_m[k] = self.height_m[k].min(self.height_m[from]);
                    let next = self.receiver[k] as usize;
                    if next == k {
                        break;
                    }
                    (from, k) = (k, next);
                }
            }
        }
    }

    /// The samples among `near` in pieces of sea with fewer than `least` of them that go on nowhere else.
    fn cut_off(&self, near: &[usize], least: usize) -> Vec<usize> {
        let mut seen = std::collections::BTreeSet::new();
        let mut out = Vec::new();
        for &start in near {
            if !self.open_sea(start) || !seen.insert(start) {
                continue;
            }
            let (mut piece, mut k) = (vec![start], 0);
            // (Side by side only: water doesn't pass where two corners meet.)
            while k < piece.len() {
                let i = piece[k];
                let beside = |j: &usize| j % self.window.n == i % self.window.n || j / self.window.n == i / self.window.n;
                let next: Vec<usize> = self.around(i).filter(beside).filter(|&j| self.open_sea(j) && !seen.contains(&j)).collect();
                seen.extend(&next);
                piece.extend(next);
                k += 1;
            }
            if piece.len() < least {
                out.extend(piece);
            }
        }
        out
    }

    /// Low ground within `reach` of a mouth becomes flat.
    fn level_plain(&mut self, mouth: Place, reach: f64, seed: u64) {
        let (n, cell_km) = (self.window.n, self.window.cell_m() / 1000.0);
        let r = (1.3 * reach) as i64 + 1;
        let range = |v: f64| (v as i64 - r).max(0) as usize..=((v as i64 + r) as usize).min(n - 1);
        let mut changed = Vec::new();
        for i in range(mouth.1).flat_map(|y| range(mouth.0).map(move |x| y * n + x)) {
            if self.is_sea(i) || self.is_lake(i) {
                continue;
            }
            let (x, y) = ((i % n) as f64, (i / n) as f64);
            let far = (x - mouth.0).hypot_det(y - mouth.1);
            let d = self.window.dir(x, y) * (self.window.radius_m / 1000.0 / cell_km);
            let uneven = gradient3(d / (0.35 * reach), salt(seed, 0xDE1A));
            let own = self.height_m[i] as f64;
            // Nothing changes where the window fades into the planet.
            let clear = (self.window.from_edge(i) as f64 * self.window.cell_m() / self.band_m.max(1.0) - 1.0).clamp(0.0, 1.0);
            let much = clear * smoothstep(1.0, 0.72, far / reach + 0.35 * uneven) * smoothstep(HILLS_M.1, HILLS_M.0, own);
            // Old banks stand a little over it.
            let banks = 0.7 + 0.9 * gradient3(d / 5.0, salt(seed, 0xDE1B)).max(-0.5);
            let plain = 0.6 + PLAIN_RISES * far * cell_km + banks.max(0.0);
            if much > 0.0 && own > plain {
                self.height_m[i] = (own + (plain - own) * much) as f32;
                changed.push(i);
            }
        }
        // Water still runs down.
        for mut i in changed {
            loop {
                let next = self.receiver[i] as usize;
                if next == i || self.is_sea(next) || self.is_lake(next) || self.height_m[next] <= self.height_m[i] {
                    break;
                }
                self.height_m[next] = self.height_m[i];
                i = next;
            }
        }
    }

    /// The arms of a river that ends in the open sea: where it splits (point of `line`) and how much
    /// water each arm takes, as a share of what the river itself keeps (at most 1). `in_water`: whether a place is in a river already.
    /// An arm that never gets `least_away` samples from its river is only a ragged bank: it is left out.
    pub(crate) fn arms(&self, line: &[Place], area_km2: f32, least_away: f64, in_water: &dyn Fn(Place) -> bool) -> Vec<(usize, Vec<Place>, f32)> {
        let (n, cell_km) = (self.window.n, self.window.cell_m() / 1000.0);
        let sample = |p: Place| (p.1.round().max(0.0) as usize).min(n - 1) * n + (p.0.round().max(0.0) as usize).min(n - 1);
        let last = line.len() - 1;
        if area_km2 < LEAST_KM2 || !self.open_sea(sample(line[last])) {
            return Vec::new();
        }
        let reach = km(FAN_KM, area_km2) / cell_km;
        let mouth = line[last];
        let far = |p: Place| (p.0 - mouth.0).hypot_det(p.1 - mouth.1);
        let low = |i: usize| self.height_m[i] < LOW_M && !self.is_lake(i);
        // As far up as it is flat enough.
        let mut apex = last;
        while apex > 1 && far(line[apex - 1]) < reach && low(sample(line[apex - 1])) {
            apex -= 1;
        }
        let long = far(line[apex]);
        if long * cell_km < 0.6 * FAN_KM.1 {
            return Vec::new();
        }
        let chance = |p: Place, k: u32| (0.5 + 1.2 * gradient3(self.window.dir(p.0, p.1) * (self.window.radius_m / 7_300.0), 0xDE20 + k)).clamp(0.0, 1.0);
        let away = |p: &Place| line.iter().map(|q| (q.0 - p.0).hypot_det(q.1 - p.1)).fold(f64::MAX, f64::min);
        let mut arms: Vec<(usize, Vec<Place>, f32)> = Vec::new();
        // Along the way down it splits a few times, to one side and to the other.
        let splits = 2 + (2.0 * chance(line[apex], 0) + 5.0 * smoothstep(8.0, 40.0, long * cell_km)) as usize;
        let mut side = if chance(line[apex], 1) > 0.5 { 1.0 } else { -1.0 };
        for k in 0..splits {
            let goal = long * (1.0 - k as f64 / splits as f64 * 0.75);
            let Some(from) = (apex..last).rev().find(|&i| far(line[i]) >= 0.98 * goal) else { continue };
            let (a, b) = (line[from.saturating_sub(4)], line[(from + 4).min(last)]);
            let heading = (b.1 - a.1).atan2_det(b.0 - a.0);
            let angle = heading + side * (0.45 + 0.6 * chance(line[from], 2));
            side = -side;
            let share = (0.15 + 0.75 * chance(line[from], 3)) as f32;
            if let Some(arm) = self.arm(line[from], angle, 2.2 * goal.max(6.0), &low, &|p| in_water(p) || arms.iter().any(|o| o.1.iter().any(|q| (q.0 - p.0).hypot_det(q.1 - p.1) < 0.8))).filter(|arm| arm.iter().map(away).fold(0.0, f64::max) > least_away) {
                // Large arms split once more.
                if arm.len() > 16 && chance(line[from], 4) > 0.35 {
                    let at = arm.len() / 3 + (arm.len() as f64 / 4.0 * chance(arm[arm.len() / 3], 5)) as usize;
                    let (a, b) = (arm[at - 3], arm[(at + 3).min(arm.len() - 1)]);
                    let angle = (b.1 - a.1).atan2_det(b.0 - a.0) + side * (0.4 + 0.4 * chance(arm[at], 6));
                    let taken = |p: Place| in_water(p) || arms.iter().map(|o| &o.1).chain([&arm]).any(|o| o.iter().any(|q| (q.0 - p.0).hypot_det(q.1 - p.1) < 0.8));
                    if let Some(twig) = self.arm(arm[at], angle, 1.6 * goal.max(6.0), &low, &taken) {
                        arms.push((from, twig, 0.4 * share));
                    }
                }
                arms.push((from, arm, share));
            }
        }
        arms
    }

    /// One arm, a sample at a time, from `from` towards `angle` until it reaches the sea or another one.
    fn arm(&self, from: Place, angle: f64, longest: f64, low: &dyn Fn(usize) -> bool, taken: &dyn Fn(Place) -> bool) -> Option<Vec<Place>> {
        let n = self.window.n;
        let (mut p, mut line) = (from, vec![from]);
        for step in 0..longest as usize {
            let d = self.window.dir(p.0, p.1) * (self.window.radius_m / self.window.cell_m());
            let now = angle + 1.5 * gradient3(d / 14.0, 0xDE30) + 1.1 * gradient3(d / 6.0, 0xDE31);
            p = (p.0 + now.cos_det(), p.1 + now.sin_det());
            if p.0 < 3.0 || p.1 < 3.0 || p.0 > (n - 4) as f64 || p.1 > (n - 4) as f64 {
                return None;
            }
            let i = p.1.round() as usize * n + p.0.round() as usize;
            line.push(p);
            if self.is_sea(i) {
                return (step >= 5).then_some(line);
            }
            if !low(i) {
                return None;
            }
            if step > 6 && taken(p) {
                return Some(line);
            }
        }
        None
    }

    /// How much mud is in the sea before each river's mouth, 0..1. `mud`: how much the river at this
    /// sample carries.
    pub(crate) fn drifting_mud(&self, mud: &dyn Fn(usize) -> f64) -> Vec<f32> {
        let (n, cell_km) = (self.window.n, self.window.cell_m() / 1000.0);
        let mut out = vec![0.0f32; n * n];
        for mouth in self.mouths(MUDDY_LEAST_KM2) {
            let much = mud(mouth);
            let reach = km(MUD_KM, self.drainage_km2[mouth]) / cell_km;
            if much < 0.05 || reach < 3.0 {
                continue;
            }
            // Over water, from the mouth: it doesn't reach the bay behind the next cape. Thousandths.
            let start = self.receiver[mouth] as usize;
            let mut way = std::collections::BTreeMap::from([(start, 0u32)]);
            let mut heap = BinaryHeap::from([Reverse((0u32, start))]);
            while let Some(Reverse((far, i))) = heap.pop() {
                if far > way[&i] {
                    continue;
                }
                let (x, y) = ((i % n) as f64, (i / n) as f64);
                let d = self.window.dir(x, y) * (self.window.radius_m / self.window.cell_m());
                // Currents take it further on one side, and it hangs in clouds.
                let streaks = 0.9 * gradient3(d / (0.9 * reach), 0xDE40) + 0.5 * gradient3(d / (0.3 * reach), 0xDE41) + 0.25 * gradient3(d / (0.11 * reach), 0xDE42);
                let left = 1.0 - far as f64 / 1000.0 / (reach * (0.75 + streaks).max(0.25));
                if left <= 0.0 {
                    continue;
                }
                out[i] = out[i].max((much * smoothstep(0.0, 0.9, left)) as f32);
                for j in self.around(i).filter(|&j| self.open_sea(j)) {
                    let next = far + if j % n == i % n || j / n == i / n { 1000 } else { 1414 };
                    if way.get(&j).is_none_or(|&w| next < w) {
                        way.insert(j, next);
                        heap.push(Reverse((next, j)));
                    }
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::close_up::{Kind, SAMPLES as N};
    use rg_regional::Window;

    /// Level land in the south, sea in the north, and a river of `area_km2` running straight to it.
    fn coast(area_km2: f32, slope: f32, sea_m: f32) -> CloseUp {
        let mut c = crate::close_up::tests::made_up(0, 10.0);
        c.window = Window::new(10.0, 30.0, 150_000.0, N, 6_371_000.0);
        c.lake_level_m.fill(f32::NAN);
        for i in 0..N * N {
            let (x, y) = (i % N, i / N);
            let sea = y < 400;
            c.height_m[i] = if sea { -sea_m } else { 1.0 + (y - 400) as f32 * slope + if x == 512 { 0.0 } else { 0.5 } };
            c.water[i] = if sea { Water::Sea } else { Water::None };
            c.receiver[i] = if sea || y == 0 { i } else { i - N } as u32;
            c.drainage_km2[i] = if !sea && x == 512 { area_km2 } else { 0.1 };
        }
        c
    }

    fn land(c: &CloseUp) -> usize {
        (0..400 * N).filter(|&i| !c.is_sea(i)).count()
    }

    #[test]
    fn large_rivers_build_land_into_shallow_sea() {
        let mut c = coast(1_000_000.0, 0.02, 15.0);
        c.build_deltas(7);
        let km2 = land(&c) as f64 * (c.window.cell_m() / 1000.0).powi_det(2);
        assert!((60.0..700.0).contains(&km2), "{km2} km\u{b2} of new land");
        // The river still gets to the sea, never uphill, and every sample drains somewhere.
        for start in (0..N * N).filter(|&i| !c.is_sea(i)) {
            let mut i = start;
            for step in 0.. {
                let next = c.receiver[i] as usize;
                if c.is_sea(i) || next == i {
                    break;
                }
                assert!(c.is_sea(next) || c.height_m[next] <= c.height_m[i], "uphill at {i}");
                assert!(step < N * N, "round in circles from {start}");
                i = next;
            }
            assert!(c.is_sea(i) || start != 600 * N + 512, "the river ends on land");
        }
        // Not small ones, nor into the deep.
        for (area, sea) in [(5_000.0, 15.0), (1_000_000.0, 300.0)] {
            let mut c = coast(area, 0.02, sea);
            c.build_deltas(7);
            assert_eq!(land(&c), 0, "{area} km\u{b2} into {sea} m");
        }
    }

    #[test]
    fn they_split_on_plains_but_not_between_hills() {
        let arms = |slope: f32, sea_m: f32| {
            let mut c = coast(1_000_000.0, slope, sea_m);
            c.build_deltas(7);
            let ends = |l: &Vec<crate::close_up::RiverPoint>| c.window.place(l[l.len() - 2].dir).is_some_and(|(x, y)| c.is_sea(y.round() as usize * N + x.round() as usize));
            c.rivers().iter().filter(|l| l[0].kind == Kind::River && ends(l)).count()
        };
        // (Between hills into shallow sea they split on the land they have built.)
        let (plain, hills) = (arms(0.02, 15.0), arms(20.0, 300.0));
        assert!(plain >= 3, "{plain} mouths");
        assert_eq!(hills, 1);
    }

    #[test]
    fn mud_drifts_from_the_mouth() {
        let c = coast(300_000.0, 0.02, 15.0);
        let mud = c.drifting_mud(&|_| 1.0);
        assert!(mud[398 * N + 512] > 0.7);
        assert_eq!((mud[390 * N + 5], mud[430 * N + 500]), (0.0, 0.0), "far away, and on land");
        assert!(c.drifting_mud(&|_| 0.0).iter().all(|m| *m == 0.0), "a clear river");
    }
}
