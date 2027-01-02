//! The harbor: piers and quays, sea walls with lighthouses, and the ships.

use super::{facing, heading, Works, PAVED};
use crate::kit::id;
use crate::land::vary;
use crate::town::plan::{even, Plot};
use glam::DVec2;
use rg_geo::DetMath;
use std::f64::consts::{PI, TAU};

/// Half a pier's width, as it is put up here.
const PIER_HALF: f64 = 1.95;
/// From this many people on a port has great ships and sea walls.
const CITY: u32 = 25_000;

/// A kind of ship and the room it takes on the water (bowsprit included).
#[derive(Clone, Copy)]
struct Kind {
    model: u32,
    half: DVec2,
    /// The middle of that room is so far before the model's own.
    ahead: f64,
}

const FISHING: Kind = Kind { model: id::FISHING_BOAT, half: DVec2::new(4.2, 1.5), ahead: 0.2 };
const SAILING: Kind = Kind { model: id::SAILING_SHIP, half: DVec2::new(13.9, 3.3), ahead: 2.2 };
const CARGO: Kind = Kind { model: id::CARGO_SHIP, half: DVec2::new(27.3, 4.2), ahead: 0.6 };
const FERRY: Kind = Kind { model: id::FERRY, half: DVec2::new(12.7, 3.4), ahead: 0.5 };
const GREAT: Kind = Kind { model: id::GREAT_SHIP, half: DVec2::new(22.9, 5.2), ahead: 2.2 };

/// Sails come in any color, most often undyed.
const SAILS: [[u8; 4]; 12] = [
    [246, 242, 232, 255], // white
    [246, 242, 232, 255],
    [236, 220, 184, 255], // cream
    [236, 220, 184, 255],
    [226, 196, 140, 255], // ochre
    [178, 84, 48, 255],   // rust
    [222, 128, 52, 255],  // orange
    [70, 128, 84, 255],   // green
    [44, 126, 128, 255],  // teal
    [128, 40, 56, 255],   // wine red
    [192, 62, 50, 255],   // red
    [70, 96, 148, 255],   // blue
];

struct Pier {
    edge: DVec2,
    out: DVec2,
    long: f64,
}

impl Pier {
    fn tip(&self) -> DVec2 {
        self.edge + self.out * self.long
    }

    fn plot(&self) -> Plot {
        Plot { at: self.edge + self.out * 0.5 * self.long, x: self.out, half: DVec2::new(0.5 * self.long, PIER_HALF) }
    }
}

impl Works<'_> {
    /// Piers and ships where the town meets wide water.
    pub(super) fn harbor(&mut self) {
        let piers = self.piers();
        let Some(first) = piers.first() else { return };
        let sea = self.ground_at(first.edge + first.out * 12.0);
        // What is on the water already: piers, sea walls, ships.
        let mut afloat: Vec<Plot> = piers.iter().map(Pier::plot).collect();
        // No sea walls in rivers.
        if self.open_sea(first.tip()) {
            let walls = self.site.people > CITY && self.sea_walls(&piers, sea, &mut afloat);
            if !walls && self.site.people > 700 {
                self.shore_light(&piers, sea);
            }
        }
        for pier in &piers {
            self.moor(pier, sea, &mut afloat);
        }
        self.at_sea(&piers, sea, &mut afloat);
    }

    fn water_at(&self, p: DVec2) -> bool {
        p.abs().max_element() < self.ground.half - 20.0 && self.land.water(self.frame.dir(p))
    }

    /// Whether from here it is open water for 600 m, and not only in one direction as on a river.
    fn open_sea(&self, p: DVec2) -> bool {
        let free = |a: i32| (2..=12).all(|r| self.land.water(self.frame.dir(p + heading(a as f64 * TAU / 24.0) * (50 * r) as f64)));
        (0..24).any(|a| (a..a + 4).all(free))
    }

    fn piers(&mut self) -> Vec<Pier> {
        let people = self.site.people;
        let (mut piers, mut lanes): (Vec<Pier>, Vec<DVec2>) = (Vec::new(), Vec::new());
        let most = (2 + people as usize / 3500).min(18);
        // Great ships need longer piers, further apart.
        let (lengths, apart) = if people > 40_000 { ([5, 6, 7], 54.0) } else { ([3, 4, 5], if people > CITY { 50.0 } else { 42.0 }) };
        let mut shore: Vec<(f64, usize, DVec2)> = Vec::new();
        for k in 0..self.ground.height.len() {
            let p = self.ground.at(k);
            if self.ground.water[k] || self.close[k] < 0.0 {
                continue;
            }
            // The way out: where most of the water is.
            let out = (0..16).map(|a| heading(a as f64 * TAU / 16.0)).filter(|d| self.ground.wet(p + *d * 30.0)).sum::<DVec2>().normalize_or_zero();
            if out != DVec2::ZERO && self.ground.wet(p + out * self.ground.cell) && [35.0, 60.0, 90.0, 130.0].iter().all(|r| self.ground.wet(p + out * *r)) {
                shore.push((self.close[k] as f64, k, out));
            }
        }
        shore.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        // One harbor, where the shore is nearest to the market, not piers along the whole coast.
        if let Some(&(_, k, _)) = shore.first() {
            let heart = self.ground.at(k);
            shore.sort_by(|a, b| self.ground.at(a.1).distance_squared(heart).total_cmp(&self.ground.at(b.1).distance_squared(heart)).then(a.1.cmp(&b.1)));
        }
        let (mut sea, mut cranes) = (None, 0);
        for (_, k, out) in shore {
            let p = self.ground.at(k);
            if piers.len() >= most {
                break;
            }
            if piers.iter().any(|q| q.edge.distance(p) < apart) {
                continue;
            }
            // The edge itself, finer than the raster.
            let mut edge = p;
            while !self.land.water(self.frame.dir(edge)) && edge.distance(p) < 2.0 * self.ground.cell {
                edge += out;
            }
            let turn = facing(-out);
            let pieces = self.dice.pick(&lengths);
            // At a river's mouth, clear of the piers there and with room for ships to pass.
            let way: Vec<DVec2> = (0..=pieces + 6).map(|i| edge + out * (10.0 * i as f64 + 2.0)).collect();
            let tip = way[pieces];
            if [-45.0, 45.0].iter().any(|r| !self.land.water(self.frame.dir(tip + out.perp() * *r))) {
                continue;
            }
            if way.iter().any(|q| !self.land.water(self.frame.dir(*q)) || lanes.iter().any(|l| l.distance(*q) < 20.0)) {
                continue;
            }
            lanes.extend(&way[..pieces + 2]);
            // A crane or two in a town, a few more in a great city.
            if people > 5000 && cranes < (1 + people / 15_000).min(6) && self.crane(edge, out) {
                cranes += 1;
            }
            self.quay(edge, out);
            let sea = *sea.get_or_insert(self.ground_at(edge + out * 12.0));
            for i in 0..pieces {
                let at = edge + out * (10.0 * i as f64 - 1.0);
                let s = self.put(id::PIER, at, turn, [1.3, 1.0, 1.0], [255; 4]);
                s.ground = sea;
                s.far = true;
            }
            piers.push(Pier { edge, out, long: 10.0 * pieces as f64 - 6.0 });
        }
        piers
    }

    /// Paving along the shore at a pier, a storehouse behind it, and goods.
    fn quay(&mut self, edge: DVec2, out: DVec2) {
        let along = out.perp();
        let turn = facing(out);
        for side in [-1.0, 1.0] {
            let at = edge - out * 13.0 + along * side * self.dice.between(9.0, 14.0);
            let plot = self.plot(id::BARN, at, turn, 1.0);
            if self.taken.free(&plot, 0.5) && self.buildable(&plot, 0.25) {
                let tint = self.roof_at(at);
                self.put(id::BARN, at, turn, [1.0, 1.0, 1.15], tint).far = true;
                self.taken.plot(plot);
                break;
            }
        }
        for k in -4..4 {
            let p = [(k, -8.0), (k + 1, -8.0), (k + 1, 1.0), (k, 1.0)].map(|(x, y)| edge + along * x as f64 * 5.0 + out * y);
            if p.iter().all(|q| !self.land.water(self.frame.dir(*q - out * 1.5))) {
                let color = vary(PAVED, 0.03, &mut self.dice);
                self.lie([p[0], p[1], p[2]], 0.26, [color; 3], true);
                self.lie([p[0], p[2], p[3]], 0.26, [color; 3], true);
            }
        }
        for k in 0..3 {
            let at = edge - out * 4.0 + along * (k as f64 * 6.0 - 15.0);
            if self.dice.chance(0.6) && !self.land.water(self.frame.dir(at)) && self.taken.open(at, 1.5) {
                let tint = self.dice.pick(&[[170, 140, 100, 255], [226, 214, 190, 255], [150, 90, 70, 255]]);
                self.put(id::STALL, at, turn, [1.0, 1.0, 0.9], tint);
            }
        }
    }

    /// On the quay beside a pier, where there is room on one of its sides.
    fn crane(&mut self, edge: DVec2, out: DVec2) -> bool {
        for (side, back) in [(1.0, 2.6), (-1.0, 2.6), (1.0, 5.5), (-1.0, 5.5)] {
            let foot = Plot { at: edge - out * back + out.perp() * side * 7.5, x: out.perp(), half: DVec2::splat(2.3) };
            if self.buildable(&foot, 0.6) && self.taken.no_plot(&foot) {
                let tint = self.roof_at(foot.at);
                self.put(id::CRANE, foot.at, facing(out), [1.0; 3], tint).far = true;
                self.taken.plot(foot);
                return true;
            }
        }
        false
    }

    /// Two sea walls that reach from the shore around the piers, with an opening to sail through and a
    /// lighthouse at each of its sides. If not all piers fit behind them, they protect the first ones;
    /// if only one wall finds its shore, there is one.
    fn sea_walls(&mut self, piers: &[Pier], sea: f64, afloat: &mut Vec<Plot>) -> bool {
        let off_middle = self.dice.between(-0.3, 0.3);
        let mut best: Vec<Vec<DVec2>> = Vec::new();
        'sizes: for part in [1.0, 0.8, 0.6, 0.45, 0.3] {
            let inside = &piers[..((piers.len() as f64 * part).ceil() as usize).max(2).min(piers.len())];
            for further in [70.0, 100.0, 140.0] {
                let walls = self.wall_lines(piers, inside, further, off_middle);
                if walls.len() > best.len() {
                    best = walls;
                }
                if best.len() == 2 {
                    break 'sizes;
                }
            }
        }
        let scale = if self.site.people > 100_000 { 1.2 } else { 1.0 };
        for line in &best {
            let s = self.put(id::LIGHTHOUSE, line[0], facing(line[1] - line[0]), [scale; 3], [70, 112, 118, 255]);
            (s.ground, s.far) = (sea, true);
            afloat.push(Plot { at: line[0], x: DVec2::X, half: DVec2::splat(8.0 * scale) });
            // Great cities guard it with towers.
            if self.site.people > 100_000 {
                let roof = self.roof_at(line[0]);
                for &at in line.iter().skip(9).step_by(9).take_while(|p| p.distance(line[line.len() - 1]) > 50.0) {
                    let s = self.put(id::WALL_TOWER, at, 0.0, [1.45, 1.45, 1.0], roof);
                    (s.ground, s.far) = (sea + 2.5, true);
                    afloat.push(Plot { at, x: DVec2::X, half: DVec2::splat(5.0) });
                }
            }
            for p in line.windows(2) {
                // The sea is to the right of the line on one wall, to the left on the other.
                let (at, mut along) = (p[0].midpoint(p[1]), (p[1] - p[0]).normalize());
                if piers.iter().map(|q| along.perp_dot(q.edge - at)).sum::<f64>() < 0.0 {
                    along = -along;
                }
                let long = p[0].distance(p[1]) + 0.9;
                let s = self.put(id::SEA_WALL, at, along.y.atan2_det(along.x), [long, 1.0, 1.0], [255; 4]);
                (s.ground, s.far) = (sea, true);
                let plot = Plot { at, x: along, half: DVec2::new(0.5 * long, 4.0) };
                self.taken.plot(plot);
                afloat.push(plot);
            }
        }
        !best.is_empty()
    }

    /// Lines for sea walls around these piers, from the opening to the shore: both, one or none.
    fn wall_lines(&self, piers: &[Pier], inside: &[Pier], further: f64, off_middle: f64) -> Vec<Vec<DVec2>> {
        let out = inside.iter().map(|p| p.out).sum::<DVec2>().normalize_or_zero();
        let side = out.perp();
        let range = |of: &dyn Fn(&Pier) -> f64| inside.iter().map(of).fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)));
        let edge = range(&|p| side.dot(p.edge));
        let tip = range(&|p| side.dot(p.tip()));
        let (left, right) = (edge.0.min(tip.0) - 55.0, edge.1.max(tip.1) + 55.0);
        let deep = range(&|p| out.dot(p.tip())).1 + further;
        let shore = inside.iter().map(|p| out.dot(p.edge)).sum::<f64>() / inside.len() as f64;
        // An arc rounder than half an ellipse, then straight on towards the land.
        let middle = side * 0.5 * (left + right) + out * shore;
        let (wide, high) = (0.5 * (right - left), deep - shore);
        let arc = |a: f64| {
            let (s, c) = a.sin_cos_det();
            let soft = |x: f64| x.abs().powf_det(0.66) * x.signum();
            middle + side * wide * soft(c) + out * high * soft(s)
        };
        let opening = PI * 0.5 + off_middle;
        let gate = arc(opening);
        // Open water before the opening.
        let clear = (-2..=2).all(|k| (1..=8).all(|r| self.land.water(self.frame.dir(gate + out.rotate(heading(k as f64 * 0.25)) * 45.0 * r as f64))));
        if !clear || out == DVec2::ZERO {
            return Vec::new();
        }
        let mut walls = Vec::new();
        for end in [0.0, PI] {
            let mut line: Vec<DVec2> = (0..=60).map(|k| arc(opening + (end - opening) * k as f64 / 60.0)).filter(|p| p.distance(gate) > 36.0).collect();
            let Some(&last) = line.last() else { continue };
            line.extend((1..=16).map(|k| last - out * 15.0 * k as f64));
            let line = even(&line, 15.0);
            let Some(land) = line.iter().position(|p| !self.land.water(self.frame.dir(*p))) else { continue };
            // Ashore it ends a few metres further on.
            let line = &line[..=land];
            let fits = line.iter().all(|p| p.abs().max_element() < self.ground.half - 30.0 && piers.iter().all(|q| q.plot().distance(*p) > 24.0));
            if fits && line.len() > 7 {
                walls.push(line.to_vec());
            }
        }
        walls
    }

    /// A smaller port has one lighthouse, on the shore where it sees the most water.
    fn shore_light(&mut self, piers: &[Pier], sea: f64) {
        let scale = if self.site.people > 6000 { 0.8 } else { 0.62 };
        let half = DVec2::splat(6.5 * scale);
        let mut best: Option<(f64, DVec2)> = None;
        for k in 0..self.ground.height.len() {
            let p = self.ground.at(k);
            let far = p.distance(piers[0].edge);
            if self.ground.water[k] || far > 300.0 || !(0..8).any(|a| self.ground.wet(p + heading(a as f64 * TAU / 8.0) * 1.5 * self.ground.cell)) {
                continue;
            }
            let seen = (0..48).filter(|a| self.ground.wet(p + heading(*a as f64 * TAU / 16.0) * (40.0 + 50.0 * (a / 16) as f64))).count() as f64;
            let good = seen - far / 14.0;
            let plot = Plot { at: p, x: DVec2::X, half };
            if best.is_none_or(|b| good > b.0) && piers.iter().all(|q| q.plot().distance(p) > 20.0) && self.taken.free(&plot, 1.0) && self.ground.height(p) < sea + 4.0 {
                best = Some((good, p));
            }
        }
        if let Some((_, at)) = best {
            let turn = facing(-piers[0].out);
            let s = self.put(id::LIGHTHOUSE, at, turn, [scale; 3], [176, 74, 52, 255]);
            // Its foot is made for the sea: it may stand with one side in the water.
            (s.ground, s.far) = (sea, true);
            self.taken.plot(Plot { at, x: DVec2::X, half });
        }
    }

    /// Which ship comes next: the larger the town, the larger they are.
    fn ship(&mut self) -> Kind {
        let people = self.site.people;
        let (great, sailing) = if people > CITY { (0.3, 0.55) } else { (0.0, ((people as f64 - 900.0) / 9000.0).clamp(0.0, 0.65)) };
        let roll = self.dice.roll();
        if self.site.style.is_new() {
            return if roll < great { CARGO } else if roll < great + sailing { FERRY } else { FISHING };
        }
        if roll < great { GREAT } else if roll < great + sailing { SAILING } else { FISHING }
    }

    /// Puts a ship there, if there is water under all of it and `room` metres around it.
    fn launch(&mut self, kind: Kind, at: DVec2, bow: DVec2, sea: f64, room: f64, afloat: &mut Vec<Plot>) -> bool {
        let plot = Plot { at, x: bow, half: kind.half };
        let wide = Plot { half: kind.half + room, ..plot };
        let dry = |p: &DVec2| !self.water_at(*p);
        if wide.corners().iter().any(dry) || wide.corners().map(|c| c.midpoint(at)).iter().any(dry) || afloat.iter().any(|o| o.overlaps(&wide)) {
            return false;
        }
        let tint = self.dice.pick(&SAILS);
        let size = self.dice.between(0.9, 1.0);
        let s = self.put(kind.model, at - bow * kind.ahead, bow.y.atan2_det(bow.x), [size; 3], tint);
        (s.ground, s.far) = (sea, true);
        afloat.push(plot);
        true
    }

    /// Ships along both sides of a pier, from its end to the shore.
    fn moor(&mut self, pier: &Pier, sea: f64, afloat: &mut Vec<Plot>) {
        for side in [-1.0, 1.0] {
            let mut free = pier.long + self.dice.between(0.0, 5.0);
            while free > 9.0 {
                if self.dice.chance(0.2) {
                    free -= 9.0;
                    continue;
                }
                let first = self.ship();
                let bow = if self.dice.chance(0.65) { pier.out } else { -pier.out };
                // If it is too long for what is left of the pier, a smaller one.
                let next = if self.site.style.is_new() { FERRY } else { SAILING };
                let kinds = [first, if [id::GREAT_SHIP, id::CARGO_SHIP].contains(&first.model) { next } else { FISHING }, FISHING];
                let moored = kinds.into_iter().find(|kind| {
                    let at = pier.edge + pier.out * (free - kind.half.x) + pier.out.perp() * side * (PIER_HALF + 0.4 + kind.half.y);
                    2.0 * kind.half.x < free + 1.0 && self.launch(*kind, at, bow, sea, 0.2, afloat)
                });
                free -= moored.map_or(5.0, |kind| 2.0 * kind.half.x + self.dice.between(1.2, 4.0));
            }
        }
    }

    /// Ships further out: some at anchor, all with the bow into the wind, some under sail.
    fn at_sea(&mut self, piers: &[Pier], sea: f64, afloat: &mut Vec<Plot>) {
        let people = self.site.people as f64;
        let most = (2.0 + people / 2200.0).min(26.0) as usize;
        let reach = (140.0 + people / 120.0).min(520.0);
        let wind = self.dice.between(0.0, TAU);
        let mut count = 0;
        for _ in 0..12 * most {
            if count == most {
                break;
            }
            let pier = &piers[((self.dice.roll() * piers.len() as f64) as usize).min(piers.len() - 1)];
            // Half of them near the piers, and so behind the sea walls.
            let far = self.dice.between(30.0, if count % 2 == 0 { reach } else { 110.0 });
            let at = pier.tip() + pier.out * far + pier.out.perp() * self.dice.between(-0.6, 0.6) * reach;
            let bow = heading(if self.dice.chance(0.45) { wind + self.dice.between(-0.15, 0.15) } else { self.dice.between(0.0, TAU) });
            let kind = self.ship();
            if self.launch(kind, at, bow, sea, 13.0, afloat) {
                count += 1;
            }
        }
    }
}
