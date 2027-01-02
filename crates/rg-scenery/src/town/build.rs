//! The layout itself, step by step: see [`Town::new`].

use super::plan::{even, smooth_line, Dot, Plot, Raster, Taken};
use super::{fields, Lies, Site, Stands, Style, Town};
use crate::kit::id;
use crate::land::{soft, Climate, vary, Dice, Land};
use crate::{kit, woods, Frame};
use glam::{DVec2, Vec2};
use rg_geo::DetMath;
use std::f64::consts::{FRAC_PI_2, TAU};
use rg_noise::salt;

const DIRT: [u8; 3] = [196, 176, 138];
const PAVED: [u8; 3] = [186, 176, 158];
/// Under the trees of a tree city.
const MOSSY: [u8; 3] = [122, 140, 84];
const YARD: [u8; 3] = [158, 156, 104];

/// A street, its points 4 m apart.
struct Street {
    line: Vec<DVec2>,
    half: f64,
    main: bool,
}

/// A town in the making.
pub(super) struct Works<'a> {
    pub site: &'a Site,
    pub land: &'a dyn Land,
    pub frame: Frame,
    pub ground: Raster,
    pub taken: Taken,
    /// 1 in the middle, 0 at the rim, below 0 outside.
    pub close: Vec<f32>,
    pub radius: f64,
    /// How far the fields go beyond the town.
    pub belt: f64,
    pub dice: Dice,
    pub foot: Vec<Vec2>,
    pub stands: Vec<Stands>,
    pub lies: Vec<Lies>,
    streets: Vec<Street>,
    /// So many of them have sent out side streets.
    branched: usize,
    /// Where the walls stand, counter-clockwise.
    wall: Vec<DVec2>,
    square: f64,
    /// Of the market.
    middle: DVec2,
}

/// The turn that makes a model's front (-y) look this way.
fn facing(d: DVec2) -> f64 {
    d.x.atan2_det(-d.y)
}

fn heading(a: f64) -> DVec2 {
    let (s, c) = a.sin_cos_det();
    DVec2::new(c, s)
}

impl Town {
    pub fn new(site: &Site, land: &dyn Land) -> Town {
        let people = site.people.max(20) as f64;
        // People to a hectare: from 45 in a village to 150 at 16,000 and 250 in the greatest cities,
        // where houses are higher and fuller. Above 600 hectares (2.8 km across) a city gets fuller,
        // not larger, so that it still fits a view. These are chosen for looks, not measured.
        let size = (people / 300.0).ln_det() / 4.0;
        let dense = 45.0 + 105.0 * size.clamp(0.0, 1.0) + 100.0 * (size - 1.0).clamp(0.0, 0.8) / 0.8;
        let mut area = (people / dense).min(600.0) * 1e4;
        // How many houses fit depends on slopes and water: try, and take more or less ground.
        let want = (people / 4.3).min(area * 34e-4);
        let mut tries = 0;
        loop {
            let w = Works::plan(site, land, area);
            // Forty people live in a home tree.
            let homes = |m: u32| if m <= id::LONGHOUSE { 1 } else if m == id::HOME_TREE { 9 } else { 0 };
            let houses = w.stands.iter().map(|s| homes(s.model)).sum::<i32>().max(1) as f64;
            tries += 1;
            if tries == 4 || (0.8..1.2).contains(&(houses / want)) {
                return w.finish();
            }
            area *= (want / houses).clamp(0.25, 2.0);
        }
    }
}

impl<'a> Works<'a> {
    /// The streets and every house.
    fn plan(site: &'a Site, land: &'a dyn Land, area: f64) -> Self {
        let radius = (area / std::f64::consts::PI).sqrt();
        let belt = (260.0 + 0.55 * radius).min(620.0);
        let half = radius * 1.9 + belt;
        let frame = Frame::new(site.middle, site.radius_m);
        let ground = Raster::new(&frame, land, half, (radius / 45.0).clamp(7.0, 14.0));
        let mut w = Self {
            site,
            land,
            frame,
            taken: Taken::new(half),
            close: Vec::new(),
            radius,
            belt,
            dice: Dice::new(site.seed, 0x70e1),
            foot: kit::footprints(),
            stands: Vec::new(),
            lies: Vec::new(),
            streets: Vec::new(),
            branched: 0,
            wall: Vec::new(),
            middle: DVec2::ZERO,
            square: (7.0 + 0.035 * radius + (site.people as f64).sqrt() * 0.03).min(34.0),
            ground,
        };
        let market = w.market();
        if w.ground.wet(market) {
            // Nowhere dry to begin: no town.
            w.close = vec![-3.0; w.ground.height.len()];
            return w;
        }
        w.main_roads(market, area);
        w.market_square();
        if site.walls {
            w.walls();
        }
        w.great_buildings();
        w.boulevard();
        w.small_squares();
        w.side_streets();
        for _ in 0..3 {
            w.fill_in();
            w.side_streets();
        }
        w.harbor();
        w.mills();
        if site.style == Style::TreeCity {
            w.home_trees();
        }
        w.houses();
        w.yards();
        w
    }

    /// What the houses don't depend on.
    fn finish(mut self) -> Town {
        self.far_blocks();
        self.pave();
        self.avenues();
        let kept = fields::lay(&mut self);
        Town {
            frame: self.frame,
            reach_m: self.ground.half * std::f64::consts::SQRT_2,
            size_m: self.radius,
            kept,
            kept_n: self.ground.n,
            kept_cell: self.ground.cell,
            stands: self.stands,
            lies: self.lies,
        }
    }

    pub fn closeness(&self, p: DVec2) -> f64 {
        self.ground.smooth(&self.close, p)
    }

    pub fn put(&mut self, model: u32, at: DVec2, turn: f64, size: [f64; 3], tint: [u8; 4]) -> &mut Stands {
        let ground = self.ground_at(at);
        self.stands.push(Stands { at, ground, turn, size: size.map(|s| s as f32), model, tint, near: true, far: false });
        self.stands.last_mut().expect("just pushed")
    }

    /// The true height, for what stands; the raster is for planning.
    fn ground_at(&self, p: DVec2) -> f64 {
        self.land.height_m(self.frame.dir(p))
    }

    fn plot(&self, model: u32, at: DVec2, turn: f64, scale: f64) -> Plot {
        let f = self.foot[model as usize].as_dvec2() * scale;
        Plot { at, x: heading(turn), half: f }
    }

    /// Dry and even enough to build on, all over the plot.
    fn buildable(&self, p: &Plot, steep: f64) -> bool {
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for c in p.corners().into_iter().chain([p.at]) {
            if c.abs().max_element() > self.ground.half - 20.0 || self.ground.wet(c) || self.land.water(self.frame.dir(c)) {
                return false;
            }
            let h = self.ground.height(c);
            (lo, hi) = (lo.min(h), hi.max(h));
        }
        hi - lo < steep * 2.0 * p.half.length()
    }

    /// The square belongs on dry, even ground near the middle.
    fn market(&mut self) -> DVec2 {
        let mut best = (f64::MAX, DVec2::ZERO);
        for k in 0..400 {
            let r = self.radius * 0.5 * (k as f64 / 400.0).sqrt();
            let p = heading(k as f64 * 2.39996) * r;
            let wet = (0..8).any(|a| self.ground.wet(p + heading(a as f64 * TAU / 8.0) * (self.square + 12.0)));
            let score = self.ground.slope(p) * 6.0 + r / self.radius + if wet { 50.0 } else { 0.0 };
            if score < best.0 {
                best = (score, p);
            }
        }
        best.1
    }

    fn add_street(&mut self, line: Vec<DVec2>, half: f64, main: bool) {
        let street = self.streets.len() as u32;
        for &at in &line {
            self.taken.dot(Dot { at, r: half, street });
        }
        self.streets.push(Street { line, half, main });
    }

    /// The arriving roads find their way to the market, later ones joining earlier ones; what is
    /// quick to reach from there becomes the town.
    fn main_roads(&mut self, market: DVec2, area: f64) {
        let seed = salt(self.site.seed, 0x70e2);
        let start = self.ground.cell_of(market).expect("the market is on the raster");
        let none = vec![false; self.ground.height.len()];
        let (_, from) = self.ground.travel(start, &none, seed);
        let mut road = vec![None::<(usize, usize)>; none.len()];
        let mut bearings = self.site.roads.clone();
        if bearings.is_empty() {
            bearings = vec![self.dice.between(0.0, TAU)];
        }
        let village = self.site.people < 1200;
        for b in bearings {
            let (s, c) = b.sin_cos_det();
            let out = DVec2::new(s, c);
            // From the edge of the plan, or the last dry place on the way there.
            let mut far = self.ground.half * 0.96 / out.abs().max_element();
            while far > 60.0 && self.ground.wet(out * far) {
                far -= 10.0;
            }
            let mut cells = vec![self.ground.cell_of(out * far).unwrap_or(start)];
            let mut joins = None;
            while let Some(&k) = cells.last() {
                if k == start || from[k] == u32::MAX {
                    break;
                }
                if let Some(at) = road[k] {
                    joins = Some(at);
                    break;
                }
                cells.push(from[k] as usize);
            }
            let mut line: Vec<DVec2> = cells.iter().map(|&k| self.ground.at(k)).collect();
            if let Some((street, point)) = joins {
                let last = line.len() - 1;
                line[last] = self.streets[street].line[point];
            }
            if line.len() < 4 {
                continue;
            }
            smooth_line(&mut line, 5);
            let mut line = even(&line, 4.0);
            smooth_line(&mut line, 12);
            let street = self.streets.len();
            for (point, &p) in line.iter().enumerate() {
                for d in [DVec2::ZERO, DVec2::X, DVec2::Y, -DVec2::X, -DVec2::Y] {
                    if let Some(k) = self.ground.cell_of(p + d * self.ground.cell) {
                        road[k].get_or_insert((street, point));
                    }
                }
            }
            self.add_street(line, if village { 2.2 } else if self.site.people > 20_000 { 4.6 } else { 3.3 }, true);
        }
        let easy: Vec<bool> = road.iter().map(Option::is_some).collect();
        let (cost, _) = self.ground.travel(start, &easy, seed);
        let dry = |k: &usize| !self.ground.water[*k] && self.ground.slope(self.ground.at(*k)) < 0.3;
        let mut order: Vec<usize> = (0..cost.len()).filter(dry).collect();
        order.sort_by(|a, b| cost[*a].total_cmp(&cost[*b]));
        let cells = (area / (self.ground.cell * self.ground.cell)) as usize;
        // On a mountainside nothing may be even enough: then only the market is town.
        let rim = order.get(cells).or(order.last()).map_or(1.0, |&k| cost[k].max(1.0));
        self.close = cost.iter().map(|c| (1.0 - c / rim).max(-3.0)).collect();
        self.middle = market;
    }

    fn market_square(&mut self) {
        let market = self.middle;
        let paving = if self.site.people < 1200 { DIRT } else { PAVED };
        let s = self.square;
        let turn = self.dice.between(0.0, FRAC_PI_2);
        // Four or five crooked corners.
        let corners: Vec<DVec2> = (0..5)
            .map(|k| market + heading(turn + k as f64 * TAU / 5.0 + self.dice.between(-0.22, 0.22)) * s * self.dice.between(0.95, 1.3))
            .collect();
        let mut ring = corners.clone();
        ring.push(corners[0]);
        let ring = even(&ring, 4.0);
        for w in ring.windows(2) {
            let color = vary(paving, 0.02, &mut self.dice);
            self.lie([market, w[0], w[1]], 0.3, [color; 3], true);
        }
        let street = u32::MAX;
        let n = (s / 5.0).ceil() as i32;
        for (x, y) in (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))) {
            let p = DVec2::new(x as f64, y as f64) * 5.0;
            if p.length() < s * 0.85 {
                self.taken.dot(Dot { at: market + p, r: 4.0, street });
            }
        }
        // Its edges are fronts for houses like any street.
        self.add_street(ring, 1.5, false);
        let look = heading(turn + 0.6);
        if self.site.people > 2500 {
            let m = match self.site.style {
                Style::Flat => id::WELL,
                _ => id::MARKET_HALL,
            };
            let tint = self.roof();
            let at = market + look * s * 0.25;
            self.put(m, at, turn, [1.0; 3], tint).far = true;
        } else {
            self.put(id::WELL, market, turn, [1.3; 3], [150, 96, 66, 255]);
        }
        let stalls = (self.site.people as f64 / 500.0).min(14.0) as usize;
        for k in 0..stalls {
            let at = market - look * s * 0.38 + look.perp() * ((k / 2) as f64 - 0.25 * stalls as f64 + 0.5) * 4.6 + look * (k % 2) as f64 * 5.5;
            if at.distance(market) < s * 0.85 {
                let tint = self.dice.pick(&[[190, 74, 60, 255], [214, 178, 92, 255], [86, 120, 150, 255], [226, 214, 190, 255]]);
                self.put(id::STALL, at, facing(look) + (k % 2) as f64 * std::f64::consts::PI, [1.0; 3], tint);
            }
        }
    }

    /// A closed line around the market where the town has this closeness, kept off the water.
    fn ring(&self, level: f64) -> Vec<DVec2> {
        let market = self.middle;
        const N: usize = 96;
        let mut r: Vec<f64> = (0..N)
            .map(|k| {
                let d = heading(k as f64 / N as f64 * TAU);
                let mut r = self.square + 20.0;
                while self.closeness(market + d * r) > level && !self.ground.wet(market + d * (r + 14.0)) && r < self.radius * 1.8 {
                    r += 4.0;
                }
                r
            })
            .collect();
        for _ in 0..3 {
            let old = r.clone();
            for k in 0..N {
                let at = |d: usize| old[(k + d) % N];
                r[k] = 0.3 * old[k] + 0.2 * (at(1) + at(N - 1)) + 0.15 * (at(2) + at(N - 2));
            }
        }
        // Not into the water after all that smoothing.
        for (k, r) in r.iter_mut().enumerate() {
            let d = heading(k as f64 / N as f64 * TAU);
            while *r > self.square + 20.0 && (1..3).any(|o| self.ground.wet(market + d * (*r + 6.0 * o as f64))) {
                *r -= 2.0;
            }
        }
        let mut ring: Vec<DVec2> = r.iter().enumerate().map(|(k, r)| market + heading(k as f64 / N as f64 * TAU) * *r).collect();
        ring.push(ring[0]);
        ring
    }

    /// Large towns have outgrown an older wall: a wide street with trees runs where it stood.
    fn boulevard(&mut self) {
        if self.site.people < 14_000 {
            return;
        }
        let mut line = even(&self.ring(0.52), 4.0);
        smooth_line(&mut line, 20);
        // In parts, where it isn't held up by a church or the river.
        let mut part: Vec<DVec2> = Vec::new();
        let mut parts = Vec::new();
        for (k, &p) in line.iter().enumerate() {
            if self.ground.wet(p) || !self.taken.no_plot(&Plot { at: p, x: DVec2::X, half: DVec2::splat(8.0) }) {
                parts.push(std::mem::take(&mut part));
            } else {
                part.push(p);
            }
            if k % 3 == 0 && !self.ground.wet(p) {
                let along = (line[(k + 1) % line.len()] - p).normalize_or(DVec2::X);
                for side in [-1.0, 1.0] {
                    let at = p + along.perp() * side * 4.4;
                    if self.taken.open(at, 1.5) {
                        self.tree(at, 0.62);
                    }
                }
            }
        }
        parts.push(part);
        for part in parts.into_iter().filter(|p| p.len() > 12) {
            self.add_street(part, 6.0, true);
        }
    }

    /// The walls follow the town's shape, drawn a little tighter than its rim so that some houses
    /// along the roads stay outside.
    fn walls(&mut self) {
        let ring = self.ring(0.1);
        let mut ring = even(&ring, 46.0);
        ring.pop();
        // Gates where main roads cross.
        let mut gates: Vec<(DVec2, DVec2)> = Vec::new();
        for s in self.streets.iter().filter(|s| s.main) {
            for p in s.line.windows(2) {
                for k in 0..ring.len() {
                    let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                    let side = |q: DVec2| (b - a).perp_dot(q - a);
                    let along = |q: DVec2| (p[1] - p[0]).perp_dot(q - p[0]);
                    if side(p[0]) * side(p[1]) < 0.0 && along(a) * along(b) < 0.0 {
                        let t = along(a) / (along(a) - along(b));
                        let at = a.lerp(b, t);
                        if !gates.iter().any(|g| g.0.distance(at) < 50.0) {
                            gates.push((at, (b - a).normalize()));
                        }
                    }
                }
            }
        }
        let tint = self.roof();
        for &(at, along) in &gates {
            let turn = along.y.atan2_det(along.x);
            // The wall runs counter-clockwise, so outside is to its right: the models' front.
            self.put(id::GATE, at, turn, [1.0; 3], tint).far = true;
            self.taken.plot(Plot { at: at + along * 5.5, x: along, half: DVec2::new(2.6, 3.0) });
            self.taken.plot(Plot { at: at - along * 5.5, x: along, half: DVec2::new(2.6, 3.0) });
        }
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            if !self.ground.wet(a) && !gates.iter().any(|g| g.0.distance(a) < 14.0) {
                self.put(id::WALL_TOWER, a, 0.3 * k as f64, [1.0; 3], tint).far = true;
                self.taken.plot(Plot { at: a, x: DVec2::X, half: DVec2::splat(3.0) });
            }
            let along = (b - a).normalize();
            let pieces = (a.distance(b) / 7.7).round().max(1.0);
            let long = a.distance(b) / pieces;
            for i in 0..pieces as usize {
                let mut at = a + along * long * (i as f64 + 0.5);
                let mut piece = long;
                // Next to a gate a piece ends at its tower.
                if let Some(g) = gates.iter().find(|g| g.0.distance(at) < 7.0 + 0.5 * long) {
                    let t = (at - g.0).dot(along);
                    let (from, to) = (t.abs() - 0.5 * long, t.abs() + 0.5 * long);
                    let from = from.max(7.0);
                    if to - from < 0.5 {
                        continue;
                    }
                    at = g.0 + along * (0.5 * (from + to)) * t.signum();
                    piece = to - from;
                }
                if self.ground.wet(at) {
                    continue;
                }
                let turn = along.y.atan2_det(along.x);
                self.put(id::WALL, at, turn, [piece + 0.3, 1.0, 1.0], [255; 4]).far = true;
                self.taken.plot(Plot { at, x: along, half: DVec2::new(0.5 * piece, 2.6) });
            }
        }
        self.wall = ring;
    }

    /// Large towns have a square in each quarter: at a main street, its own church beside it.
    fn small_squares(&mut self) {
        let mut taken: Vec<DVec2> = Vec::new();
        let most = (self.site.people / 6000).min(16) as usize;
        for _ in 0..900 {
            if taken.len() >= most {
                break;
            }
            let mains: Vec<usize> = (0..self.streets.len()).filter(|&k| self.streets[k].main).collect();
            if mains.is_empty() {
                break;
            }
            let street = self.dice.pick(&mains);
            let line = &self.streets[street].line;
            let k = (self.dice.roll() * line.len() as f64) as usize;
            let (k, next) = (k.min(line.len() - 2), (k + 1).min(line.len() - 1));
            let (p, along) = (line[k], (line[next] - line[k]).normalize_or(DVec2::X));
            let c = self.closeness(p);
            let side = if self.dice.chance(0.5) { 1.0 } else { -1.0 };
            let half = DVec2::new(self.dice.between(13.0, 21.0), self.dice.between(9.0, 14.0));
            let plot = Plot { at: p + along.perp() * side * (half.y + 3.0), x: along, half };
            let apart = taken.iter().chain([&self.middle]).all(|q| q.distance(p) > 260.0);
            if !(0.12..0.8).contains(&c) || !apart || !self.inside_walls(p) || !self.buildable(&plot, 0.14) || !self.taken.no_plot(&Plot { half: half + 6.0, ..plot }) {
                continue;
            }
            let c = plot.corners();
            let mut ring = even(&[c[0], c[1], c[2], c[3], c[0]], 4.0);
            smooth_line(&mut ring, 2);
            for w in ring.windows(2) {
                let color = vary(PAVED, 0.02, &mut self.dice);
                self.lie([plot.at, w[0], w[1]], 0.3, [color; 3], true);
            }
            for (x, y) in (-2..=2).flat_map(|y| (-3..=3).map(move |x| (x, y))) {
                let q = along * x as f64 / 3.5 * half.x + along.perp() * y as f64 / 2.5 * half.y;
                self.taken.dot(Dot { at: plot.at + q, r: 4.0, street: u32::MAX });
            }
            self.add_street(ring, 1.5, false);
            self.put(id::WELL, plot.at, 0.0, [1.4; 3], [150, 96, 66, 255]);
            if self.site.people > 2500 && self.site.style != Style::TreeCity {
                let holy = if self.site.style == Style::Flat { id::TEMPLE } else { id::CHURCH };
                let out = along.perp() * side;
                for scale in [0.68, 0.55] {
                    let deep = self.foot[holy as usize].y as f64 * scale;
                    if self.great(holy, plot.at + out * (half.y + deep + 5.0), facing(-out), scale) {
                        break;
                    }
                }
            }
            for k in 0..3 {
                let at = plot.at + along * (k as f64 * 4.4 - 11.0) - along.perp() * 4.0;
                let tint = self.dice.pick(&[[190, 74, 60, 255], [214, 178, 92, 255], [86, 120, 150, 255]]);
                self.put(id::STALL, at, facing(along.perp()), [1.0; 3], tint);
            }
            taken.push(p);
        }
    }

    fn inside_walls(&self, p: DVec2) -> bool {
        self.wall.is_empty()
            || (0..self.wall.len()).fold(false, |odd, k| {
                let (a, b) = (self.wall[k], self.wall[(k + 1) % self.wall.len()]);
                odd ^ ((a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x))
            })
    }

    /// The roof of a great building: the best the town has.
    fn roof(&mut self) -> [u8; 4] {
        let c = match self.site.style {
            Style::Gabled => [112, 104, 108],
            Style::Hipped => [176, 96, 64],
            Style::Flat => [236, 222, 196],
            Style::Huts => [186, 158, 98],
            Style::Longhouses => [120, 108, 78],
            Style::TreeCity => [96, 78, 64],
        };
        vary(c, 0.05, &mut self.dice)
    }

    /// A house's. Each quarter has its own tiles, with some others among them.
    fn roof_at(&mut self, p: DVec2) -> [u8; 4] {
        const RED: &[[u8; 3]] = &[[178, 84, 56], [164, 78, 54], [188, 98, 64]];
        const ORANGE: &[[u8; 3]] = &[[202, 118, 72], [192, 108, 70], [208, 130, 84]];
        const BROWN: &[[u8; 3]] = &[[142, 92, 66], [128, 84, 64], [152, 106, 78]];
        const SLATE: &[[u8; 3]] = &[[108, 106, 112], [122, 112, 110], [98, 98, 108]];
        const OCHRE: &[[u8; 3]] = &[[216, 152, 98], [204, 142, 96]];
        const WHITE: &[[u8; 3]] = &[[240, 230, 210], [232, 220, 198]];
        const SAND: &[[u8; 3]] = &[[226, 200, 158], [218, 188, 146]];
        const CLAY: &[[u8; 3]] = &[[206, 162, 122], [212, 176, 132]];
        const THATCH: &[[u8; 3]] = &[[186, 158, 98], [168, 142, 90], [198, 172, 112]];
        const BARK: &[[u8; 3]] = &[[98, 78, 62], [112, 88, 68], [86, 72, 64]];
        const VERDIGRIS: &[[u8; 3]] = &[[84, 128, 116], [72, 112, 108], [102, 138, 120]];
        const MOSS: &[[u8; 3]] = &[[130, 128, 82], [150, 130, 88], [118, 108, 78]];
        let quarters: &[&[[u8; 3]]] = match self.site.style {
            Style::Gabled => &[SLATE, BROWN, RED, RED, ORANGE],
            Style::Hipped => &[RED, ORANGE, ORANGE, OCHRE],
            Style::Flat => &[CLAY, SAND, SAND, WHITE],
            Style::Huts => &[THATCH],
            Style::Longhouses => &[MOSS, THATCH, BROWN],
            Style::TreeCity => &[BARK, BARK, VERDIGRIS, MOSS],
        };
        let salt = salt(self.site.seed, 0x70e4);
        let at = 0.5 + 0.75 * soft(p, 340.0, salt) + 0.2 * soft(p, 90.0, salt ^ 1) + if self.dice.chance(0.2) { self.dice.between(-0.5, 0.5) } else { 0.0 };
        let quarter = quarters[((at * quarters.len() as f64).max(0.0) as usize).min(quarters.len() - 1)];
        let c = self.dice.pick(quarter);
        vary(c, 0.08, &mut self.dice)
    }

    /// Keep and churches take their places before the side streets do.
    fn great_buildings(&mut self) {
        let middle = self.middle;
        let style = self.site.style;
        let people = self.site.people;
        let holy = if style == Style::Flat { id::TEMPLE } else { id::CHURCH };
        // Peoples of huts and longhouses have a great hall instead.
        let (holy, scale) = match style {
            Style::Huts | Style::Longhouses | Style::TreeCity => (id::LONGHOUSE, (1.3 + people as f64 / 8000.0).min(1.9)),
            _ => (holy, (0.55 + (people as f64 / 90_000.0).sqrt()).min(1.55)),
        };
        if style == Style::TreeCity {
            self.great_tree();
            self.tree_hall();
            self.tree_towers();
            return;
        }
        if people > 250 {
            // Beside the square, its front towards it.
            'out: for back in [4.0, 10.0, 18.0, 30.0] {
                for k in 0..24 {
                    let d = heading(k as f64 * TAU / 24.0 + 0.4);
                    let deep = self.foot[holy as usize].y as f64 * scale;
                    let at = middle + d * (self.square * 1.1 + deep + back);
                    if self.great(holy, at, facing(-d), scale) {
                        break 'out;
                    }
                }
            }
        }
        if self.site.capital || (people > 6000 && self.site.walls) {
            // The keep wants to look down on the town, but not stand in its middle.
            let mut spots: Vec<(f64, DVec2)> = (0..300)
                .map(|k| middle + heading(k as f64 * 2.39996) * self.radius * (0.25 + 0.65 * (k as f64 / 300.0).sqrt()))
                .filter(|&p| self.closeness(p) > 0.14 && self.inside_walls(p))
                .map(|p| (self.ground.height(p) - 14.0 * self.ground.slope(p) + 4.0 * soft(p, 200.0, 77), p))
                .collect();
            spots.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, p) in spots {
                if self.castle(p, (middle - p).normalize_or(DVec2::Y)) {
                    break;
                }
            }
        }
    }

    /// The town gathers around it: on a hill if there is one, near the market. From 80 m in a village to
    /// 300 m in a capital.
    fn great_tree(&mut self) {
        let middle = self.middle;
        let mut scale = (0.27 + 0.73 * (self.site.people as f64 / 90_000.0).sqrt()).min(1.0);
        for _ in 0..5 {
            let foot = 70.0 * scale;
            let mut spots: Vec<(f64, DVec2)> = (0..160)
                .map(|k| middle + heading(k as f64 * 2.39996) * (self.square + foot + 8.0 + 0.4 * self.radius * (k as f64 / 160.0).sqrt()))
                .filter(|&p| self.closeness(p) > 0.2 && self.inside_walls(p))
                .map(|p| (self.ground.height(p) - 20.0 * self.ground.slope(p) - 0.06 * p.distance(middle), p))
                .collect();
            spots.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, at) in spots {
                let plot = Plot { at, x: DVec2::X, half: DVec2::splat(foot) };
                if self.taken.free(&plot, 1.0) && self.buildable(&plot, 0.3) {
                    self.taken.plot(plot);
                    // Its widest balconies look at the market.
                    let turn = facing((middle - at).normalize_or(DVec2::X)) + 0.35;
                    self.put(id::GREAT_TREE, at, turn, [scale; 3], [70, 132, 116, 255]).far = true;
                    return;
                }
            }
            scale *= 0.72;
        }
    }

    fn tree_hall(&mut self) {
        let scale = (0.6 + (self.site.people as f64 / 90_000.0).sqrt()).min(1.4);
        for k in 0..40 {
            let d = heading(k as f64 * 2.39996 + 0.9);
            let at = self.middle + d * (self.square * 1.1 + 15.0 * scale + 1.5 * k as f64);
            if self.great(id::TREE_HALL, at, facing(-d), scale) {
                return;
            }
        }
    }

    /// Where people live: giant trees well apart from each other, with walkways from ring to ring.
    fn home_trees(&mut self) {
        // The ring of the model: its height and radius.
        const RING: (f64, f64) = (9.0, 11.0);
        if self.site.trees <= 0.0 {
            return;
        }
        let salt = salt(self.site.seed, 0x70e7);
        let step = 15.0;
        let n = (self.radius * 1.9 / step) as i32;
        let mut spots: Vec<(f64, DVec2)> = Vec::new();
        for (x, y) in (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))) {
            let p = (DVec2::new(x as f64, y as f64) + DVec2::new(self.dice.between(-0.5, 0.5), self.dice.between(-0.5, 0.5))) * step;
            // With fewer of them they stand in groves, houses between.
            let grove = 0.5 + 0.9 * soft(p, 150.0, salt) + self.dice.between(-0.25, 0.25);
            if self.closeness(p) > 0.03 && grove < 1.9 * self.site.trees - 0.4 * (1.0 - self.site.trees) {
                spots.push((self.dice.roll(), p));
            }
        }
        spots.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The last ones, by squares of 60 m: where, how large, how high the ring is, and bridges so far.
        let mut made: Vec<(DVec2, f64, f64, u32)> = Vec::new();
        let mut near: std::collections::BTreeMap<(i32, i32), Vec<usize>> = Default::default();
        let square = |p: DVec2| ((p.x / 60.0).floor() as i32, (p.y / 60.0).floor() as i32);
        for (_, p) in spots {
            let c = self.closeness(p).clamp(0.0, 1.0);
            let scale = self.dice.between(0.72, 1.12) * (0.9 + 0.25 * c);
            let (sx, sy) = square(p);
            let around: Vec<usize> = (-1..=1).flat_map(|y| (-1..=1).map(move |x| (sx + x, sy + y))).filter_map(|k| near.get(&k)).flatten().copied().collect();
            let apart = (44.0 + 14.0 * (1.0 - c)) * scale;
            let plot = Plot { at: p, x: DVec2::X, half: DVec2::splat(6.5 * scale) };
            if around.iter().any(|&k| made[k].0.distance(p) < apart) || !self.taken.free(&plot, 0.5) || !self.buildable(&plot, 0.3) {
                continue;
            }
            self.taken.plot(plot);
            let turn = self.dice.between(0.0, TAU);
            let high = scale * self.dice.between(0.9, 1.15);
            let leaf = self.dice.pick(&[[74, 128, 84], [60, 120, 104], [92, 136, 74], [70, 118, 78], [150, 142, 70]]);
            let tint = vary(leaf, 0.08, &mut self.dice);
            let ring = self.put(id::HOME_TREE, p, turn, [scale, scale, high], tint).ground + RING.0 * high;
            // From far away any tree of that size will do.
            let wide = 4.6 * scale;
            let far = self.put(id::ROUND_TREE, p, turn, [wide, wide, 5.0 * high], tint);
            (far.near, far.far) = (false, true);
            let me = made.len();
            let mut bridges = 0;
            for &k in &around {
                let (q, s, other, has) = made[k];
                let (gap, along) = (q.distance(p), (q - p).normalize());
                if bridges >= 2 || has >= 3 || gap > 74.0 || (ring - other).abs() > 1.3 {
                    continue;
                }
                let (from, to) = (p + along * (RING.1 * scale - 0.5), q - along * (RING.1 * s - 0.5));
                let b = self.put(id::ROPE_BRIDGE, from.midpoint(to), along.y.atan2_det(along.x), [from.distance(to), 1.1, 1.0], [255; 4]);
                b.ground = ring.midpoint(other);
                made[k].3 += 1;
                bridges += 1;
            }
            made.push((p, scale, ring, bridges));
            near.entry((sx, sy)).or_default().push(me);
        }
    }

    /// Slender towers all over the town, each with a bridge to the nearest others.
    fn tree_towers(&mut self) {
        let most = (self.site.people as usize / 900).clamp(2, 110);
        let mut made: Vec<(DVec2, f64, f64)> = Vec::new();
        for _ in 0..most * 12 {
            if made.len() >= most {
                break;
            }
            let p = heading(self.dice.between(0.0, TAU)) * self.radius * self.dice.roll().sqrt() * 1.2;
            let c = self.closeness(p).clamp(0.0, 1.0);
            let scale = self.dice.between(0.55, 1.0) * (0.7 + 0.9 * c);
            let plot = Plot { at: p, x: DVec2::X, half: DVec2::splat(4.6 * scale) };
            let apart = made.iter().all(|(q, s, _)| q.distance(p) > 15.0 * (scale + s));
            if c < 0.08 || !apart || !self.taken.free(&plot, 1.5) || !self.buildable(&plot, 0.3) {
                continue;
            }
            self.taken.plot(plot);
            let turn = self.dice.between(0.0, TAU);
            let high = scale * self.dice.between(0.8, 1.25);
            let tint = self.roof_at(p);
            let ground = self.put(id::TREE_TOWER, p, turn, [scale, scale, high], tint);
            ground.far = true;
            let floor = ground.ground + 38.0 * high;
            // From rim to rim; the lower floor sets the height, so that the bridge ends at the other's stem.
            let near = made.iter().filter(|(q, s, _)| q.distance(p) < 62.0 + 13.0 * (scale + s)).min_by(|a, b| a.0.distance_squared(p).total_cmp(&b.0.distance_squared(p))).copied();
            if let Some((q, s, other)) = near {
                let along = (q - p).normalize();
                let (from, to) = if floor < other { (p + along * 13.0 * scale, q - along * 2.0 * s) } else { (p + along * 2.0 * scale, q - along * 13.0 * s) };
                let long = from.distance(to);
                let b = self.put(id::ROPE_BRIDGE, from.midpoint(to), along.y.atan2_det(along.x), [long, 1.0, 1.0], [255; 4]);
                b.ground = floor.min(other);
            }
            made.push((p, scale, floor));
        }
    }

    /// A keep with its own ring of walls on a crag, the gate towards the market.
    fn castle(&mut self, at: DVec2, look: DVec2) -> bool {
        let scale = (0.8 + (self.site.people as f64 / 120_000.0).sqrt()).min(1.5);
        let rock = self.foot[id::CRAG as usize].x as f64 * scale;
        let ground = Plot { at, x: look, half: DVec2::splat(rock) };
        if !self.taken.free(&ground, 3.0) || !self.buildable(&ground, 0.3) {
            return false;
        }
        self.taken.plot(ground);
        // The crag's top is 9 m above its foot; what stands on it is lifted by that.
        let top = self.ground_at(at) + 9.0 * scale;
        let tint = self.roof();
        let turn = facing(look);
        self.put(id::CRAG, at, turn, [scale; 3], [150, 146, 132, 255]).far = true;
        let keep = at - look * 7.0 * scale;
        let mut raised = vec![(id::KEEP, keep, turn, [scale; 3])];
        const SIDES: usize = 9;
        let ring: Vec<DVec2> = (0..SIDES).map(|k| at + look.rotate(heading((k as f64 + 0.5) * TAU / SIDES as f64)) * 29.5 * scale).collect();
        for k in 0..SIDES {
            let (a, b) = (ring[k], ring[(k + 1) % SIDES]);
            let along = (b - a).normalize();
            let wall = along.y.atan2_det(along.x);
            raised.push((id::WALL_TOWER, a, wall, [0.9 * scale, 0.9 * scale, scale]));
            if k == SIDES - 1 {
                raised.push((id::GATE, a.midpoint(b), wall, [0.95 * scale, scale, scale]));
            } else {
                raised.push((id::WALL, a.midpoint(b), wall, [a.distance(b), 1.0, scale]));
            }
        }
        raised.push((id::TOWER, at + look.perp() * 17.0 * scale + look * 6.0 * scale, turn, [scale * 0.9; 3]));
        raised.push((id::LONGHOUSE, at - look.perp() * 17.0 * scale + look * 5.0 * scale, turn + FRAC_PI_2, [0.8 * scale; 3]));
        for (model, at, turn, size) in raised {
            let s = self.put(model, at, turn, size, tint);
            (s.ground, s.far) = (top, true);
        }
        // A way up from the nearest street.
        let gate = at + look * (rock + 1.0);
        let street = self.taken.dots_near(gate, 300.0).min_by(|a, b| a.at.distance_squared(gate).total_cmp(&b.at.distance_squared(gate))).copied();
        if let Some(d) = street.filter(|d| d.at.distance(gate) > 8.0) {
            self.add_street(even(&[at + look * 0.86 * rock, gate, d.at], 4.0), 2.6, true);
        }
        true
    }

    fn great(&mut self, model: u32, at: DVec2, turn: f64, scale: f64) -> bool {
        let p = self.plot(model, at, turn, scale);
        if !self.taken.free(&p, 2.0) || !self.buildable(&p, 0.2) {
            return false;
        }
        let tint = if model == id::TEMPLE { [86, 146, 150, 255] } else { self.roof() };
        self.put(model, at, turn, [scale; 3], tint).far = true;
        self.taken.plot(Plot { half: p.half + 2.5, ..p });
        true
    }

    /// Streets grow off streets until the town is full of them.
    fn side_streets(&mut self) {
        let small = self.site.people < 700;
        let mut next = self.branched;
        while next < self.streets.len() && self.streets.len() < 20_000 {
            let (line, half) = (self.streets[next].line.clone(), self.streets[next].half);
            next += 1;
            for side in [1.0, -1.0] {
                let mut s = self.dice.between(18.0, 40.0);
                while ((s / 4.0) as usize) < line.len() - 1 {
                    let k = (s / 4.0) as usize;
                    let c = self.closeness(line[k]);
                    // Blocks are smaller in the middle.
                    s += self.dice.between(0.8, 1.25) * if small { 75.0 } else { 78.0 - 32.0 * c.clamp(0.0, 1.0) };
                    if c < 0.06 {
                        continue;
                    }
                    let along = (line[k + 1] - line[k]).normalize_or(DVec2::X);
                    let out = along.perp() * side;
                    let lean = self.dice.between(-0.22, 0.22);
                    let dir = (out + along * lean).normalize();
                    self.grow(next - 1, line[k] + dir * half, dir);
                }
            }
        }
        self.branched = next;
    }

    /// Where a block came out too deep, one more street goes in from the nearest one.
    fn fill_in(&mut self) {
        let step = 24.0;
        let n = (self.radius * 1.8 / step) as i32;
        for reach in [64.0, 44.0] {
            for (x, y) in (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))) {
                let p = DVec2::new(x as f64, y as f64) * step;
                let c = self.closeness(p);
                if c < 0.1 || (c < 0.3 && reach < 50.0) || self.ground.wet(p) || self.taken.dots_near(p, reach).next().is_some() || !self.plots_open(p, 6.0) {
                    continue;
                }
                let near = self.taken.dots_near(p, 2.2 * reach).filter(|d| d.street != u32::MAX).min_by(|a, b| a.at.distance_squared(p).total_cmp(&b.at.distance_squared(p))).copied();
                if let Some(d) = near {
                    let dir = (p - d.at).normalize();
                    self.grow(d.street as usize, d.at + dir * d.r, dir);
                }
            }
        }
    }

    fn grow(&mut self, parent: usize, start: DVec2, mut dir: DVec2) {
        let me = self.streets.len() as u32;
        let bend = self.dice.between(-0.03, 0.03);
        let long = self.dice.between(90.0, 330.0);
        let (mut line, mut p, mut met) = (vec![start], start, false);
        while (line.len() as f64) * 4.0 < long {
            // Of a few directions the one that climbs least.
            let here = self.ground.height(p);
            let wobble = bend + 0.07 * soft(p, 70.0, me * 7 + 3);
            let climb = |a: f64| {
                let d = heading(a).rotate(dir);
                ((self.ground.height(p + d * 16.0) - here).abs() * 0.22 + a.abs() * 0.5, d)
            };
            dir = [0.0, 0.09, -0.09].map(|a| climb(wobble + a)).into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).expect("three ways").1;
            p += dir * 4.0;
            if self.closeness(p) < 0.03 || self.ground.wet(p + dir * 9.0) || self.ground.slope(p) > 0.28 {
                break;
            }
            // A plot in the way: a church, the wall.
            if !self.plots_open(p, 3.5) {
                break;
            }
            let from_parent = line.len() as f64 * 4.0;
            let ahead = self
                .taken
                .dots_near(p + dir * 7.0, 11.0)
                .filter(|d| d.street != parent as u32 || from_parent > 28.0)
                .min_by(|a, b| a.at.distance_squared(p).total_cmp(&b.at.distance_squared(p)))
                .copied();
            if let Some(d) = ahead {
                // Run into another street: a crossing ends here.
                let steps = (d.at.distance(p) / 4.0).round().max(1.0);
                let from = p;
                line.extend((0..=steps as usize).map(|k| from.lerp(d.at, k as f64 / steps)));
                met = true;
                break;
            }
            // Too close along another one: no room for houses between.
            let beside = self.taken.dots_near(p, 21.0).any(|d| d.street != parent as u32 || from_parent > 34.0);
            if beside && from_parent > 12.0 {
                break;
            }
            line.push(p);
        }
        if line.len() >= if met { 6 } else { 8 } {
            let c = self.closeness(line[line.len() / 2]).clamp(0.0, 1.0);
            self.add_street(line, 1.5 + 0.8 * c, false);
        }
    }

    fn plots_open(&self, p: DVec2, margin: f64) -> bool {
        let spot = Plot { at: p, x: DVec2::X, half: DVec2::splat(margin) };
        self.taken.no_plot(&spot)
    }

    /// Piers and boats where the town meets wide water.
    fn harbor(&mut self) {
        let (mut piers, mut lanes): (Vec<DVec2>, Vec<DVec2>) = (Vec::new(), Vec::new());
        let most = (2 + self.site.people as usize / 3500).min(18);
        let great = self.site.people > 40_000;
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
        for (_, k, out) in shore {
            let p = self.ground.at(k);
            if piers.len() >= most {
                break;
            }
            if piers.iter().any(|q| q.distance(p) < 42.0) {
                continue;
            }
            // The edge itself, finer than the raster.
            let mut edge = p;
            while !self.land.water(self.frame.dir(edge)) && edge.distance(p) < 2.0 * self.ground.cell {
                edge += out;
            }
            let sea = self.ground_at(edge + out * 12.0);
            let turn = facing(-out);
            let pieces = if great { self.dice.pick(&[5, 6, 7]) } else { self.dice.pick(&[3, 4, 5]) };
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
            self.quay(edge, out);
            for i in 0..pieces {
                let at = edge + out * (10.0 * i as f64 - 1.0);
                let s = self.put(id::PIER, at, turn, [1.3, 1.0, 1.0], [255; 4]);
                s.ground = sea;
                s.far = true;
            }
            for i in 0..pieces {
                for side in [-1.0, 1.0] {
                    if self.dice.chance(0.55) {
                        let at = edge + out * (10.0 * i as f64 + 6.0) + out.perp() * side * 4.6;
                        if self.land.water(self.frame.dir(at)) {
                            let scale = self.dice.between(0.8, 1.35);
                            let turn = out.y.atan2_det(out.x) + self.dice.between(-0.1, 0.1);
                            let s = self.put(id::BOAT, at, turn, [scale; 3], [236, 224, 198, 255]);
                            s.ground = sea;
                            s.far = true;
                        }
                    }
                }
            }
            piers.push(p);
        }
        // A few sails further out.
        for &p in piers.iter().take(6) {
            let d = heading(self.dice.between(0.0, TAU));
            let at = p + d * self.dice.between(90.0, 260.0);
            if (0..8).all(|k| self.ground.wet(at + heading(k as f64 * TAU / 8.0) * 25.0)) {
                let (turn, ground) = (self.dice.between(0.0, TAU), self.ground_at(at));
                let s = self.put(id::BOAT, at, turn, [1.5; 3], [236, 224, 198, 255]);
                s.ground = ground;
                s.far = true;
            }
        }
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

    fn mills(&mut self) {
        let mut water = 0;
        let mut wind = 0;
        let people = self.site.people as usize;
        for k in 0..900 {
            let p = heading(k as f64 * 2.39996) * self.radius * 1.5 * (k as f64 / 900.0).sqrt();
            if water < 1 + people / 9000 && self.closeness(p) > -0.5 && !self.ground.wet(p) {
                // Water to the west of the model, across from it land again: a river, not the sea.
                for a in 0..12 {
                    let out = heading(a as f64 * TAU / 12.0);
                    let bank = (4..16).map(|r| r as f64).find(|r| self.land.water(self.frame.dir(p + out * *r)));
                    let across = [40.0, 70.0, 100.0].iter().any(|r| !self.ground.wet(p + out * *r));
                    let Some(bank) = bank.filter(|_| across) else { continue };
                    let at = p + out * (bank - 5.0);
                    let turn = (-out).y.atan2_det((-out).x);
                    let house = Plot { at: at - out * 1.0, x: -out, half: DVec2::new(4.2, 3.6) };
                    if self.taken.free(&house, 1.0) && self.buildable(&house, 0.3) {
                        let tint = self.roof_at(at);
                        self.put(id::WATERMILL, at, turn, [1.0; 3], tint).far = true;
                        self.taken.plot(house);
                        water += 1;
                        break;
                    }
                }
            }
        }
        if matches!(self.site.style, Style::Gabled | Style::Hipped) {
            // Windmills outside, where it is higher than around.
            for k in 0..500 {
                let p = heading(k as f64 * 2.39996 + 1.0) * self.radius * (1.0 + 0.6 * k as f64 / 500.0);
                let c = self.closeness(p);
                let around = (0..8).map(|a| self.ground.height(p + heading(a as f64 * TAU / 8.0) * 90.0)).sum::<f64>() / 8.0;
                if wind < 1 + people / 6000 && c < -0.06 && self.ground.height(p) > around + 0.8 && self.stands.iter().all(|s| s.model != id::WINDMILL || s.at.distance(p) > 150.0) {
                    let turn = self.site.seed as f64 % TAU + self.dice.between(-0.2, 0.2);
                    if self.great(id::WINDMILL, p, turn, 1.0) {
                        wind += 1;
                    }
                }
            }
        }
    }

    fn house(&mut self, c: f64) -> (u32, f64) {
        let big = (self.site.people as f64 / 4000.0).clamp(0.25, 1.0);
        let r = self.dice.roll() - 0.55 * (c * big - 0.25);
        let model = match self.site.style {
            Style::Gabled => {
                if r < 0.16 { id::TOWN_HOUSE } else if r < 0.34 { id::TOWN_HOUSE_WIDE } else if r < 0.62 { id::HOUSE } else if r < 0.74 { id::HOUSE_L } else { id::COTTAGE }
            }
            Style::Hipped => {
                if r < 0.12 { id::TOWN_HOUSE_WIDE } else if r < 0.5 { id::HOUSE_HIP } else if r < 0.72 { id::HOUSE } else if r < 0.84 { id::HOUSE_L } else { id::COTTAGE }
            }
            Style::Flat => if r < 0.35 { id::FLAT_HOUSE_TALL } else { id::FLAT_HOUSE },
            Style::Huts => if r < 0.08 { id::LONGHOUSE } else { id::ROUND_HUT },
            Style::TreeCity => if r < 0.16 { id::DOME_HOUSE } else if r < 0.34 { id::STEEP_HOUSE } else if r < 0.6 { id::TRUNK_HOUSE } else { id::ROUND_HOUSE },
            Style::Longhouses => if r < 0.38 { id::LONGHOUSE } else if r < 0.6 { id::HOUSE } else { id::COTTAGE },
        };
        (model, self.dice.between(0.9, 1.1))
    }

    /// Along both sides of every street, main streets first.
    fn houses(&mut self) {
        let mut order: Vec<usize> = (0..self.streets.len()).collect();
        order.sort_by_key(|&k| !self.streets[k].main);
        for k in order {
            let (line, half, main) = (self.streets[k].line.clone(), self.streets[k].half, self.streets[k].main);
            for side in [1.0, -1.0] {
                let mut s = self.dice.between(2.0, 8.0);
                while ((s / 4.0) as usize) < line.len() - 1 {
                    let i = (s / 4.0) as usize;
                    let on = line[i].lerp(line[i + 1], s / 4.0 - i as f64);
                    let c = self.closeness(on);
                    // Some houses stand along the roads just outside.
                    let alone = if c > 0.04 { 1.0 } else if main && c > -0.16 { 0.35 } else { 0.0 };
                    // Most people of a tree city live in its trees.
                    let few = self.site.style == Style::TreeCity && self.dice.chance(self.site.trees * if main { 0.7 } else { 0.97 });
                    if few || alone == 0.0 || (c < 0.3 && self.dice.chance(1.0 - alone * (0.6 + 1.2 * c.max(0.0)))) {
                        s += 7.0;
                        continue;
                    }
                    let along = (line[(i + 2).min(line.len() - 1)] - line[i.saturating_sub(1)]).normalize_or(DVec2::X);
                    let out = along.perp() * side;
                    let (model, scale) = self.house(c);
                    let foot = self.foot[model as usize].as_dvec2() * scale;
                    let setback = 0.5 + if c < 0.35 { self.dice.between(0.5, 5.0) * (1.0 - c.max(0.0) * 2.0).max(0.1) } else { self.dice.between(0.0, 0.5) };
                    let at = on + along * foot.x + out * (half + setback + foot.y);
                    let turn = facing(-out) + if c < 0.3 { self.dice.between(-0.09, 0.09) } else { 0.0 };
                    if self.build(model, at, turn, scale, 0.25) {
                        // In the middle wall to wall, further out with gardens between.
                        let gap = if self.site.style == Style::TreeCity { self.dice.between(3.0, 8.0 + 20.0 * self.site.trees) } else if c > 0.42 { self.dice.between(0.0, 0.5) } else { self.dice.between(1.5, 11.0) * (1.25 - c.max(0.0) * 2.0).max(0.2) };
                        s += 2.0 * foot.x + gap;
                        if c < 0.4 && self.dice.chance(0.75) {
                            self.garden(at + out * (foot.y + 7.5), out, foot.x);
                        }
                    } else {
                        s += 2.5;
                    }
                }
            }
        }
    }

    pub fn build(&mut self, model: u32, at: DVec2, turn: f64, scale: f64, margin: f64) -> bool {
        let p = self.plot(model, at, turn, scale);
        if !self.taken.free(&p, margin) || !self.buildable(&p, 0.24) {
            return false;
        }
        let tint = self.roof_at(at);
        // Higher where the town is large and the place is in the middle.
        let tall = 1.0 + 0.28 * ((self.site.people as f64 / 20_000.0).min(1.0) * self.closeness(at).clamp(0.0, 1.0));
        let high = scale * self.dice.between(0.9, 1.14) * tall;
        self.put(model, at, turn, [scale, scale, high], tint);
        self.taken.plot(p);
        true
    }

    /// A bed of vegetables, sometimes a tree or two.
    fn garden(&mut self, at: DVec2, out: DVec2, half: f64) {
        let bed = Plot { at, x: out.perp(), half: DVec2::new(half * 0.9, 5.0) };
        if self.taken.free(&bed, 0.8) && self.buildable(&bed, 0.3) {
            let base = self.dice.pick(&[[122, 138, 70], [140, 128, 80], [104, 128, 62], [150, 146, 88]]);
            let color = vary(base, 0.08, &mut self.dice);
            let c = bed.corners();
            self.lie([c[0], c[1], c[2]], 0.12, [color; 3], false);
            self.lie([c[0], c[2], c[3]], 0.12, [color; 3], false);
            self.taken.plot(bed);
            if self.dice.chance(0.5) {
                let p = at + out * self.dice.between(-3.0, 4.0) + out.perp() * self.dice.between(-half, half);
                self.tree(p, 0.75);
            }
        }
    }

    pub fn tree(&mut self, p: DVec2, scale: f64) {
        let (model, size, tint) = match self.land.climate(self.frame.dir(p)) {
            // People plant and water what wouldn't grow there by itself: in deserts palms (the last of
            // the hot lands' trees).
            Climate::Desert if self.dice.chance(0.75) => woods::tree_of(Climate::Hot, 0.9, &mut self.dice),
            Climate::Desert | Climate::Bare => woods::tree(Climate::DrySummer, &mut self.dice),
            c => woods::tree(c, &mut self.dice),
        };
        let turn = self.dice.between(0.0, TAU);
        self.put(model, p, turn, size.map(|s| s as f64 * scale), tint);
    }

    /// Behind the fronts: small houses in the middle, trees further out.
    fn yards(&mut self) {
        let step = 8.5;
        let n = (self.radius * 1.8 / step) as i32;
        for (x, y) in (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))) {
            let p = (DVec2::new(x as f64, y as f64) + DVec2::new(self.dice.between(-0.5, 0.5), self.dice.between(-0.5, 0.5))) * step;
            let c = self.closeness(p);
            if c < 0.0 || self.ground.wet(p) {
                continue;
            }
            let trees = self.site.style == Style::TreeCity && self.site.trees > 0.3;
            if !trees && c > 0.3 && self.dice.chance(0.05 + 0.6 * c) && self.taken.dots_near(p, 30.0).next().is_some() {
                // In line with the houses around.
                let near = self.taken.nearest_plot(p).map_or(0.0, |x| x.y.atan2_det(x.x));
                let model = match self.site.style {
                    Style::Flat => id::FLAT_HOUSE,
                    Style::Huts => id::ROUND_HUT,
                    _ => id::COTTAGE,
                };
                let scale = self.dice.between(0.8, 1.0);
                if self.build(model, p, near, scale, 1.0) {
                    continue;
                }
            }
            if self.dice.chance(if trees { 0.3 } else { 0.42 - 0.34 * c }) && self.taken.open(p, 2.6) {
                let scale = self.dice.between(0.55, 0.9);
                self.tree(p, scale);
                self.taken.dot(Dot { at: p, r: 1.5, street: u32::MAX });
            }
        }
    }

    /// From far away: one model for every handful of houses.
    fn far_blocks(&mut self) {
        let cell = 36.0;
        let n = (self.ground.half / cell) as i32 + 1;
        let side = 2 * n + 1;
        let mut bins: Vec<Vec<usize>> = vec![Vec::new(); (side * side) as usize];
        for (k, s) in self.stands.iter().enumerate() {
            if s.near && !s.far && s.model <= id::LONGHOUSE {
                let q = (s.at / cell).round();
                bins[((q.y as i32 + n) * side + q.x as i32 + n) as usize].push(k);
            }
        }
        for bin in bins.into_iter().filter(|b| !b.is_empty()) {
            if bin.len() < 3 {
                for k in bin {
                    self.stands[k].far = true;
                }
                continue;
            }
            let at = bin.iter().map(|&k| self.stands[k].at).sum::<DVec2>() / bin.len() as f64;
            let like = *bin.iter().min_by(|a, b| self.stands[**a].at.distance_squared(at).total_cmp(&self.stands[**b].at.distance_squared(at))).expect("not empty");
            let (turn, tint) = (self.stands[like].turn, self.stands[like].tint);
            let wide = (bin.len() as f64 / 8.0).sqrt().clamp(0.55, 1.02);
            let model = if self.site.style == Style::Flat { id::FAR_FLAT_HOUSES } else { id::FAR_HOUSES };
            let high = if self.site.style == Style::Huts { 0.5 } else { 0.72 + 0.35 * self.closeness(at).clamp(0.0, 1.0) };
            let s = self.put(model, at, turn, [wide, wide, high], tint);
            (s.near, s.far) = (false, true);
        }
    }

    pub fn lie(&mut self, at: [DVec2; 3], above: f32, color: [[u8; 4]; 3], far: bool) {
        let ground = at.map(|p| self.ground_at(p) as f32);
        // Counter-clockwise from above.
        if (at[1] - at[0]).perp_dot(at[2] - at[0]) >= 0.0 {
            self.lies.push(Lies { at, ground, above, color, far });
        } else {
            self.lies.push(Lies { at: [at[0], at[2], at[1]], ground: [ground[0], ground[2], ground[1]], above, color: [color[0], color[2], color[1]], far });
        }
    }

    /// Streets as bands on the ground, bridges where they cross water, and trodden earth between.
    fn pave(&mut self) {
        let town = self.site.people >= 1200;
        let streets = std::mem::take(&mut self.streets);
        for s in &streets {
            let n = s.line.len();
            let side = |k: usize| (s.line[(k + 1).min(n - 1)] - s.line[k.saturating_sub(1)]).normalize_or(DVec2::X).perp() * s.half;
            // Every third point is enough for the eye, and for the ground's shape.
            let mut picks: Vec<usize> = (0..n).step_by(if s.main { 2 } else { 3 }).collect();
            if picks.last() != Some(&(n - 1)) {
                picks.push(n - 1);
            }
            let mut wet = Vec::new();
            for w in picks.windows(2) {
                let (a, b) = (s.line[w[0]], s.line[w[1]]);
                let middle = a.midpoint(b);
                if self.land.water(self.frame.dir(middle)) {
                    wet.push((a, b));
                    continue;
                }
                // Main roads fade at the edge of the plan, where the map's own line goes on.
                let edge = self.ground.half * 0.95;
                let fade = |p: DVec2| ((edge - p.abs().max_element()) / 90.0).clamp(0.0, 1.0);
                let color = |p: DVec2, w: &Self| {
                    let c = if town { w.closeness(p).clamp(0.0, 0.25) * 4.0 } else { 0.0 };
                    let mix = |k: usize| (DIRT[k] as f64 + (PAVED[k] as f64 - DIRT[k] as f64) * c) as u8;
                    [mix(0), mix(1), mix(2), (255.0 * fade(p)) as u8]
                };
                let (ca, cb) = (color(a, self), color(b, self));
                let (p, q, r, t) = (a - side(w[0]), b - side(w[1]), b + side(w[1]), a + side(w[0]));
                let above = if s.main { 0.28 } else { 0.24 };
                self.lie([p, q, r], above, [ca, cb, cb], s.main);
                self.lie([p, r, t], above, [ca, cb, ca], s.main);
            }
            // A run over water becomes a bridge, unless it is too wide for one.
            let mut from = 0;
            while from < wet.len() {
                let mut to = from;
                while to + 1 < wet.len() && wet[to].1 == wet[to + 1].0 {
                    to += 1;
                }
                let (a, b) = (wet[from].0, wet[to].1);
                let long = a.distance(b);
                if long < 90.0 && s.main {
                    let along = (b - a) / long;
                    let parts = ((long + 4.0) / 10.0).ceil();
                    let ground = self.ground_at(a - along * 3.0).max(self.ground_at(b + along * 3.0));
                    for k in 0..parts as usize {
                        let at = a - along * 2.0 + along * (long + 4.0) * ((k as f64 + 0.5) / parts);
                        let piece = self.put(id::BRIDGE, at, along.y.atan2_det(along.x), [(long + 4.0) / parts / 10.0, s.half / 2.2, 1.0], [255; 4]);
                        (piece.ground, piece.far) = (ground - 0.9, true);
                    }
                }
                from = to + 1;
            }
        }
        self.streets = streets;
        // The ground between the houses, fading out at the rim; finer where there is water near.
        let n = (self.ground.half / 24.0) as i32 - 1;
        for (x, y) in (-n..n).flat_map(|y| (-n..n).map(move |x| (x, y))) {
            let p = DVec2::new(x as f64, y as f64) * 24.0;
            if (0..9).any(|k| self.ground.wet(p + DVec2::new((k % 3) as f64, (k / 3) as f64) * 12.0)) {
                for k in 0..16 {
                    self.earth(p + DVec2::new((k % 4) as f64, (k / 4) as f64) * 6.0, 6.0);
                }
            } else {
                self.earth(p, 24.0);
            }
        }
    }

    fn earth(&mut self, at: DVec2, step: f64) {
        let p = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(a, b)| at + DVec2::new(a, b) * step);
        let c = p.map(|p| (self.closeness(p) + 0.03).clamp(0.0, 0.3) / 0.3);
        if c.iter().all(|c| *c <= 0.0) {
            return;
        }
        let base = match self.site.style {
            Style::Flat => [208, 184, 142],
            Style::TreeCity => MOSSY,
            _ => YARD,
        };
        let color = [0, 1, 2, 3].map(|k| {
            let busy = (self.site.people as f64 / 8000.0).clamp(0.6, 1.0);
            let trodden = if base == MOSSY { 0.12 } else { busy } * c[k] * (1.3 * self.closeness(p[k])).clamp(0.0, 1.0);
            let mix = |i: usize| (base[i] as f64 * (0.97 + 0.05 * soft(p[k], 60.0, 9)) * (1.0 - trodden) + DIRT[i] as f64 * trodden) as u8;
            [mix(0), mix(1), mix(2), (c[k] * 225.0) as u8]
        });
        // Only the small ones are near water.
        let is_wet = p.map(|p| step < 24.0 && self.land.water(self.frame.dir(p)));
        for t in [[0, 1, 2], [0, 2, 3]] {
            if t.iter().all(|k| !is_wet[*k]) {
                self.lie(t.map(|k| p[k]), 0.05, t.map(|k| color[k]), true);
            } else {
                self.earth_to_shore(t.map(|k| (p[k], color[k], is_wet[k])));
            }
        }
    }

    /// What is dry of a triangle with corners in the water.
    fn earth_to_shore(&mut self, t: [(DVec2, [u8; 4], bool); 3]) {
        let mut dry = Vec::with_capacity(4);
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if !a.2 {
                dry.push((a.0, a.1));
            }
            if a.2 != b.2 {
                // The shore between them, by halving.
                let (mut land, mut sea) = if a.2 { (b.0, a.0) } else { (a.0, b.0) };
                for _ in 0..5 {
                    let middle = 0.5 * (land + sea);
                    if self.land.water(self.frame.dir(middle)) { sea = middle } else { land = middle }
                }
                dry.push((land, if a.2 { b.1 } else { a.1 }));
            }
        }
        for k in 2..dry.len() {
            let corners = [dry[0], dry[k - 1], dry[k]];
            self.lie(corners.map(|c| c.0), 0.05, corners.map(|c| c.1), true);
        }
    }

    /// Trees along the roads outside, here and there in rows.
    pub fn avenues(&mut self) {
        let salt = salt(self.site.seed, 0x70e5);
        for line in self.road_ways() {
            for k in (2..line.len().saturating_sub(1)).step_by(3) {
                let along = (line[k + 1] - line[k]).normalize_or(DVec2::X);
                let c = self.closeness(line[k]);
                if c > -0.02 || soft(line[k], 260.0, salt) < 0.05 {
                    continue;
                }
                for side in [-1.0, 1.0] {
                    let p = line[k] + along.perp() * side * 6.5;
                    if self.taken.open(p, 1.6) && !self.ground.wet(p) && self.dice.chance(0.85) {
                        self.tree(p, 0.85);
                    }
                }
            }
        }
    }

    pub fn near_road(&self, p: DVec2, r: f64) -> bool {
        self.taken.dots_near(p, r).next().is_some()
    }

    pub fn road_ways(&self) -> Vec<Vec<DVec2>> {
        self.streets.iter().filter(|s| s.main).map(|s| s.line.clone()).collect()
    }
}
