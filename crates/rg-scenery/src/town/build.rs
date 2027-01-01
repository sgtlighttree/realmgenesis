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
        // People to a hectare: from 45 in a village to 150 in a big town.
        let dense = (45.0 + 105.0 * ((people / 300.0).ln_det() / 4.0).clamp(0.0, 1.0)).min(150.0);
        let mut area = people / dense * 1e4;
        // How many houses fit depends on slopes and water: try, and take more or less ground.
        let want = people / 4.3;
        let mut tries = 0;
        loop {
            let w = Works::plan(site, land, area);
            let houses = w.stands.iter().filter(|s| s.model <= id::LONGHOUSE).count().max(1) as f64;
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
            square: (7.0 + 0.035 * radius + (site.people as f64).sqrt() * 0.03).min(34.0),
            ground,
        };
        let market = w.market();
        w.main_roads(market, area);
        w.market_square();
        if site.walls {
            w.walls();
        }
        w.great_buildings();
        w.side_streets();
        w.fill_in();
        w.side_streets();
        w.harbor();
        w.mills();
        w.houses();
        w.yards();
        w
    }

    /// What the houses don't depend on.
    fn finish(mut self) -> Town {
        self.far_blocks();
        self.pave();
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
            self.add_street(line, if village { 2.2 } else { 3.3 }, true);
        }
        let easy: Vec<bool> = road.iter().map(Option::is_some).collect();
        let (cost, _) = self.ground.travel(start, &easy, seed);
        let dry = |k: &usize| !self.ground.water[*k] && self.ground.slope(self.ground.at(*k)) < 0.3;
        let mut order: Vec<usize> = (0..cost.len()).filter(dry).collect();
        order.sort_by(|a, b| cost[*a].total_cmp(&cost[*b]));
        let cells = (area / (self.ground.cell * self.ground.cell)) as usize;
        let rim = cost[order[cells.min(order.len() - 1)]].max(1.0);
        self.close = cost.iter().map(|c| (1.0 - c / rim).max(-3.0)).collect();
        // The market is the middle of everything from here on.
        self.wall = vec![market];
    }

    fn market_square(&mut self) {
        let market = self.wall[0];
        self.wall.clear();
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

    /// The walls follow the town's shape, drawn a little tighter than its rim so that some houses
    /// along the roads stay outside.
    fn walls(&mut self) {
        let market = self.streets[self.streets.len() - 1].line.iter().sum::<DVec2>() / self.streets[self.streets.len() - 1].line.len() as f64;
        const N: usize = 96;
        let mut r: Vec<f64> = (0..N)
            .map(|k| {
                let d = heading(k as f64 / N as f64 * TAU);
                let mut r = self.square + 20.0;
                while self.closeness(market + d * r) > 0.1 && !self.ground.wet(market + d * (r + 14.0)) && r < self.radius * 1.8 {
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

    fn inside_walls(&self, p: DVec2) -> bool {
        self.wall.is_empty()
            || (0..self.wall.len()).fold(false, |odd, k| {
                let (a, b) = (self.wall[k], self.wall[(k + 1) % self.wall.len()]);
                odd ^ ((a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x))
            })
    }

    fn roof(&mut self) -> [u8; 4] {
        let c = match self.site.style {
            Style::Gabled => self.dice.pick(&[[172, 86, 56], [158, 78, 54], [186, 104, 66], [142, 92, 66], [124, 96, 82]]),
            Style::Hipped => self.dice.pick(&[[196, 116, 76], [206, 132, 88], [182, 102, 68]]),
            Style::Flat => self.dice.pick(&[[226, 200, 158], [236, 222, 196], [212, 176, 132], [222, 188, 148]]),
            Style::Huts => self.dice.pick(&[[186, 158, 98], [168, 142, 90], [198, 172, 112]]),
            Style::Longhouses => self.dice.pick(&[[134, 126, 84], [150, 128, 88], [120, 108, 78]]),
        };
        vary(c, 0.09, &mut self.dice)
    }

    /// Keep and churches take their places before the side streets do.
    fn great_buildings(&mut self) {
        let market = self.streets[self.streets.len() - 1].line.clone();
        let middle = market.iter().sum::<DVec2>() / market.len() as f64;
        let style = self.site.style;
        let people = self.site.people;
        let holy = if style == Style::Flat { id::TEMPLE } else { id::CHURCH };
        if people > 400 && matches!(style, Style::Gabled | Style::Hipped | Style::Flat) {
            let scale = (0.5 + people as f64 / 16_000.0).clamp(0.55, 1.15);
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
            for _ in 0..(people / 7000).min(8) {
                for _ in 0..60 {
                    let p = middle + heading(self.dice.between(0.0, TAU)) * self.radius * self.dice.between(0.3, 0.9);
                    let lonely = self.stands.iter().filter(|s| s.model == holy).all(|s| s.at.distance(p) > 230.0);
                    let turn = self.dice.between(0.0, TAU);
                    let scale = self.dice.between(0.5, 0.68);
                    if lonely && self.closeness(p) > 0.2 && self.inside_walls(p) && self.great(holy, p, turn, scale) {
                        break;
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
            let scale = (0.85 + people as f64 / 90_000.0).min(1.35);
            for (_, p) in spots {
                if self.great(id::KEEP, p, facing((middle - p).normalize_or(DVec2::Y)), scale) {
                    for k in 0..3 {
                        let d = (p - middle).normalize_or(DVec2::X);
                        let at = p + d * 2.0 + d.perp() * (k as f64 - 1.0) * 34.0 * scale;
                        if k != 1 {
                            self.great(id::TOWER, at, 0.0, scale * 0.9);
                        }
                    }
                    break;
                }
            }
        }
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
        while next < self.streets.len() && self.streets.len() < 2500 {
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
        let mut piers: Vec<DVec2> = Vec::new();
        let most = 2 + self.site.people as usize / 3500;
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
            let pieces = self.dice.pick(&[3, 4, 5]);
            for i in 0..pieces {
                let at = edge + out * (10.0 * i as f64 + 2.0);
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
                        let tint = self.roof();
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
                    if alone == 0.0 || (c < 0.3 && self.dice.chance(1.0 - alone * (0.6 + 1.2 * c.max(0.0)))) {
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
                        let gap = if c > 0.42 { self.dice.between(0.0, 0.5) } else { self.dice.between(1.5, 11.0) * (1.25 - c.max(0.0) * 2.0).max(0.2) };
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
        let tint = self.roof();
        let high = scale * self.dice.between(0.94, 1.12);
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
        let climate = match self.land.climate(self.frame.dir(p)) {
            // People plant and water what wouldn't grow there by itself.
            Climate::Desert if self.dice.chance(0.8) => Climate::Hot,
            Climate::Desert | Climate::Bare => Climate::DrySummer,
            c => c,
        };
        let (model, size, tint) = woods::tree(climate, &mut self.dice);
        let turn = self.dice.between(0.0, TAU);
        self.put(model, p, turn, size.map(|s| s as f64 * scale), tint);
    }

    /// Behind the fronts: small houses in the middle, trees further out.
    fn yards(&mut self) {
        let step = 8.5;
        let n = (self.radius * 1.8 / step) as i32;
        for (x, y) in (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))) {
            let p = (DVec2::new(x as f64, y as f64) + DVec2::new(self.dice.between(-0.4, 0.4), self.dice.between(-0.4, 0.4))) * step;
            let c = self.closeness(p);
            if c < 0.0 || self.ground.wet(p) {
                continue;
            }
            if c > 0.3 && self.dice.chance(0.1 + 0.7 * c) && self.taken.dots_near(p, 34.0).next().is_some() {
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
            if self.dice.chance(0.42 - 0.34 * c) && self.taken.open(p, 2.6) {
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
                let color = |p: DVec2, w: &Self| {
                    let c = if town { w.closeness(p).clamp(0.0, 0.25) * 4.0 } else { 0.0 };
                    let mix = |k: usize| (DIRT[k] as f64 + (PAVED[k] as f64 - DIRT[k] as f64) * c) as u8;
                    [mix(0), mix(1), mix(2), 255]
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
        if c.iter().all(|c| *c <= 0.0) || p.iter().any(|p| self.ground.wet(*p)) {
            return;
        }
        let base = if self.site.style == Style::Flat { [208, 184, 142] } else { YARD };
        let color = [0, 1, 2, 3].map(|k| {
            let trodden = 0.6 * c[k] * self.closeness(p[k]).clamp(0.0, 1.0);
            let mix = |i: usize| (base[i] as f64 * (0.97 + 0.05 * soft(p[k], 60.0, 9)) * (1.0 - trodden) + DIRT[i] as f64 * trodden) as u8;
            [mix(0), mix(1), mix(2), (c[k] * 225.0) as u8]
        });
        self.lie([p[0], p[1], p[2]], 0.05, [color[0], color[1], color[2]], true);
        self.lie([p[0], p[2], p[3]], 0.05, [color[0], color[2], color[3]], true);
    }

    pub fn near_road(&self, p: DVec2, r: f64) -> bool {
        self.taken.dots_near(p, r).next().is_some()
    }

    pub fn road_ways(&self) -> Vec<Vec<DVec2>> {
        self.streets.iter().filter(|s| s.main).map(|s| s.line.clone()).collect()
    }
}
