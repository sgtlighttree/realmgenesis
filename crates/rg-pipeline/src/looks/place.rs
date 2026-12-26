//! Where mountains, hills, trees, reeds and dunes stand: where the ground and the climate have
//! them. High mountains first, along their crests; lower ones fill the flanks.

use super::look::SymbolStyle;
use super::marks::{self, Box, Marks};
use super::page::Page;
use super::pen::Dice;
use super::survey::{Survey, step};
use super::symbols::{Drawing, Kind, Shape, draw};
use crate::World;
use glam::DVec2;

/// A symbol on the page.
pub struct Symbol {
    pub kind: Kind,
    /// Middle of its foot.
    pub at: DVec2,
    pub shape: Shape,
}

impl Symbol {
    pub fn draw(&self, seed: u64) -> Drawing {
        let mut dice = Dice::new(seed, (self.at.x * 16.0) as i64, (self.at.y * 16.0) as i64);
        draw(self.kind, self.at, self.shape, &mut dice)
    }

    pub fn body(&self) -> Box {
        Box::upright(self.at - DVec2::new(0.0, self.shape.height * 0.42), DVec2::new(self.shape.size * 0.74, self.shape.height * 0.8))
    }
}

/// Keeps those already placed in squares, to find the neighbours quickly.
struct Crowd {
    side: f64,
    cols: usize,
    cells: Vec<Vec<(DVec2, DVec2)>>,
}

impl Crowd {
    fn new(page: &Page, side: f64) -> Self {
        let [cols, rows] = (page.size / side).ceil().to_array().map(|v| v as usize + 2);
        Self { side, cols, cells: vec![Vec::new(); cols * rows] }
    }

    fn cell(&self, p: DVec2) -> (usize, usize) {
        let q = (p / self.side).max(DVec2::ZERO);
        ((q.x as usize).min(self.cols - 1), (q.y as usize).min(self.cells.len() / self.cols - 1))
    }

    /// Is there nobody within `room` (half width, half height)? Both keep their distance.
    fn free(&self, p: DVec2, room: DVec2) -> bool {
        let (x, y) = self.cell(p);
        let near = |v: usize, n: usize| v.saturating_sub(1)..=(v + 1).min(n - 1);
        near(y, self.cells.len() / self.cols).flat_map(|y| near(x, self.cols).map(move |x| y * self.cols + x)).flat_map(|k| &self.cells[k]).all(|(q, r)| ((p - *q) / (room + *r)).length_squared() >= 1.0)
    }

    fn add(&mut self, p: DVec2, room: DVec2) {
        let (x, y) = self.cell(p);
        self.cells[y * self.cols + x].push((p, room));
    }
}

/// Low ground stays empty; how mountainous a place is, 0..1.
fn mountains_at(s: &Survey, p: DVec2) -> f32 {
    let (rough, high) = (s.rough.get(p), s.calm.get(p));
    step(150.0, 330.0, rough) * step(350.0, 1000.0, high + rough)
}

fn hills_at(s: &Survey, p: DVec2) -> f32 {
    let rough = s.rough.get(p);
    step(60.0, 170.0, rough)
}

/// How rough land must be at least to get mountains, so that they cover at most `MOST` of it. A point
/// of a map of the world holds whole ranges, and nearly all of it would count as mountains.
fn mountain_bar(page: &Page, s: &Survey) -> f32 {
    const MOST: f64 = 0.22;
    let [nx, ny] = ((page.map[1] - page.map[0]) / 4.0).to_array().map(|v| v as usize);
    let land: Vec<DVec2> = (0..nx * ny).map(|k| page.map[0] + DVec2::new((k % nx) as f64 + 0.5, (k / nx) as f64 + 0.5) * 4.0).filter(|&p| s.is_land(p)).collect();
    let mut rough: Vec<f32> = land.iter().filter(|&&p| mountains_at(s, p) > 0.3).map(|&p| s.rough.get(p)).collect();
    let most = (land.len() as f64 * MOST) as usize;
    if rough.len() <= most {
        return 0.0;
    }
    rough.sort_by(|a, b| b.total_cmp(a));
    rough[most]
}

/// Mountains and hills, from north to south so that those in front cover those behind. They are
/// marked as taken.
pub fn heights(world: &World, volcanoes: &[DVec2], page: &Page, s: &Survey, style: &SymbolStyle, marks: &mut Marks) -> Vec<Symbol> {
    let mut out: Vec<Symbol> = Vec::new();
    // Every place that may get one, the most important first.
    let mut wanted: Vec<(f32, DVec2, Kind)> = Vec::new();
    let bar = mountain_bar(page, s);
    let step_pt = 2.0;
    let [nx, ny] = ((page.map[1] - page.map[0]) / step_pt).to_array().map(|v| v as usize);
    for k in 0..nx * ny {
        let mut dice = Dice::new(1, (k % nx) as i64, (k / nx) as i64);
        let p = page.map[0] + DVec2::new((k % nx) as f64 + dice.unit(), (k / nx) as f64 + dice.unit()) * step_pt;
        if !s.is_land(p) {
            continue;
        }
        let m = mountains_at(s, p);
        if m > 0.3 && s.rough.get(p) >= bar {
            wanted.push((1.0e4 + s.height.get(p) + m * 500.0, p, Kind::Mountain));
        } else if hills_at(s, p) > 0.3 + 0.55 * patches(world, page, p, 46.0, 0x4111) {
            // Not in order of height: hills in rows would look like the scales of a fish.
            wanted.push((dice.range(0.0, 400.0) as f32, p, Kind::Hill));
        }
    }
    wanted.extend(volcanoes.iter().map(|&p| (1.0e6, p, Kind::Volcano)));
    wanted.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut crowd = Crowd::new(page, 40.0 * style.size.max(0.5));
    for (_, p, kind) in wanted {
        let mut dice = Dice::new(2, (p.x * 8.0) as i64, (p.y * 8.0) as i64);
        let pen = style.pen;
        let shape = if kind != Kind::Hill {
            // By height, but also by how it stands out: a high plateau's edge isn't an Everest.
            let big = (0.62 * step(900.0, 4200.0, s.height.get(p)) + 0.38 * step(250.0, 900.0, s.rough.get(p))) as f64;
            let size = (12.5 + 15.5 * big) * style.size * dice.range(0.9, 1.1);
            Shape { size, height: size * (0.6 + 0.22 * big) * dice.range(0.92, 1.08), line: pen * (0.8 + 0.35 * big) }
        } else {
            let steep = hills_at(s, p) as f64;
            let size = (8.0 + 7.5 * steep) * dice.range(0.8, 1.2) * style.size;
            Shape { size, height: size * (0.27 + 0.16 * steep) * dice.range(0.9, 1.1), line: pen * 0.8 }
        };
        let room = if kind != Kind::Hill { DVec2::new(shape.size * 0.36, shape.height * 0.25) } else { DVec2::new(shape.size * 0.72, shape.height * 1.15) };
        if !crowd.free(p, room) {
            continue;
        }
        // Smaller where a coast or a river is close.
        for smaller in [1.0, 0.78, 0.6] {
            let shape = Shape { size: shape.size * smaller, height: shape.height * smaller, ..shape };
            let symbol = Symbol { kind, at: p + DVec2::new(0.0, shape.height * 0.4), shape };
            if kind == Kind::Hill && smaller < 0.7 || !stands(page, s, marks, &symbol) {
                continue;
            }
            marks.fill(&symbol.body(), if kind != Kind::Hill { marks::PEAK } else { marks::HILL });
            crowd.add(p, room * smaller);
            out.push(symbol);
            break;
        }
    }
    out.sort_by(|a, b| a.at.y.total_cmp(&b.at.y).then(a.at.x.total_cmp(&b.at.x)));
    out
}

/// Is there dry land under it, and nothing it would hide?
fn stands(page: &Page, s: &Survey, marks: &Marks, symbol: &Symbol) -> bool {
    let (w, h) = (symbol.shape.size, symbol.shape.height);
    let foot = [(-0.5, 0.0), (-0.25, 0.04), (0.0, 0.05), (0.25, 0.04), (0.5, 0.0), (-0.3, -0.4), (0.3, -0.4), (0.0, -1.0)];
    let inside = |b: &Box| b.corners().iter().all(|&c| page.on_map(c));
    let body = symbol.body();
    foot.iter().all(|&(x, y)| s.is_land(symbol.at + DVec2::new(x * w, y * h)))
        && inside(&Box::upright(symbol.at - DVec2::new(0.0, h * 0.5), DVec2::new(w, h * 1.1)))
        && !marks.meets(&body.wider(1.0), marks::TOWN | marks::BOX | marks::NAME | marks::LANDMARK)
        && !body.points().any(|p| marks.at(p) & (marks::RIVER | marks::SOURCE) == marks::RIVER)
}

/// Smooth noise, 0..1, with waves about `long` points.
fn patches(world: &World, page: &Page, p: DVec2, long: f64, stream: u32) -> f32 {
    let salt = rg_noise::salt(world.params.tectonics.seed, stream);
    let q = (p - page.map[0]) / long;
    let at = |k: f64| rg_noise::gradient3(glam::DVec3::new(q.x * k, q.y * k, 0.37 + k), salt);
    ((at(1.0) + 0.5 * at(2.1) + 0.25 * at(4.3)) * 0.9 + 0.5).clamp(0.0, 1.0) as f32
}

/// What grows at a place, if anything.
type Choose<'a> = &'a dyn Fn(DVec2, &mut Dice) -> Option<(Kind, Shape)>;

/// Trees, reeds, dunes and grass, where nothing else is.
pub fn growth(world: &World, page: &Page, s: &Survey, style: &SymbolStyle, marks: &Marks) -> Vec<Symbol> {
    let mut out = Vec::new();
    let taken = marks::RIVER | marks::ROAD | marks::TOWN | marks::NAME | marks::PEAK | marks::HILL | marks::BOX | marks::COAST | marks::LANDMARK;
    let pen = style.pen;
    // Rows of places, every other one moved by half a step.
    let mut rows = |step: DVec2, salt: u64, choose: Choose| {
        let step = step * style.size;
        let [nx, ny] = ((page.map[1] - page.map[0]) / step).to_array().map(|v| v as i64);
        for y in 0..=ny {
            for x in 0..=nx {
                let mut dice = Dice::new(salt, x, y);
                let p = page.map[0] + step * DVec2::new(x as f64 + 0.5 * (y % 2) as f64 + dice.off(0.32), y as f64 + dice.off(0.34));
                if !s.is_land(p) {
                    continue;
                }
                let Some((kind, shape)) = choose(p, &mut dice) else { continue };
                let body = Box::upright(p - DVec2::new(0.0, shape.height * 0.45), DVec2::new(shape.size, shape.height));
                let dry = body.corners().iter().all(|&c| page.on_map(c) && s.is_land(c));
                if dry && !marks.meets(&body.wider(0.6), taken) {
                    out.push(Symbol { kind, at: p, shape });
                }
            }
        }
    };
    rows(DVec2::new(5.4, 3.5), 11, &|p, dice| {
        let c = s.cover(p);
        let trees = c.broadleaf + c.conifer + c.jungle;
        // Woods lie in patches; the wetter it is, the more of them and the larger.
        let limit = 1.0 - trees * style.woods as f32 * 0.95;
        if trees < 0.12 || patches(world, page, p, 62.0, 0x7EE5) < limit * 0.92 + 0.02 || s.rough.get(p) > 330.0 {
            return None;
        }
        let mix = patches(world, page, p, 40.0, 0x3112) * trees;
        let kind = if mix < c.conifer { Kind::Conifer } else if mix < c.conifer + c.jungle { Kind::Jungle } else { Kind::Broadleaf };
        let size = dice.range(5.2, 6.8) * style.size;
        Some((kind, Shape { size, height: size * dice.range(0.98, 1.16), line: pen * 0.62 }))
    });
    rows(DVec2::new(15.0, 7.5), 12, &|p, dice| {
        let flat = s.rough.get(p) < 26.0 && s.height.get(p) < 220.0 && (s.inland.get(p) < 12.0);
        let wet = s.cover(p).wet * patches(world, page, p, 50.0, 0x3A2) > 0.42;
        (flat && wet).then(|| (Kind::Swamp, Shape { size: 11.0 * style.size * dice.range(0.9, 1.1), height: 5.0 * style.size, line: pen * 0.8 }))
    });
    rows(DVec2::new(19.0, 8.5), 13, &|p, dice| {
        let sand = s.cover(p).desert > 0.5 && s.rough.get(p) < 90.0 && patches(world, page, p, 70.0, 0xD0E) > 0.42;
        sand.then(|| (Kind::Dune, Shape { size: 15.0 * style.size * dice.range(0.75, 1.1), height: 4.2 * style.size, line: pen * 0.8 }))
    });
    rows(DVec2::new(17.0, 10.0), 14, &|p, dice| {
        let some = s.cover(p).grass > 0.4 && s.rough.get(p) < 90.0 && patches(world, page, p, 45.0, 0x68A) > 0.55;
        (some && dice.chance(0.6)).then_some((Kind::Grass, Shape { size: 4.6 * style.size, height: 3.4 * style.size, line: pen * 0.7 }))
    });
    // Dunes and reeds don't stand among trees.
    let mut crowd = Crowd::new(page, 24.0);
    out.retain(|t| {
        let room = DVec2::new(t.shape.size * 0.25, t.shape.height * 0.25);
        let free = crowd.free(t.at, room);
        if free {
            crowd.add(t.at, room);
        }
        free
    });
    out.sort_by(|a, b| a.at.y.total_cmp(&b.at.y).then(a.at.x.total_cmp(&b.at.x)));
    out
}
