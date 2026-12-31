//! Mountains, hills, trees and dunes for the live view in a drawn look. Finished maps place theirs
//! on the page (`place.rs`); here they stand on the ground, at places that stay the same however the
//! planet is turned. What they are and how large follows the same rules.

use super::draw::write_drawing;
use super::look::SymbolStyle;
use super::out::Out;
use super::pen::Dice;
use super::survey::{Cover, cover_of, step};
use super::symbols::{Kind, Shape, draw};
use super::{Rgba, draw_tree, tree_of};
use crate::World;
use crate::alive::LandmarkKind;
use crate::export_raster::Ground;
use crate::layers::ClimateSample;
use crate::picture::seen_at;
use glam::{DVec2, DVec3, IVec3};
use rg_geo::{CubeFace, DetMath};
use std::collections::{HashMap, HashSet};
use std::f64::consts::FRAC_PI_2;

/// A symbol on the ground. Sizes are in points of a page, as for finished maps.
#[derive(Clone, Copy, Debug)]
pub struct Placed {
    pub kind: Kind,
    /// Middle of its foot.
    pub dir: DVec3,
    pub height_m: f32,
    pub size: f32,
    /// How high it stands.
    pub tall: f32,
    /// Which of the drawings of its kind.
    pub pick: u32,
}

/// The part of the planet at most `reach` radians from `centre`, for a view of a certain scale.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Area {
    pub centre: DVec3,
    pub reach: f64,
    pub level: i32,
}

/// Kilometres that a point stands for: the scales for which symbols are placed.
pub fn km_per_pt(level: i32) -> f64 {
    2.0_f64.powf_det(level as f64 * 0.5)
}

/// The level closest to this scale.
pub fn level_for(km_per_pt: f64) -> i32 {
    (km_per_pt.log2_det() * 2.0).round() as i32
}

/// Between two places where the ground is looked at, points.
const STEP: f64 = 4.0;
/// Such places along the side of a block. Blocks are worked on side by side.
const BLOCK: usize = 16;

/// Everything in the area, from north to south.
pub fn place(world: &World, style: &SymbolStyle, area: Area) -> Vec<Placed> {
    let land = Land::new(world, area.level);
    let bar = land.mountain_bar();
    let blocks = land.blocks(area);
    let mut wanted: Vec<Wanted> = rg_tectonics::util::par_map_heavy(blocks.len(), |k| land.wanted_in(blocks[k], bar, style)).into_iter().flatten().collect();
    let sights = world.alive.iter().flat_map(|a| a.sights());
    wanted.extend(sights.filter(|l| l.kind == LandmarkKind::Volcano && land.km < 6.0).map(|l| Wanted { rank: 1.0e6, dir: l.at, kind: Kind::Volcano, shape: land.mountain(l.at, 0.9, style, 1.0) }));
    wanted.retain(|w| w.dir.angle_between(area.centre) <= area.reach);
    wanted.sort_by(|a, b| b.rank.total_cmp(&a.rank));
    let taken = land.taken(area);
    let (mut heights, mut growth) = (Crowd::new(&land, 32.0), Crowd::new(&land, 12.0));
    let mut out = Vec::new();
    for w in wanted {
        let is_high = matches!(w.kind, Kind::Mountain | Kind::Volcano);
        let s = w.shape;
        let room = match w.kind {
            Kind::Mountain | Kind::Volcano => DVec2::new(s.size * 0.36, s.height * 0.25),
            Kind::Hill => DVec2::new(s.size * 0.72, s.height * 1.15),
            Kind::Swamp | Kind::Dune | Kind::Grass => DVec2::new(s.size * 0.6, s.height * 0.85),
            _ => DVec2::new(s.size * 0.32, s.height * 0.27),
        };
        let grows = !is_high && w.kind != Kind::Hill;
        if !(if grows { heights.leaves(w.dir) && growth.is_free(w.dir, room) } else { heights.is_free(w.dir, room) }) {
            continue;
        }
        // Smaller where a coast or a river is close.
        let sizes: &[f64] = if is_high { &[1.0, 0.78, 0.6] } else if grows { &[1.0] } else { &[1.0, 0.78] };
        for &smaller in sizes {
            let (size, tall) = (s.size * smaller, s.height * smaller);
            // Mountains are drawn around their place, the rest stands on it.
            let dir = if grows { w.dir } else { land.moved(w.dir, DVec2::new(0.0, -tall * 0.4)) };
            if !land.stands(dir, size, tall, &taken, grows) {
                continue;
            }
            if grows { growth.add(w.dir, room) } else { heights.add_tall(w.dir, room * smaller, DVec2::new(size, tall)) }
            let mut dice = land.dice(dir, 7);
            out.push(Placed { kind: w.kind, dir, height_m: land.height(dir), size: size as f32, tall: tall as f32, pick: (dice.unit() * 65536.0) as u32 });
            break;
        }
    }
    out.sort_by(|a, b| b.dir.z.total_cmp(&a.dir.z));
    out
}

#[derive(Clone)]
struct Wanted {
    /// The highest gets its place first.
    rank: f32,
    dir: DVec3,
    kind: Kind,
    shape: Shape,
}

/// What the ground is like around a place.
struct Around {
    height: f32,
    rough: f32,
    /// Points to the nearest water, 14 and more: 14.
    inland: f32,
}

#[derive(Clone, Copy)]
struct Block {
    face: CubeFace,
    x: usize,
    y: usize,
}

struct Land<'a> {
    world: &'a World,
    ground: Ground<'a>,
    /// Kilometres for a point.
    km: f64,
    /// Points per radian.
    pt: f64,
    /// Places along the side of a face.
    side: usize,
    level: i32,
    salt: [u32; 2],
}

impl<'a> Land<'a> {
    fn new(world: &'a World, level: i32) -> Self {
        let km = km_per_pt(level);
        let pt = world.params.tectonics.radius_m / 1000.0 / km;
        let blocks = (FRAC_PI_2 * pt / STEP / BLOCK as f64).ceil().max(1.0) as usize;
        let seed = world.params.tectonics.seed;
        Self { world, ground: Ground::new(world), km, pt, side: blocks * BLOCK, level, salt: [0x7EE5, 0x3112].map(|s| rg_noise::salt(seed, s)) }
    }

    fn blocks(&self, area: Area) -> Vec<Block> {
        let n = self.side / BLOCK;
        let mut out = Vec::new();
        CubeFace::ALL.into_iter().for_each(|face| self.gather(face, [0, 0], [n, n], area, &mut out));
        // In the same order whatever the area is.
        out.sort_by_key(|b| (b.face as u8, b.y, b.x));
        out
    }

    /// The blocks of this part of a face that touch the area. Halves the part again and again and
    /// leaves out what is too far: near the ground a planet has a billion blocks.
    fn gather(&self, face: CubeFace, from: [usize; 2], to: [usize; 2], area: Area, out: &mut Vec<Block>) {
        let place = |x: f64, y: f64| self.at(face, x * BLOCK as f64, y * BLOCK as f64);
        let [x0, y0] = from.map(|v| v as f64);
        let [x1, y1] = to.map(|v| v as f64);
        let middle = place(0.5 * (x0 + x1), 0.5 * (y0 + y1));
        // Its sides are parts of great circles, so nothing in it is further away than a corner.
        let half = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)].into_iter().map(|(x, y)| place(x, y).angle_between(middle)).fold(0.0, f64::max);
        if middle.angle_between(area.centre) > area.reach + half {
            return;
        }
        let wide = [to[0] - from[0], to[1] - from[1]];
        if wide == [1, 1] {
            return out.push(Block { face, x: from[0], y: from[1] });
        }
        let along = usize::from(wide[1] > wide[0]);
        let (mut end, mut begin) = (to, from);
        end[along] = from[along] + wide[along] / 2;
        begin[along] = end[along];
        self.gather(face, from, end, area, out);
        self.gather(face, begin, to, area, out);
    }

    /// `x` and `y` in steps from the corner of the face.
    fn at(&self, face: CubeFace, x: f64, y: f64) -> DVec3 {
        let uv = |v: f64| v / self.side as f64 * 2.0 - 1.0;
        face.uv_to_dir(uv(x), uv(y))
    }

    fn height(&self, d: DVec3) -> f32 {
        seen_at(self.world, &self.ground, d).height_m
    }

    fn is_land(&self, d: DVec3) -> bool {
        let g = seen_at(self.world, &self.ground, d);
        g.height_m > 0.0 && !g.lake && !g.fjord
    }

    /// `by` points to the east and north.
    fn moved(&self, d: DVec3, by: DVec2) -> DVec3 {
        let (east, north) = compass(d);
        (d + (east * by.x + north * by.y) / self.pt).normalize()
    }

    fn dice(&self, d: DVec3, salt: u64) -> Dice {
        let q = (d * self.pt * 8.0).round();
        Dice::new(salt.wrapping_add((self.level as u64) << 8), q.x as i64 * 7919 + q.z as i64, q.y as i64)
    }

    /// The same measures as `Survey`, from 24 places around instead of a grid of the page.
    fn around(&self, d: DVec3) -> Around {
        // How far out, and how much each place there counts: a bell curve about 5 points wide.
        const RINGS: [(f64, f64); 3] = [(3.0, 0.75), (6.5, 0.62), (11.0, 0.22)];
        const INLAND: f32 = 14.0;
        let (east, north) = compass(d);
        let height = self.height(d);
        let mut inland = if height > 0.0 { INLAND } else { 0.0 };
        let mut seen: Vec<(DVec2, f64, f64)> = vec![(DVec2::ZERO, 0.5, height.max(0.0) as f64)];
        for (k, (far, weight)) in RINGS.into_iter().enumerate() {
            for j in 0..8 {
                let turn = (j as f64 + 0.5 * k as f64) * std::f64::consts::FRAC_PI_4;
                let by = DVec2::new(turn.cos_det(), turn.sin_det()) * far;
                let h = self.height((d + (east * by.x + north * by.y) / self.pt).normalize());
                if h <= 0.0 {
                    inland = inland.min(far as f32);
                }
                seen.push((by, weight, h.max(0.0) as f64));
            }
        }
        let all: f64 = seen.iter().map(|s| s.1).sum();
        let calm = seen.iter().map(|s| s.1 * s.2).sum::<f64>() / all;
        // The slope that fits best, and how far the ground is from it.
        let spread: f64 = seen.iter().map(|s| s.1 * s.0.x * s.0.x).sum();
        let slope = seen.iter().map(|s| s.0 * (s.1 * (s.2 - calm))).sum::<DVec2>() / spread;
        let off = (seen.iter().map(|s| s.1 * (s.2 - calm - slope.dot(s.0)).powi_det(2)).sum::<f64>() / all).sqrt();
        // Over fewer kilometres the same mountains differ less in height.
        let closer = (3.0 / self.km).powf_det(0.6).clamp(1.0, 3.0) - 1.0;
        let far = if inland >= INLAND { 1.0 } else { 0.0 };
        let rough = (1.0 + closer * 0.7 * far) * (off + 3.6 * slope.length());
        Around { height, rough: rough as f32, inland }
    }

    /// How rough land must be to get mountains, so that at most a fifth of all land has them.
    fn mountain_bar(&self) -> f32 {
        const MOST: f64 = 0.2;
        const N: usize = 6000;
        // A spiral from pole to pole visits all parts of the planet equally.
        let at = |k: usize| {
            let z = 1.0 - (2 * k + 1) as f64 / N as f64;
            let r = (1.0 - z * z).sqrt();
            let turn = k as f64 * 2.399_963_229_728_653;
            DVec3::new(r * turn.cos_det(), r * turn.sin_det(), z)
        };
        let rough: Vec<f32> = rg_tectonics::util::par_map(N, |k| if self.is_land(at(k)) { mountains(&self.around(at(k))).1 } else { -1.0 });
        let mut land: Vec<f32> = rough.into_iter().filter(|r| *r >= 0.0).collect();
        land.sort_by(|a, b| b.total_cmp(a));
        land.get((land.len() as f64 * MOST) as usize).copied().unwrap_or(0.0)
    }

    fn mountain(&self, d: DVec3, big: f64, style: &SymbolStyle, more: f64) -> Shape {
        let mut dice = self.dice(d, 2);
        let size = (12.5 + 15.5 * big) * style.size * more * dice.range(0.9, 1.1);
        Shape { size, height: size * (0.6 + 0.22 * big) * dice.range(0.92, 1.08), line: 1.0 }
    }

    fn wanted_in(&self, b: Block, bar: f32, style: &SymbolStyle) -> Vec<Wanted> {
        let mut out = Vec::new();
        for k in 0..BLOCK * BLOCK {
            let (x, y) = ((b.x * BLOCK + k % BLOCK) as f64, (b.y * BLOCK + k / BLOCK) as f64);
            let middle = self.at(b.face, x + 0.5, y + 0.5);
            if self.height(middle) <= 0.0 {
                continue;
            }
            let around = self.around(middle);
            let mut dice = self.dice(middle, 1);
            let (m, rough) = mountains(&around);
            let hilly = step(60.0, 170.0, around.rough);
            if style.heights {
                // Two tries each, not in rows.
                for _ in 0..2 {
                    let d = self.at(b.face, x + dice.unit(), y + dice.unit());
                    if m > 0.3 && rough >= bar {
                        let h = self.height(d);
                        // By height, but also by how it stands out: a high plateau's edge isn't an Everest.
                        let big = (0.62 * step(900.0, 4200.0, h) + 0.38 * step(250.0, 900.0, around.rough)) as f64;
                        out.push(Wanted { rank: 1.0e4 + h + m * 500.0, dir: d, kind: Kind::Mountain, shape: self.mountain(d, big, style, 1.0) });
                    } else if hilly > 0.3 + 0.55 * self.patches(d, 46.0, self.salt[1]) {
                        let steep = hilly as f64;
                        let size = (8.0 + 7.5 * steep) * dice.range(0.8, 1.2) * style.size;
                        let shape = Shape { size, height: size * (0.27 + 0.16 * steep) * dice.range(0.9, 1.1), line: 1.0 };
                        out.push(Wanted { rank: 1000.0 + dice.range(0.0, 400.0) as f32, dir: d, kind: Kind::Hill, shape });
                    }
                }
            }
            // Every other row is moved by half a step.
            let d = self.at(b.face, x + 0.25 + 0.5 * (y % 2.0) + dice.off(0.4), y + 0.5 + dice.off(0.4));
            if let Some((kind, shape)) = self.growth(d, &around, style, &mut dice) {
                out.push(Wanted { rank: dice.unit() as f32, dir: d, kind, shape });
            }
        }
        out
    }

    /// What grows there, if anything (`place::growth`).
    fn growth(&self, d: DVec3, around: &Around, style: &SymbolStyle, dice: &mut Dice) -> Option<(Kind, Shape)> {
        let c = self.cover(d, around.height);
        let trees = c.broadleaf + c.conifer + c.jungle;
        let tree = |kind, dice: &mut Dice| {
            let size = dice.range(5.2, 6.8) * style.size;
            (kind, Shape { size, height: size * dice.range(0.98, 1.16), line: 1.0 })
        };
        let small = |kind, size: f64, tall: f64, dice: &mut Dice| (kind, Shape { size: size * style.size * dice.range(0.8, 1.1), height: tall * style.size, line: 1.0 });
        // Woods lie in patches; the wetter it is, the more of them and the larger.
        let limit = 1.0 - trees * style.woods as f32 * 0.95;
        if trees > 0.12 && around.rough < 330.0 && self.patches(d, 62.0, self.salt[0]) > limit * 0.92 + 0.02 {
            let mix = self.patches(d, 40.0, self.salt[1]) * trees;
            return Some(tree(if mix < c.conifer { Kind::Conifer } else if mix < c.conifer + c.jungle { Kind::Jungle } else { Kind::Broadleaf }, dice));
        }
        // Every so often one of these.
        if style.woods <= 0.0 || !dice.chance(0.3) {
            return None;
        }
        let patch = self.patches(d, 52.0, self.salt[1]);
        if around.rough < 26.0 && around.height < 220.0 && around.inland < 12.0 && c.wet * patch > 0.42 {
            Some(small(Kind::Swamp, 11.0, 5.0, dice))
        } else if c.desert > 0.5 && around.rough < 90.0 && patch > 0.42 {
            Some(small(Kind::Dune, 15.0, 4.2, dice))
        } else {
            (c.grass > 0.4 && around.rough < 90.0 && patch > 0.55 && dice.chance(0.6)).then(|| small(Kind::Grass, 4.6, 3.4, dice))
        }
    }

    fn cover(&self, d: DVec3, height: f32) -> Cover {
        let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
        let farmed = self.world.alive.as_ref().map_or(0.0, |a| a.society.rural_per_km2.sample(d).max(0.0));
        cover_of(&ClimateSample::at(self.world, lat, lon, height.max(1.0)), lat, farmed)
    }

    /// Smooth noise, 0..1, with waves about `long` points.
    fn patches(&self, d: DVec3, long: f64, salt: u32) -> f32 {
        let q = d * self.pt / long;
        let at = |k: f64| rg_noise::gradient3(q * k, salt);
        ((at(1.0) + 0.5 * at(2.1) + 0.25 * at(4.3)) * 0.9 + 0.5).clamp(0.0, 1.0) as f32
    }

    /// Is there dry land under it, and no river or town?
    fn stands(&self, d: DVec3, w: f64, h: f64, taken: &Taken, grows: bool) -> bool {
        const FOOT: [(f64, f64); 7] = [(-0.5, 0.0), (0.5, 0.0), (0.0, 1.0), (0.0, -0.05), (-0.25, -0.04), (0.25, -0.04), (-0.3, 0.4)];
        let foot = if grows { &FOOT[..3] } else { &FOOT[..] };
        let (n, m) = ((w * 0.8 / Taken::SIDE).ceil() as i32, (h * 0.8 / Taken::SIDE).ceil() as i32);
        let place = |x: f64, y: f64| self.moved(d, DVec2::new(x, y));
        (0..=n).all(|x| (0..=m).all(|y| !taken.has(place((x as f64 / n as f64 - 0.5) * w * 0.8, y as f64 / m as f64 * h * 0.8))))
            && foot.iter().all(|&(x, y)| self.is_land(place(x * w, y * h)))
    }

    /// Where rivers and towns are drawn at this scale.
    fn taken(&self, area: Area) -> Taken {
        let mut out = Taken { side: Taken::SIDE / self.pt, cells: HashSet::new() };
        let near = |d: DVec3| d.angle_between(area.centre) <= area.reach + 20.0 / self.pt;
        // A mountain may cover where a river begins: only from where it is a little larger.
        let least = 1.5 * (34.0 * self.km).powi_det(2);
        let mut line = |a: DVec3, b: DVec3| {
            if near(a) || near(b) {
                let n = (a.angle_between(b) / out.side * 1.5).ceil().max(1.0) as usize;
                (0..=n).for_each(|k| out.add(a.lerp(b, k as f64 / n as f64).normalize()));
            }
        };
        // Close-ups have rivers of their own.
        let windows = crate::close_up::windows(self.world);
        let closer = |d: DVec3| rg_geo::layered(windows.iter(), d).is_some();
        for r in self.world.hydrology.iter().flat_map(|h| &h.rivers).filter(|r| r.area_km2 as f64 >= least && !(closer(r.from) && closer(r.to))) {
            line(r.from, r.to);
        }
        if !windows.is_empty() {
            for (_, river) in crate::close_up::rivers(self.world) {
                river.windows(2).filter(|p| p[0].seen_m as f64 > 1000.0 * self.km).for_each(|p| line(p[0].dir, p[1].dir));
            }
        }
        let towns = self.world.alive.iter().flat_map(crate::alive::labels::towns);
        for (t, _) in towns.filter(|(t, look)| look.symbol_km * 1.3 >= self.km && near(t.dir)) {
            for k in 0..49 {
                out.add(self.moved(t.dir, DVec2::new((k % 7) as f64 - 3.0, (k / 7) as f64 - 3.0) * 1.8));
            }
        }
        out
    }
}

/// East and north at a place.
fn compass(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::Z.cross(d).try_normalize().unwrap_or(DVec3::Y);
    (east, d.cross(east))
}

/// How mountainous a place is, 0..1, and how rough if it is.
fn mountains(a: &Around) -> (f32, f32) {
    let m = step(150.0, 330.0, a.rough) * step(350.0, 1000.0, a.height + a.rough);
    (m, if m > 0.3 { a.rough } else { 0.0 })
}

/// Small cubes of space where nothing may stand.
struct Taken {
    /// Radians.
    side: f64,
    cells: HashSet<IVec3>,
}

impl Taken {
    /// Points.
    const SIDE: f64 = 2.2;

    fn add(&mut self, d: DVec3) {
        self.cells.insert((d / self.side).floor().as_ivec3());
    }

    fn has(&self, d: DVec3) -> bool {
        self.cells.contains(&(d / self.side).floor().as_ivec3())
    }
}

/// Finds what stands near a place.
struct Crowd {
    pt: f64,
    /// Points.
    side: f64,
    cells: HashMap<IVec3, Vec<One>>,
}

struct One {
    dir: DVec3,
    room: DVec2,
    /// Width and height of what it hides.
    body: DVec2,
}

impl Crowd {
    fn new(land: &Land, side: f64) -> Self {
        Self { pt: land.pt, side, cells: HashMap::new() }
    }

    fn cell(&self, d: DVec3) -> IVec3 {
        (d * self.pt / self.side).floor().as_ivec3()
    }

    fn near(&self, d: DVec3) -> impl Iterator<Item = (&One, DVec2)> {
        let c = self.cell(d);
        let (east, north) = compass(d);
        let around = (0..27).map(move |k| c + IVec3::new(k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1));
        around.filter_map(|c| self.cells.get(&c)).flatten().map(move |o| (o, DVec2::new((d - o.dir).dot(east), (d - o.dir).dot(north)) * self.pt))
    }

    /// Is there nobody within `room` (half width, half height)? Both keep their distance.
    fn is_free(&self, d: DVec3, room: DVec2) -> bool {
        self.near(d).all(|(o, by)| (by / (room + o.room)).length_squared() >= 1.0)
    }

    /// Nothing here covers the place.
    fn leaves(&self, d: DVec3) -> bool {
        self.near(d).all(|(o, by)| by.x.abs() > o.body.x * 0.5 + 2.0 || by.y > o.body.y * 0.7 || by.y < -o.body.y * 0.4 - 6.0)
    }

    fn add(&mut self, dir: DVec3, room: DVec2) {
        self.add_tall(dir, room, DVec2::ZERO);
    }

    fn add_tall(&mut self, dir: DVec3, room: DVec2, body: DVec2) {
        self.cells.entry(self.cell(dir)).or_default().push(One { dir, room, body });
    }
}

/// One drawing in the picture of an [`Atlas`].
#[derive(Clone, Copy, Debug)]
pub struct Cell {
    /// Its width in points.
    pub size: f32,
    /// What it covers in the picture (0..1), from the upper left to the lower right.
    pub uv: [[f32; 2]; 2],
    /// The same corners in points from the middle of its foot; y runs down.
    pub from: [f32; 2],
    pub to: [f32; 2],
}

/// Several drawings of each kind in one picture.
pub struct Atlas {
    pub picture: Rgba,
    cells: Vec<(Kind, Vec<Cell>)>,
}

impl Atlas {
    /// The drawing for a symbol: of nearly its size, so that all have equally wide lines.
    pub fn cell(&self, p: &Placed) -> Option<&Cell> {
        let of = &self.cells.iter().find(|c| c.0 == p.kind)?.1;
        let classes = of.chunk_by(|a, b| a.size == b.size);
        let near = classes.min_by(|a, b| (a[0].size - p.size).abs().total_cmp(&(b[0].size - p.size).abs()))?;
        near.get(p.pick as usize % near.len())
    }
}

/// Width, height as a share of it, and pen, points.
type Size = (f64, f64, f64);

/// A drawing on the picture of the atlas, points.
struct OnPicture {
    size: f64,
    from: DVec2,
    to: DVec2,
    foot: DVec2,
}

/// All the drawings a view may need. `scale`: pixels per point.
pub fn atlas(style: &SymbolStyle, scale: f64) -> Result<Atlas, String> {
    const WIDE: f64 = 330.0;
    let pen = style.pen;
    let high = |big: f64| (12.5 + 15.5 * big, 0.6 + 0.22 * big, pen * (0.8 + 0.35 * big));
    // Kind, how many of each size, and the sizes.
    let mut kinds: Vec<(Kind, usize, Vec<Size>)> = vec![
        (Kind::Mountain, 9, [0.0, 0.35, 0.7, 1.0].map(high).to_vec()),
        (Kind::Volcano, 3, vec![high(0.9)]),
        (Kind::Hill, 8, vec![(8.0, 0.3, pen * 0.8), (12.0, 0.37, pen * 0.8), (16.0, 0.43, pen * 0.8)]),
        (Kind::Swamp, 5, vec![(11.0, 0.45, pen * 0.8)]),
        (Kind::Dune, 5, vec![(14.0, 0.3, pen * 0.8)]),
        (Kind::Grass, 5, vec![(4.6, 0.74, pen * 0.7)]),
        (Kind::Castle, 3, vec![(10.4, 0.73, pen * 0.72), (14.0, 0.65, pen * 0.72)]),
    ];
    kinds.extend([Kind::Broadleaf, Kind::Conifer, Kind::Jungle].map(|k| (k, 9, vec![(6.0, 1.07, pen * 0.62)])));
    let town = |(class, half): (u8, [f64; 2])| (Kind::Town(class), 4, vec![(half[0] * 2.0, half[1] * 1.9 / (half[0] * 2.0), pen * 0.72)]);
    kinds.extend([(0, [4.0, 3.4]), (1, [5.2, 4.0]), (2, [7.0, 4.8]), (3, [9.0, 5.8])].map(town));
    let mut out = Out::default();
    let (mut corner, mut row) = (DVec2::ZERO, 0.0_f64);
    let mut cells: Vec<(Kind, Vec<OnPicture>)> = Vec::new();
    for (kind, n, sizes) in kinds {
        let mut of = Vec::new();
        let own = style.stamps(kind);
        let n = if own.is_empty() { n } else { own.len() };
        for (k, (size, tall, line)) in sizes.into_iter().flat_map(|s| vec![s; n]).enumerate() {
            let shape = Shape { size: size * style.size, height: size * tall * style.size, line };
            // Room for ledges, trunks and the pen.
            let (left, up, down) = (shape.size * 0.68 + 1.5, shape.height * 1.55 + 2.0, shape.height * 0.25 + 2.0);
            let room = DVec2::new(left * 2.0, up + down).ceil();
            if corner.x + room.x > WIDE {
                corner = DVec2::new(0.0, corner.y + row);
                row = 0.0;
            }
            let foot = corner + DVec2::new(left, up);
            match own.get(k % n) {
                Some(stamp) => out.stamp(stamp, foot, shape),
                None => write_drawing(&mut out, &draw(kind, foot, shape, &mut Dice::new(0x5EE, k as i64, size as i64)), kind, style),
            }
            of.push(OnPicture { size: shape.size, from: corner, to: corner + room, foot });
            corner.x += room.x;
            row = row.max(room.y);
        }
        cells.push((kind, of));
    }
    let size = DVec2::new(WIDE, corner.y + row);
    let svg = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\" width=\"{0}\" height=\"{1}\" viewBox=\"0 0 {0} {1}\">{2}</svg>", size.x, size.y, out.text);
    let picture = draw_tree(&tree_of(&svg)?, scale as f32)?;
    let pixels = DVec2::new(picture.width as f64, (picture.pixels.len() / 4 / picture.width as usize) as f64);
    let pair = |v: DVec2| v.as_vec2().to_array();
    let cell = |p: OnPicture| Cell { size: p.size as f32, uv: [p.from, p.to].map(|v| pair(v * scale / pixels)), from: pair(p.from - p.foot), to: pair(p.to - p.foot) };
    Ok(Atlas { picture, cells: cells.into_iter().map(|(k, of)| (k, of.into_iter().map(cell).collect())).collect() })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::looks::Look;

    #[test]
    fn every_kind_has_drawings() {
        for look in Look::built_in() {
            let Some(style) = &look.symbols else { continue };
            let a = atlas(style, 2.0).unwrap();
            let high = a.picture.pixels.len() as u32 / 4 / a.picture.width;
            assert!(a.picture.width <= 2048 && high <= 2048, "{} by {high}", a.picture.width);
            for (kind, cells) in &a.cells {
                for c in cells {
                    // Something is drawn, and none of it reaches the edge.
                    let px = |p: [f32; 2]| [(p[0] * a.picture.width as f32).round() as u32, (p[1] * high as f32).round() as u32];
                    let ([x0, y0], [x1, y1]) = (px(c.uv[0]), px(c.uv[1]));
                    let drawn = |x: u32, y: u32| a.picture.pixels[((y * a.picture.width + x) * 4 + 3) as usize] > 0;
                    assert!((y0..y1).any(|y| (x0..x1).any(|x| drawn(x, y))), "{kind:?} is empty");
                    assert!(!(y0..y1).any(|y| drawn(x0, y) || drawn(x1 - 1, y)) && !(x0..x1).any(|x| drawn(x, y0) || drawn(x, y1 - 1)), "{kind:?} of {} is cut off", c.size);
                }
            }
        }
    }

    /// Near the ground the planet has a billion blocks: only those around the view are looked at.
    #[test]
    fn blocks_cover_the_area_and_little_more() {
        let mut p = crate::WorldParams::default();
        p.tectonics.res = 32;
        let world = crate::generate(&p);
        for (level, reach, centre) in [(-13, 0.002, DVec3::new(1.0, 1.0, 1.0)), (6, 0.3, DVec3::Z), (9, 4.0, DVec3::X)] {
            let land = Land::new(&world, level);
            let area = Area { centre: centre.normalize(), reach, level };
            let blocks = land.blocks(area);
            let wide = FRAC_PI_2 / (land.side / BLOCK) as f64;
            let most = 6.0 + 4.0 * (reach.min(2.0) / wide + 2.0).powi_det(2);
            assert!((blocks.len() as f64) < most, "{} blocks at level {level}", blocks.len());
            let all: std::collections::HashSet<_> = blocks.iter().map(|b| (b.face as u8, b.x, b.y)).collect();
            for k in 0..500 {
                let (turn, far) = (k as f64 * 2.4, reach * (k as f64 / 500.0).sqrt());
                let d = land.moved(area.centre, DVec2::new(turn.cos_det(), turn.sin_det()) * far.min(1.0) * land.pt);
                let (face, u, v) = CubeFace::from_dir(d);
                let place = |v: f64| (((v + 1.0) * 0.5 * land.side as f64) as usize).min(land.side - 1) / BLOCK;
                assert!(d.angle_between(area.centre) > reach || all.contains(&(face as u8, place(u), place(v))), "a hole at level {level}");
            }
        }
    }

    #[test]
    fn levels_are_half_an_octave_apart() {
        assert_eq!(level_for(km_per_pt(5)), 5);
        assert!((km_per_pt(-2) - 0.5).abs() < 1e-9);
    }
}
