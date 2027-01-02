//! What the world knows about one town, and the town that `rg-scenery` builds from it.

use super::land::{Climate, Water};
use super::lines::Way;
use super::lanes::{FAR_M, Spot, square_m, squares_within};
use super::Scenery;
use crate::World;
use crate::alive::Alive;
use crate::layers::ClimateSample;
use glam::{DVec2, DVec3};
use rg_climate::Koppen;
use rg_geo::{DetMath, TileId};
use rg_realms::WayOfLife;
use rg_scenery::land::{Climate as Trees, Land as Ground};
use rg_scenery::town::{Site, Style, Town, usual_share, village_site};
use rg_scenery::Frame;
use rg_settle::TechLevel;
use rg_terrain::TerrainSampler;
use std::sync::Arc;

/// A town that `rg-scenery` has built, and what it was built from.
pub struct Built {
    pub site: Site,
    /// A state is ruled from here.
    pub seat: bool,
    pub town: Town,
    /// The roads of the world end here, and its own begin: so far from the middle, along x or y.
    pub edge_m: f64,
}

/// A village with its fields ends within this.
const VILLAGE_REACH_M: f64 = 1100.0;

/// How far the houses of so many people reach, by the density that `Town::new` begins with.
pub(super) fn radius_m(people: u32) -> f64 {
    let people = people.max(20) as f64;
    let size = (people / 300.0).ln_det() / 4.0;
    let dense = 45.0 + 105.0 * size.clamp(0.0, 1.0) + 100.0 * (size - 1.0).clamp(0.0, 0.8) / 0.8;
    ((people / dense).min(600.0) * 1e4 / std::f64::consts::PI).sqrt()
}

/// Half the square that `Town::new` plans, for houses that reach so far.
pub(super) fn plan_m(radius_m: f64) -> f64 {
    radius_m * 1.9 + (260.0 + 0.55 * radius_m).min(620.0)
}

/// Nothing of a town is further from its middle. Before it is built nobody knows better: on steep
/// or wet ground `Town::new` takes up to eight times the room.
pub(super) fn most_m(people: u32) -> f64 {
    plan_m(radius_m(people) * 8f64.sqrt()) * std::f64::consts::SQRT_2
}

/// From what grows where the culture began, so that all its towns look alike.
pub fn style(way: WayOfLife, k: Koppen) -> Style {
    use Koppen::*;
    match (way, k) {
        (_, BWh | BWk | BSh | BSk) => Style::Flat,
        // Under the giants of the rainforest.
        (WayOfLife::Woodlanders, Af | Am) => Style::TreeCity,
        (_, Af | Am | Aw) | (WayOfLife::Nomads, _) => Style::Huts,
        (_, Csa | Csb | Csc | Cwa | Cwb) => Style::Hipped,
        (_, Dfc | Dfd | Dwc | Dwd | Dsc | Dsd | ET | EF | Cfc) | (WayOfLife::Woodlanders, _) => Style::Longhouses,
        _ => Style::Gabled,
    }
}

fn koppen(world: &World, d: DVec3, height_m: f32) -> Koppen {
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    ClimateSample::at(world, lat, lon, height_m).koppen(lat)
}

fn way_at(a: &Alive, d: DVec3) -> WayOfLife {
    a.realms.cultures.get(a.realms.culture.nearest(d) as usize).map_or(WayOfLife::Farmers, |c| c.way)
}

/// How people build at a place, and their `Site::share`: as the user chose for this town or for its
/// state, else like their culture.
fn look_at(scenery: &Scenery, world: &World, sampler: &TerrainSampler, town: Option<u32>, d: DVec3) -> (Style, f64) {
    let chosen = |id: u32, state: bool| scenery.by_hand.iter().find(|h| (h.town, h.state) == (id, state)).map(|h| (h.style, h.share));
    let state = || {
        let realms = &world.alive.as_ref()?.realms;
        chosen(realms.states.get(realms.state.nearest(d) as usize)?.id.0, true)
    };
    town.and_then(|id| chosen(id, false)).or_else(state).unwrap_or_else(|| {
        let style = culture_style(world, sampler, d);
        (style, usual_share(style))
    })
}

fn culture_style(world: &World, sampler: &TerrainSampler, d: DVec3) -> Style {
    let people = world.alive.as_ref().map(|a| (way_at(a, d), a.realms.cultures.get(a.realms.culture.nearest(d) as usize)));
    let home = people.and_then(|p| p.1).map_or(d, |c| c.hearth);
    style(people.map_or(WayOfLife::Farmers, |p| p.0), koppen(world, home, sampler.macro_height(home).max(0.0) as f32))
}

/// The nearest dry place. The world put its towns on a coarser map, where the coast can be a little
/// elsewhere.
fn dry(water: &Water, at: DVec3, radius_m: f64) -> DVec3 {
    let frame = Frame::new(at, radius_m);
    for ring in 0..40 {
        for k in 0..(6 * ring).max(1) {
            let (s, c) = (k as f64 / (6 * ring).max(1) as f64 * std::f64::consts::TAU).sin_cos_det();
            let d = if ring == 0 { at } else { frame.dir(DVec2::new(c, s) * (ring as f64 * 150.0)) };
            if !water.at(d) {
                return d;
            }
        }
    }
    at
}

/// The ground around a town, read once: `Town::new` asks for each place many times.
struct Around<'a> {
    water: Water<'a>,
    frame: Frame,
    half_m: f64,
    cells: usize,
    height: Vec<f32>,
    /// How far to the nearest river bank, m; empty without rivers.
    to_river: Vec<f32>,
    rivers: &'a [Way],
    woods: f32,
    trees: Trees,
}

impl<'a> Around<'a> {
    /// For a few questions here and there: nothing is read beforehand.
    fn unread(water: Water<'a>, frame: Frame, rivers: &'a [Way], climate: &Climate) -> Self {
        Self { water, frame, half_m: 0.0, cells: 0, height: Vec::new(), to_river: Vec::new(), rivers, woods: climate.trees() * (1.0 - climate.farmed), trees: climate.kind(0.5) }
    }

    fn new(water: Water<'a>, frame: Frame, half_m: f64, rivers: &'a [Way], climate: &Climate) -> Self {
        /// As far apart as the finest ground has points, or a little more for the largest towns.
        const APART_M: f64 = 40.0;
        let cells = ((2.0 * half_m / APART_M).ceil() as usize).min(500);
        let mut a = Self { half_m, cells, ..Self::unread(water, frame, rivers, climate) };
        let at = |k: usize| DVec2::new((k % (cells + 1)) as f64, (k / (cells + 1)) as f64) * (2.0 * half_m / cells as f64) - half_m;
        let all = (cells + 1) * (cells + 1);
        a.height = (0..all).map(|k| a.water.sampler.macro_height(frame.dir(at(k))).max(0.0) as f32).collect();
        if !rivers.is_empty() {
            a.to_river = (0..all).map(|k| gap(rivers, at(k)) as f32).collect();
        }
        a
    }

    fn read(&self, of: &[f32], p: DVec2) -> Option<f64> {
        let q = (p + self.half_m) * (self.cells as f64 / (2.0 * self.half_m));
        let inside = q.min_element() >= 0.0 && q.max_element() < self.cells as f64 && !of.is_empty();
        inside.then(|| {
            let (i, j) = (q.x as usize, q.y as usize);
            let (fx, fy) = (q.x - i as f64, q.y - j as f64);
            let v = |a: usize, b: usize| of[(j + b) * (self.cells + 1) + i + a] as f64;
            (v(0, 0) * (1.0 - fx) + v(1, 0) * fx) * (1.0 - fy) + (v(0, 1) * (1.0 - fx) + v(1, 1) * fx) * fy
        })
    }
}

pub(super) fn gap(ways: &[Way], p: DVec2) -> f64 {
    ways.iter().map(|w| w.stretch.gap(p)).fold(f64::MAX, f64::min)
}

impl Ground for Around<'_> {
    fn height_m(&self, d: DVec3) -> f64 {
        self.read(&self.height, self.frame.at(d)).unwrap_or_else(|| self.water.sampler.macro_height(d).max(0.0))
    }

    fn water(&self, d: DVec3) -> bool {
        let p = self.frame.at(d);
        let river = self.read(&self.to_river, p).unwrap_or_else(|| gap(self.rivers, p));
        river < 3.0 || self.water.at(d)
    }

    fn woods(&self, _: DVec3) -> f32 {
        self.woods
    }

    fn climate(&self, _: DVec3) -> Trees {
        self.trees
    }
}

/// Where roads leave the square of `half_m` around the middle, radians clockwise from north.
fn bearings(roads: &[Way], half_m: f64) -> Vec<f64> {
    let out_of = |p: DVec2| p.abs().max_element() - half_m;
    let mut found: Vec<DVec2> = Vec::new();
    for w in roads {
        let (a, b) = (out_of(w.stretch.a), out_of(w.stretch.b));
        if (a < 0.0) != (b < 0.0) {
            let d = w.stretch.a.lerp(w.stretch.b, a / (a - b)).normalize();
            // Two that leave side by side share a gate.
            if found.iter().all(|f| f.dot(d) < 0.97) {
                found.push(d);
            }
        }
    }
    found.iter().map(|d| d.x.atan2_det(d.y)).collect()
}

impl Scenery {
    pub(super) fn build(&self, world: &World, sampler: &TerrainSampler, index: usize) -> Built {
        let a = world.alive.as_ref().expect("towns have people");
        let t = &a.society.settlements[index];
        let water = Water { world, sampler };
        let middle = dry(&water, t.dir, self.radius_m);
        let frame = Frame::new(middle, self.radius_m);
        let height = |d: DVec3| sampler.macro_height(d).max(0.0) as f32;
        let way = way_at(a, t.dir);
        let seat = a.realms.states.iter().any(|s| s.id.0 == t.id.0);
        let seed = rg_noise::pcg3d(t.id.0, world.params.tectonics.seed as u32, 0x70_4117).0;
        // Larger towns are worth a wall, until cannons make it useless. Nomads build none.
        let least = if seat { 1_000 } else { 4_000 + seed % 8_000 };
        let tech = world.params.alive.settle.tech;
        let walls = matches!(tech, TechLevel::Classical | TechLevel::Medieval | TechLevel::EarlyModern) && way != WayOfLife::Nomads && t.population >= least;
        let half_m = plan_m(radius_m(t.population));
        let (style, share) = look_at(self, world, sampler, Some(t.id.0), t.dir);
        let site = Site {
            middle,
            radius_m: self.radius_m,
            seed: seed as u64,
            people: t.population,
            style,
            share,
            roads: bearings(&self.roads.near(&frame, half_m * 1.5), half_m),
            walls,
            capital: seat,
        };
        let climate = Climate::at(world, middle, height(middle), 0.0);
        let rivers = self.rivers.near(&frame, half_m * 1.5);
        let town = Town::new(&site, &Around::new(water, frame, half_m * 1.2, &rivers, &climate));
        // The roads of `Town` begin at 0.96 of its plan; a little overlap leaves no gap.
        let edge_m = town.reach_m / std::f64::consts::SQRT_2 * 0.95;
        Built { site, seat, town, edge_m }
    }

    /// The villages that can reach into a tile.
    pub(super) fn villages_by(&self, world: &World, sampler: &TerrainSampler, tile: TileId) -> Vec<Arc<Option<Town>>> {
        if world.alive.is_none() {
            return Vec::new();
        }
        let frame = Frame::of_tile(tile, self.radius_m);
        let reach = super::land::half_diagonal_m(tile, &frame) + VILLAGE_REACH_M;
        let near = |s: &TileId| self.spot(world, sampler, *s).as_ref().as_ref().is_some_and(|s| s.site.middle.distance(frame.up) * self.radius_m < reach);
        squares_within(&frame, reach).into_iter().filter(near).map(|s| self.village(world, sampler, s)).collect()
    }

    /// Where the village of a square stands, if there is one. Quick: a millisecond.
    pub(super) fn spot(&self, world: &World, sampler: &TerrainSampler, square: TileId) -> Arc<Option<Spot>> {
        self.spots.get(square, || {
            let a = world.alive.as_ref()?;
            let frame = Frame::of_tile(square, self.radius_m);
            let rural = |d: DVec3| a.society.rural_per_km2.sample(d).max(0.0) as f64;
            let water = Water { world, sampler };
            let climate = Climate::at(world, frame.up, sampler.macro_height(frame.up).max(0.0) as f32, 0.0);
            if rural(frame.up) <= 0.1 || climate.kind(0.5) == Trees::Bare || water.at(frame.up) {
                return None;
            }
            let size = square_m(self.radius_m);
            let rivers = self.rivers.near(&frame, 1.5 * size);
            let roads = self.roads.near(&frame, size + FAR_M);
            // The towns there, and how far their plans reach.
            let near: Vec<(DVec3, f64)> = self.towns.iter().filter(|t| t.dir.distance(frame.up) * self.radius_m < t.reach_m + size + FAR_M).map(|t| (t.dir, plan_m(radius_m(a.society.settlements[t.index].population)))).collect();
            let in_town = |d: DVec3, times: f64, more: f64| near.iter().any(|(t, m)| t.distance(d) * self.radius_m < *m * times + more);
            // Beside the roads of the world, not on them: a village has its own.
            let taken = |d: DVec3| in_town(d, 1.1, 600.0) || gap(&roads, frame.at(d)) < 260.0;
            let (style, share) = look_at(self, world, sampler, None, frame.up);
            let ground = Around::unread(water, frame, &rivers, &climate);
            let site = Site { share, ..village_site(square, self.radius_m, world.params.tectonics.seed, style, &rural, &ground, &taken)? };
            // The nearest place on a road, looked for every 40 m.
            let me = frame.at(site.middle);
            let mut road: Option<(f64, DVec2)> = None;
            for w in &roads {
                let (a, b) = (w.stretch.a, w.stretch.b);
                let parts = (a.distance(b) / 40.0).ceil().max(1.0);
                for k in 0..=parts as u32 {
                    let p = a.lerp(b, k as f64 / parts);
                    let far = p.distance(me);
                    if far < road.map_or(FAR_M, |r| r.0) && !in_town(frame.dir(p), 1.42, 0.0) && !ground.water.at(frame.dir(p)) {
                        road = Some((far, p));
                    }
                }
            }
            Some(Spot { site, road: road.map(|(far, p)| (far, frame.dir(p))) })
        })
    }

    /// The village of a square with its houses, if there is one.
    pub(super) fn village(&self, world: &World, sampler: &TerrainSampler, square: TileId) -> Arc<Option<Town>> {
        self.villages.get(square, || {
            let spot = self.spot(world, sampler, square);
            let mut site = (*spot).as_ref()?.site.clone();
            let frame = Frame::new(site.middle, self.radius_m);
            // One street for two lanes that come from nearly the same side.
            let mut ways: Vec<DVec2> = Vec::new();
            for d in self.ways_out(world, sampler, square) {
                let way = frame.at(d).normalize_or(DVec2::Y);
                if ways.len() < 4 && ways.iter().all(|w| w.dot(way) < 0.6) {
                    ways.push(way);
                }
            }
            site.roads = ways.iter().map(|w| w.x.atan2_det(w.y)).collect();
            let half_m = 1.2 * plan_m(radius_m(site.people));
            let rivers = self.rivers.near(&frame, half_m * 1.5);
            let climate = Climate::at(world, site.middle, sampler.macro_height(site.middle).max(0.0) as f32, 0.0);
            let ground = Around::new(Water { world, sampler }, frame, half_m, &rivers, &climate);
            Some(Town::new(&site, &ground))
        })
    }
}
