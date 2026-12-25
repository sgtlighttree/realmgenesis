//! Roads and sea routes over the planet image, and the travel times in a town's card.

use super::people::{Screen, Spot};
use super::people_card::link;
use crate::people_edits::Thing;
use egui::{Color32, Painter, Pos2, Rect, Shape, Stroke};
use glam::DVec3;
use rg_pipeline::alive::{labels, Alive, Trade};
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::rg_routes::travel::{By, HORSE_KM, Journey, Leg, Travel};
use rg_pipeline::alive::rg_routes::{RoadClass, Routes};
use rg_terrain::TerrainSampler;

const HALO: Color32 = Color32::from_black_alpha(120);

#[derive(Clone, Copy, PartialEq)]
enum What {
    Road(RoadClass),
    Ship,
    Ferry,
    /// On a river.
    Boat,
}

impl What {
    /// From how far away it is shown, km per point.
    fn far(self) -> f64 {
        match self {
            What::Road(RoadClass::Main) | What::Ship => labels::MAIN_ROAD_KM,
            What::Road(RoadClass::Side) | What::Boat => labels::SIDE_ROAD_KM,
            What::Road(RoadClass::Trail) | What::Ferry => labels::TRAIL_KM,
        }
    }
}

/// All roads, then all sea routes, in the order of `Routes`.
#[derive(Default)]
pub struct Ways {
    ways: Vec<Way>,
    roads: usize,
}

struct Way {
    what: What,
    course: Course,
    /// 0..1, see `Trade`.
    busy: f32,
}

/// A line on the planet, as roads and borders are.
pub struct Course {
    line: Vec<Spot>,
    /// Every fourth point, for views from far away.
    coarse: Vec<Spot>,
    /// It lies within `reach` radians of `centre`.
    centre: DVec3,
    reach: f64,
}

impl Course {
    pub fn new(line: &[DVec3], terrain: &TerrainSampler) -> Course {
        let line: Vec<Spot> = line.iter().map(|&d| Spot::on(terrain, d)).collect();
        let mut coarse: Vec<Spot> = line.iter().step_by(4).copied().collect();
        if line.len() % 4 != 1 {
            coarse.push(line[line.len() - 1]);
        }
        let centre = line[line.len() / 2].dir;
        let reach = line.iter().map(|s| s.dir.angle_between(centre)).fold(0.0, f64::max);
        Course { line, coarse, centre, reach }
    }

    /// Whether any of it can be at most `far` radians from `centre`.
    pub fn is_within(&self, far: f64, centre: DVec3) -> bool {
        self.centre.angle_between(centre) <= far + self.reach
    }

    /// The parts in view, as [`runs`].
    pub fn runs(&self, screen: &Screen, half_world: f32) -> Vec<Vec<Pos2>> {
        runs(screen, if screen.km_per_pt() > 2.5 { &self.coarse } else { &self.line }, half_world)
    }
}

/// `boats`: the rivers' own lines, see `river_lines::boat_lines`.
pub fn ways(routes: &Routes, trade: &Trade, boats: &[Option<Vec<DVec3>>], terrain: &TerrainSampler) -> Ways {
    let way = |what: What, line: &[DVec3], busy: Option<&f32>| Way { what, course: Course::new(line, terrain), busy: busy.copied().unwrap_or(0.0) };
    let roads = routes.roads.iter().enumerate().map(|(k, r)| way(What::Road(r.class), &r.line, trade.roads.get(k)));
    let ships = routes.sea.iter().enumerate().map(|(k, s)| {
        let what = if s.river { What::Boat } else if s.ferry { What::Ferry } else { What::Ship };
        way(what, boats.get(k).and_then(|b| b.as_ref()).unwrap_or(&s.line), trade.sea.get(k))
    });
    Ways { ways: roads.chain(ships).collect(), roads: routes.roads.len() }
}

impl Ways {
    /// `horizon`: only what is at most this far (radians) from `centre` can be in view.
    /// `trade`: as wide as their trade, and the busiest from any distance.
    pub fn draw(&self, painter: &Painter, screen: &Screen, trade: bool, centre: DVec3, horizon: f64, half_world: f32) {
        let km_per_pt = screen.km_per_pt();
        if trade {
            return self.draw_trade(painter, screen, km_per_pt, centre, horizon, half_world);
        }
        // Small ones first, so that main roads end up on top.
        for what in [What::Ship, What::Boat, What::Ferry, What::Road(RoadClass::Trail), What::Road(RoadClass::Side), What::Road(RoadClass::Main)] {
            let far = what.far();
            if km_per_pt > far {
                continue;
            }
            let near = (1.5 - km_per_pt / far).clamp(0.6, 1.3) as f32; // thinner from afar
            for w in self.ways.iter().filter(|w| w.what == what && w.course.is_within(horizon, centre)) {
                w.draw(painter, screen, half_world, near, None);
            }
        }
    }

    fn draw_trade(&self, painter: &Painter, screen: &Screen, km_per_pt: f64, centre: DVec3, horizon: f64, half_world: f32) {
        // From far away only the great routes, or the map is a tangle.
        let least = (km_per_pt as f32 * 0.004).min(0.08);
        let mut shown: Vec<&Way> = self.ways.iter().filter(|w| w.busy > least && w.course.is_within(horizon, centre)).collect();
        shown.sort_by(|p, q| p.busy.total_cmp(&q.busy));
        for w in shown {
            let ink = match w.what {
                What::Road(_) => Color32::from_rgb(240, 160, 70),
                _ => Color32::from_rgb(120, 200, 235),
            };
            let width = 0.6 + 8.0 * w.busy.powf(0.7);
            for run in w.course.runs(screen, half_world) {
                painter.add(Shape::line(run.clone(), Stroke::new(width + 1.4, HALO)));
                painter.add(Shape::line(run, Stroke::new(width, ink)));
            }
        }
    }

    /// The nearest of the roads that are shown at this zoom, up to `reach` (radians) away.
    pub fn road_at(&self, dir: DVec3, reach: f64, km_per_pt: f64) -> Option<usize> {
        let far = |w: &Way| {
            let piece = |q: &[Spot]| {
                let (p, along) = (q[0].dir, q[1].dir - q[0].dir);
                let t = ((dir - p).dot(along) / along.length_squared().max(1e-18)).clamp(0.0, 1.0);
                (p + along * t).distance(dir)
            };
            w.course.line.windows(2).map(piece).fold(f64::INFINITY, f64::min)
        };
        let shown = self.ways[..self.roads].iter().enumerate().filter(|(_, w)| km_per_pt <= w.what.far() && w.course.is_within(reach, dir));
        shown.map(|(k, w)| (far(w), k)).filter(|w| w.0 <= reach).min_by(|p, q| p.0.total_cmp(&q.0)).map(|w| w.1)
    }

    /// Road `k` as it is drawn.
    pub fn road(&self, k: usize) -> Vec<DVec3> {
        self.ways[..self.roads].get(k).map_or(Vec::new(), |w| w.course.line.iter().map(|s| s.dir).collect())
    }

    /// The ways of a journey, on top of everything else.
    pub fn draw_journey(&self, painter: &Painter, screen: &Screen, legs: &[Leg], half_world: f32, ink: Color32) {
        for leg in legs {
            let k = match *leg {
                Leg::Road(k, _) => k as usize,
                Leg::Ship(k, _) => self.roads + k as usize,
            };
            if let Some(w) = self.ways.get(k) {
                w.draw(painter, screen, half_world, 1.4, Some(ink));
            }
        }
    }
}

impl Way {
    fn draw(&self, painter: &Painter, screen: &Screen, half_world: f32, thick: f32, ink: Option<Color32>) {
        let (own, width, dash) = match self.what {
            What::Road(RoadClass::Main) => (Color32::from_rgb(226, 122, 74), 1.9, None),
            What::Road(RoadClass::Side) => (Color32::from_rgb(222, 178, 124), 1.1, None),
            What::Road(RoadClass::Trail) => (Color32::from_rgb(222, 178, 124), 1.0, Some((3.0, 3.0))),
            What::Ship => (Color32::from_rgb(150, 192, 224), 1.0, Some((5.0, 4.0))),
            What::Boat => (Color32::from_rgb(150, 192, 224), 1.4, Some((1.5, 3.5))),
            What::Ferry => (Color32::from_rgb(230, 238, 244), 1.2, Some((2.5, 2.5))),
        };
        let stroke = Stroke::new(width * thick, ink.unwrap_or(own));
        for run in self.course.runs(screen, half_world) {
            if let Some((on, off)) = dash {
                painter.extend(Shape::dashed_line(&run, stroke, on, off));
            } else {
                painter.add(Shape::line(run.clone(), Stroke::new(stroke.width + 1.4, HALO)));
                painter.add(Shape::line(run, stroke));
            }
        }
    }
}

/// The parts of a line that are in view, on the screen. `half_world`: on the flat map, a line across
/// the seam would jump further than this.
pub fn runs(screen: &Screen, line: &[Spot], half_world: f32) -> Vec<Vec<Pos2>> {
    let near = screen.rect.expand(40.0);
    let mut out = Vec::new();
    let mut run: Vec<Pos2> = Vec::new();
    for s in line {
        let p = screen.at(*s);
        let joins = |a: &Pos2, b: Pos2| (a.x - b.x).abs() < half_world && near.intersects(Rect::from_two_pos(*a, b));
        if !p.is_some_and(|p| run.last().is_none_or(|a| joins(a, p))) {
            // Most points are out of view: no new list for each of them.
            if run.len() > 1 {
                out.push(std::mem::take(&mut run));
            }
            run.clear();
        }
        run.extend(p);
    }
    if run.len() > 1 {
        out.push(run);
    }
    out
}

/// A journey in a town's card.
pub struct Trip {
    pub to: (String, Thing),
    pub text: String,
    pub tip: String,
    pub legs: Vec<Leg>,
}

/// The nearest towns from this one: over land, and by ship.
pub fn trips(a: &Alive, town: u32) -> [Vec<Trip>; 2] {
    let travel = Travel::new(&a.routes);
    let trip = |j: Journey, by: By| {
        let days = |d: f64| about_days(d);
        let (text, tip) = if by == By::Sea {
            let back = travel.from_town(j.to, By::Sea, |t, _| t == town).pop().filter(|b| b.to == town);
            let back = back.map_or(String::new(), |b| about_days(b.walk_days));
            let there = days(j.walk_days);
            let text = if back.is_empty() || back == there { there.clone() } else { format!("{there}, back {back}") };
            let boats = j.legs.iter().all(|l| matches!(l, Leg::Ship(k, _) if a.routes.sea[*k as usize].river));
            let tip = if boats { "by boat on the river. Down is quicker than up" } else { "by ship. Out and home differ because of the wind" };
            (text, format!("{:.0} km {tip}.", j.sea_km))
        } else {
            let ferry = if j.ship_days > 0.0 { ", with a ferry" } else { "" };
            (format!("{}, riding {}", days(j.walk_days), days(j.days(HORSE_KM))), format!("{:.0} km by road{ferry}. On foot about 30 km a day on the flat, riding 56.", j.road_km))
        };
        Trip { to: link(a, Kind::Settlement, j.to), text, tip, legs: j.legs }
    };
    let land = travel.from_town(town, By::Land, |_, n| n == 5).into_iter().map(|j| trip(j, By::Land)).collect();
    let sea = travel.from_town(town, By::Sea, |_, n| n == 4).into_iter().map(|j| trip(j, By::Sea)).collect();
    [land, sea]
}

/// Journeys varied a lot, so no exact numbers.
fn about_days(d: f64) -> String {
    match d {
        d if d < 0.35 => "a few hours".into(),
        d if d < 0.75 => "half a day".into(),
        d if d < 1.5 => "1 day".into(),
        d if d < 20.0 => format!("{d:.0} days"),
        d => format!("{:.0} days", (d / 5.0).round() * 5.0),
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn days_are_rounded() {
        let days = [0.2, 0.5, 1.2, 1.6, 5.4, 23.0].map(super::about_days);
        assert_eq!(days, ["a few hours", "half a day", "1 day", "2 days", "5 days", "25 days"]);
    }
}
