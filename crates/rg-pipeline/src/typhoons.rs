//! A world's typhoons: the ways of the storms, how often they come to a place and when
//! (`rg_climate::storms`, `docs/design/typhoons.md`). Worked out when they are needed, never stored.

use crate::World;
use crate::layers::{MONTHS, When};
use crate::vector::{Feature, MapLayer, Shape, Style};
use glam::DVec3;
use rg_climate::LatLonGrid;
use rg_climate::storms::{NAMED, Sky, Storm, TYPHOON};

/// So many years are played through.
pub const YEARS: u32 = 100;
/// A typhoon that passes this near is felt.
pub const REACH_KM: f64 = 150.0;

/// From which wind on (m/s), what it is called and its color.
pub const STRENGTHS: [(f32, &str, [u8; 3]); 5] = [
    (0.0, "Weak", [110, 150, 190]),
    (NAMED, "Storm", [118, 214, 192]),
    (TYPHOON, "Typhoon", [250, 220, 112]),
    (50.0, "Strong\u{a0}typhoon", [250, 146, 64]),
    (60.0, "Super\u{a0}typhoon", [236, 66, 66]),
];

pub fn strength(wind: f32) -> usize {
    STRENGTHS.iter().rposition(|s| wind >= s.0).unwrap_or(0)
}

pub struct Typhoons {
    /// Of [`YEARS`] years, in no order.
    pub storms: Vec<Storm>,
    radius_m: f64,
}

/// What comes to one place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Near {
    /// Typhoons in a hundred years.
    pub count: u32,
    pub months: [u32; 12],
    /// The strongest wind in a hundred years, m/s.
    pub strongest: f32,
}

pub(crate) fn sky(world: &World) -> Sky {
    let c = &world.climate;
    let height = LatLonGrid::from_vec(c.width, c.height, world.climate_heights.data.clone());
    Sky::new(c, &height, &world.params.planet)
}

impl Typhoons {
    /// About half a second.
    pub fn of(world: &World) -> Self {
        Self { storms: sky(world).storms(world.params.tectonics.seed as u32, YEARS), radius_m: world.params.tectonics.radius_m }
    }

    /// Those to draw: of a few years, or of one month in more of them.
    pub fn drawn(&self, when: When) -> impl Iterator<Item = &Storm> {
        let (years, month) = match when {
            When::Year => (3, None),
            When::Month(m) => (15, Some(m)),
        };
        let n = self.storms.len() * years / YEARS as usize;
        self.storms[..n].iter().filter(move |s| month.is_none_or(|m| s.month == m))
    }

    pub fn near(&self, place: DVec3) -> Near {
        let reach = REACH_KM * 1000.0 / self.radius_m;
        let mut n = Near { count: 0, months: [0; 12], strongest: 0.0 };
        for s in &self.storms {
            let wind = s.wind_near(place, reach);
            n.strongest = n.strongest.max(wind);
            if wind >= TYPHOON {
                n.count += 1;
                n.months[s.month as usize] += 1;
            }
        }
        n
    }

    /// For vector files: a layer for each strength.
    pub fn layers(&self, when: When) -> Vec<MapLayer> {
        let mut features = vec![Vec::new(); STRENGTHS.len()];
        for (n, s) in self.drawn(when).enumerate() {
            for (kind, run) in stretches(s) {
                let mut f = Feature::new(format!("Storm {}", n + 1), Shape::Line { points: run.to_vec(), closed: false });
                f.props.push(("born".into(), MONTHS[s.month as usize].into()));
                features[kind].push(f);
            }
        }
        let layer = |((_, name, color), f): ((f32, &str, [u8; 3]), _)| MapLayer::new(&name.replace('\u{a0}', " "), Style { fill: None, stroke: Some(color), stroke_width: 1.4, dash: None }, f);
        STRENGTHS.into_iter().zip(features).map(layer).collect()
    }
}

/// The way of a storm in stretches of one strength each. Neighbours share their end point.
pub fn stretches(s: &Storm) -> Vec<(usize, &[DVec3])> {
    let mut out = Vec::new();
    let mut from = 0;
    for k in 1..s.points.len() {
        if k + 1 == s.points.len() || strength(s.wind[k]) != strength(s.wind[from]) {
            out.push((strength(s.wind[from]), &s.points[from..=k]));
            from = k;
        }
    }
    out
}

impl Near {
    /// "Typhoons: one in 3 years, mostly July to October. The worst in a century: winds of 230 km/h."
    /// None where there are next to none.
    pub fn words(&self) -> Option<String> {
        if self.count < 2 {
            return None;
        }
        let often = match YEARS as f64 / self.count as f64 {
            y if y < 0.75 => format!("{:.0} a year", 1.0 / y),
            y if y < 1.5 => "one a year".into(),
            y => format!("one in {y:.0} years"),
        };
        // A few say nothing about the season.
        let season = season(&self.months).filter(|_| self.count >= 8).map_or(String::new(), |(a, b)| if a == b { format!(", mostly in {}", MONTHS[a]) } else { format!(", mostly {} to {}", MONTHS[a], MONTHS[b]) });
        Some(format!("Typhoons: {often}{season}. The worst in a century: winds of {:.0} km/h.", (self.strongest as f64 * 3.6 / 10.0).round() * 10.0))
    }
}

/// The shortest run of months with three quarters of them; None if that is most of the year.
fn season(months: &[u32; 12]) -> Option<(usize, usize)> {
    let all: u32 = months.iter().sum();
    let sum = |a: usize, n: usize| (0..n).map(|k| months[(a + k) % 12]).sum::<u32>();
    for n in 1..=8 {
        let a = (0..12).max_by_key(|&a| sum(a, n))?;
        if all > 0 && 4 * sum(a, n) >= 3 * all {
            return Some((a, (a + n - 1) % 12));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_place_tells_its_season() {
        let mut n = Near { count: 0, months: [0; 12], strongest: 63.0 };
        assert_eq!(n.words(), None);
        n = Near { count: 34, months: [0, 0, 0, 0, 0, 2, 8, 10, 8, 4, 2, 0], ..n };
        assert_eq!(n.words().unwrap(), "Typhoons: one in 3 years, mostly July to September. The worst in a century: winds of 230 km/h.");
        // Over the turn of the year, as in the south.
        n = Near { count: 200, months: [60, 60, 30, 0, 0, 0, 0, 0, 0, 0, 0, 50], ..n };
        assert_eq!(n.words().unwrap(), "Typhoons: 2 a year, mostly December to February. The worst in a century: winds of 230 km/h.");
        n = Near { count: 120, months: [10; 12], ..n };
        assert_eq!(n.words().unwrap(), "Typhoons: one a year. The worst in a century: winds of 230 km/h.");
    }

    #[test]
    fn stretches_make_the_whole_way() {
        let points: Vec<DVec3> = (0..6).map(|k| DVec3::new(1.0, k as f64 * 0.01, 0.0).normalize()).collect();
        let s = Storm { month: 6, points, wind: vec![15.0, 20.0, 40.0, 41.0, 20.0, 10.0] };
        let found = stretches(&s);
        assert_eq!(found.iter().map(|f| f.0).collect::<Vec<_>>(), [0, 1, 2, 1]);
        assert!(found.windows(2).all(|p| p[0].1.last() == p[1].1.first()));
        assert!(found[0].1[0] == s.points[0] && found.last().unwrap().1.last() == s.points.last());
    }
}
