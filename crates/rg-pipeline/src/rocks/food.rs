//! How many people the land can feed (`docs/design/rocks-and-ores.md`): a map to look at. The towns
//! have their own measure, `rg_settle`'s habitability, which knows no soils.

use super::{grid_to_samples, Rock, Rocks};
use crate::World;
use glam::DVec3;
use rg_climate::{derived, Koppen};
use rg_geo::{CubeField, DetMath};
use rg_settle::Climate;
use rg_tectonics::util::{lerp, par_map, smoothstep};

/// Ordinary good farmland, as in `rg_settle`: only the best soil with water reaches 1.
const GOOD: f64 = 0.8;
/// What herds on grass feed at most, and fish on a shore, as parts of what the best fields feed. Our
/// own choice: a few people where nobody can plough.
const HERDS: f64 = 0.03;
const FISH: f64 = 0.06;

/// What a world's land can feed, ready for any place.
pub struct Food<'a> {
    rocks: Rocks<'a>,
    /// People per km² that the best land feeds with the world's farming.
    best: f64,
    tilt_deg: f64,
    /// How much of a river plain a large river can water, 0..1.
    river: CubeField<f32>,
    /// By the sea or a lake, 0..1.
    shore: CubeField<f32>,
}

/// How good a soil the rock gives, against ordinary farmland. The order follows the design document's
/// S14 and S15 (young river soils and volcanic ash are rich, sandstone poor); the numbers are ours.
fn soil(rock: Rock) -> f64 {
    match rock {
        Rock::Young => 1.25,
        Rock::Volcanic => 1.2,
        Rock::Limestone => 1.0,
        Rock::Sandstone | Rock::Folded | Rock::Shield => 0.8,
        Rock::Granite => 0.7,
    }
}

/// What the rain of the wet tropics leaves of a soil: the same as `rg_settle` takes for them, but new
/// mud and ash bring back what was washed out.
fn left_by_rain(koppen: Koppen, rock: Rock) -> f64 {
    let old = match koppen {
        Koppen::Af => 0.4,
        Koppen::Am => 0.5,
        Koppen::Aw => 0.7,
        _ => 1.0,
    };
    if matches!(rock, Rock::Young | Rock::Volcanic) { lerp(old, 1.0, 0.7) } else { old }
}

impl<'a> Food<'a> {
    /// About a second: keep it while painting.
    pub fn of(world: &'a World) -> Self {
        let rocks = Rocks::of(world);
        let grid = &rocks.grid;
        // Large rivers, and a little of them in the cells beside, so that they don't look like beads.
        let large = |a: usize| smoothstep(15_000.0, 150_000.0, rocks.drainage_km2[a] as f64);
        let river = par_map(grid.n, |a| grid.neighbors(a).iter().map(|&b| 0.6 * large(b as usize)).fold(large(a), f64::max));
        let lakes = rocks.ground.hydrology.map(|h| &h.lake_depth_m);
        let water = |a: usize| rocks.ground.height_m.sample(grid.dir[a]) <= 0.0 || lakes.is_some_and(|l| l.nearest(grid.dir[a]) > 2.0);
        let shore = par_map(grid.n, |a| if water(a) || grid.neighbors(a).iter().any(|&b| water(b as usize)) { 1.0 } else { 0.0 });
        let field = |v: &[f64]| CubeField { res: grid.res, data: grid_to_samples(grid, v) };
        Food {
            best: world.params.alive.settle.tech.best_land_per_km2(),
            tilt_deg: world.params.planet.axial_tilt_deg,
            river: field(&river),
            shore: field(&shore),
            rocks,
        }
    }

    /// People per km² that a place on land can feed, with its months of temperature (°C) and rain
    /// (mm): from fields, herds and fish.
    pub fn people_per_km2(&self, d: DVec3, temp_c: &[f32; 12], rain_mm: &[f32; 12]) -> f64 {
        let climate = Climate::of(temp_c, rain_mm, d.z.clamp(-1.0, 1.0).asin_det(), self.tilt_deg);
        let (warm, rain) = climate.crops();
        let rock = self.rocks.at(d);
        // On its own plain a large river reaches at most two thirds of the fields.
        let watered = if rock == Rock::Young { 0.65 * self.river.sample(d) as f64 } else { 0.0 };
        let wet = rain + (1.0 - rain) * watered;
        let height = self.rocks.ground.height_m.sample(d) as f64;
        // The same limits as in `rg_settle`: fields end between 3,500 and 5,200 m.
        let air = 1.0 - smoothstep(3500.0, 5200.0, height);
        let steep = 1.0 / (1.0 + (self.rocks.relief_m.sample(d) as f64 / 1100.0).powi_det(2));
        let fields = GOOD * soil(rock) * left_by_rain(climate.koppen, rock) * warm * wet * steep * air;

        let grass = smoothstep(0.5, 8.0, derived::plant_growth_t_ha(temp_c, rain_mm) as f64) * smoothstep(100.0, 900.0, climate.gdd5);
        // No boats through the ice of a cold coast.
        let mild = smoothstep(-6.0, 4.0, temp_c.iter().sum::<f32>() as f64 / 12.0);
        let fish = self.shore.sample(d) as f64 * mild;
        self.best * (fields + HERDS * grass * air + FISH * fish).min(1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;
    use crate::layers::ClimateSample;

    #[test]
    fn soils_and_rivers_feed() {
        let w = peopled_world();
        let food = Food::of(&w);
        let grid = &food.rocks.grid;
        let best = w.params.alive.settle.tech.best_land_per_km2();
        let mild = ([3.0, 4.0, 7.0, 10.0, 14.0, 18.0, 20.0, 19.0, 16.0, 11.0, 7.0, 4.0], [60.0; 12]);
        let desert = ([20.0f32; 12], [3.0f32; 12]);
        let jungle = ([26.0f32; 12], [220.0f32; 12]);
        // The mean over the land with some rock, as if all of it had this climate.
        let mean = |(t, p): &([f32; 12], [f32; 12]), keep: &dyn Fn(usize) -> bool| {
            let all: Vec<f64> = (0..grid.n).filter(|&a| food.rocks.ground.height_m.sample(grid.dir[a]) > 0.0 && keep(a)).map(|a| food.people_per_km2(grid.dir[a], t, p)).collect();
            assert!(all.iter().all(|v| (0.0..=best).contains(v)) && all.len() > 20);
            all.iter().sum::<f64>() / all.len() as f64
        };
        let rocks = &food.rocks;
        let on = |rock: Rock| move |a: usize| rocks.at(grid.dir[a]) == rock;
        assert!(mean(&mild, &on(Rock::Young)) > 1.3 * mean(&mild, &on(Rock::Sandstone)));
        assert!(mean(&jungle, &on(Rock::Volcanic)) > 1.5 * mean(&jungle, &on(Rock::Shield)));
        let plain = |a: usize| food.rocks.at(grid.dir[a]) == Rock::Young;
        let (by_river, without) = (mean(&desert, &|a| plain(a) && food.river.sample(grid.dir[a]) > 0.8), mean(&desert, &|a| plain(a) && food.river.sample(grid.dir[a]) < 0.05));
        assert!(by_river > 5.0 * without, "a river in the desert: {by_river}, without {without}");

        // Over the whole world about as many as the towns' own measure says, and more than live there.
        let km2 = 4.0 * std::f64::consts::PI * food.rocks.radius_km.powi_det(2);
        let (mut fed, mut held) = (0.0, 0.0);
        for a in 0..grid.n {
            let d = grid.dir[a];
            let h = w.tectonics.height_m.sample(d);
            if h > 0.0 {
                let c = ClimateSample::at(&w, d.z.asin_det(), d.y.atan2_det(d.x), h);
                fed += food.people_per_km2(d, &c.t, &c.p) * grid.weight[a] as f64 * km2;
                held += w.alive.as_ref().unwrap().society.capacity_per_km2.sample(d) as f64 * grid.weight[a] as f64 * km2;
            }
        }
        println!("the land feeds {:.0} million, by the towns' measure {:.0} million", fed / 1e6, held / 1e6);
        assert!((0.6..1.6).contains(&(fed / held)), "{fed} against {held}");
        assert!(fed > 2.0 * w.alive.as_ref().unwrap().society.total_population);
    }
}
