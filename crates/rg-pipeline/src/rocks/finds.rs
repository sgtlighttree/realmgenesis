//! Deposits: what can be dug out of the ground, where, how much, and why it is there. Sources for
//! each rule: `docs/design/rocks-and-ores.md`. The numbers of deposits are our own choice.
//!
//! [`find`] works them out. Settling a world stores them with its people (`Alive::deposits`), because
//! the trade uses them: read them with [`of`].

use super::{Rock, Rocks};
use crate::palette::Rgb;
use crate::World;
use glam::DVec3;
use rg_climate::Koppen;
use rg_geo::DetMath;
use rg_noise::{pcg3d, salt};
use rg_tectonics::util::{par_map, smoothstep};
use serde::{Deserialize, Serialize};

/// New ones go at the end: the position is part of [`Deposit::key`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Ore {
    Iron,
    Copper,
    Tin,
    Gold,
    Silver,
    Coal,
    Salt,
    Gems,
    Stone,
    Clay,
}

impl Ore {
    pub const ALL: [Ore; 10] = [Ore::Iron, Ore::Copper, Ore::Tin, Ore::Gold, Ore::Silver, Ore::Coal, Ore::Salt, Ore::Gems, Ore::Stone, Ore::Clay];

    pub fn label(self) -> &'static str {
        match self {
            Ore::Iron => "Iron",
            Ore::Copper => "Copper",
            Ore::Tin => "Tin",
            Ore::Gold => "Gold",
            Ore::Silver => "Silver",
            Ore::Coal => "Coal",
            Ore::Salt => "Salt",
            Ore::Gems => "Gems",
            Ore::Stone => "Building stone",
            Ore::Clay => "Clay",
        }
    }

    /// For marks on a map.
    pub fn colour(self) -> Rgb {
        match self {
            Ore::Iron => [176, 58, 28],
            Ore::Copper => [30, 150, 112],
            Ore::Tin => [92, 112, 150],
            Ore::Gold => [240, 184, 0],
            Ore::Silver => [226, 230, 236],
            Ore::Coal => [28, 28, 32],
            Ore::Salt => [255, 176, 214],
            Ore::Gems => [170, 40, 190],
            Ore::Stone => [150, 140, 128],
            Ore::Clay => [200, 130, 70],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Size {
    /// Enough for the country around it.
    Small,
    /// Known in the neighboring countries.
    Large,
    /// Known across the world.
    Great,
}

impl Size {
    pub fn label(self) -> &'static str {
        match self {
            Size::Small => "small",
            Size::Large => "large",
            Size::Great => "great",
        }
    }
}

/// A sentence of [`RULES`]. An own name, because serde would try to borrow a plain `&str` from the file.
type Sentence = &'static str;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Deposit {
    pub ore: Ore,
    pub size: Size,
    pub at: DVec3,
    /// The cell of the society grid it lies in; at most one of each ore in a cell.
    pub cell: u32,
    pub rock: Rock,
    /// One plain sentence. The file has the rule's `key`, so that the sentence can get better.
    #[serde(serialize_with = "write_why", deserialize_with = "read_why")]
    pub why: Sentence,
}

fn write_why<S: serde::Serializer>(why: &Sentence, s: S) -> Result<S::Ok, S::Error> {
    let rule = RULES.iter().find(|r| r.why == *why).ok_or(serde::ser::Error::custom("a deposit without a rule"))?;
    s.serialize_str(rule.key)
}

fn read_why<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Sentence, D::Error> {
    let key = String::deserialize(d)?;
    RULES.iter().find(|r| r.key == key).map(|r| r.why).ok_or(serde::de::Error::custom(format!("unknown kind of deposit: {key}")))
}

impl Deposit {
    /// Ore and cell in one number, for edits and names later on.
    pub fn key(&self) -> u32 {
        let k = Ore::ALL.iter().position(|&o| o == self.ore).expect("listed") as u32;
        k << 20 | self.cell
    }
}

/// What the rules know about a cell.
#[derive(Clone)]
struct Cell {
    area_km2: f64,
    rock: Rock,
    young: f64,
    old: f64,
    arc: f64,
    rift: f64,
    /// How deep it is cut into the layers of rock: low in basins.
    cut: f64,
    height_m: f64,
    relief_m: f64,
    drainage_km2: f64,
    koppen: Option<Koppen>,
    /// It has a lake.
    lake: bool,
    /// Young mountains stand within about 200 km.
    foot: bool,
    /// Granite of a mountain belt, or gold in the rock, within about 100 km.
    granite: bool,
    gold: bool,
}

impl Cell {
    fn belt(&self) -> f64 {
        self.young.max(self.old)
    }

    fn is(&self, rocks: &[Rock]) -> f64 {
        if rocks.contains(&self.rock) { 1.0 } else { 0.0 }
    }

    fn climate(&self, of: &[Koppen]) -> f64 {
        if self.koppen.is_some_and(|k| of.contains(&k)) { 1.0 } else { 0.0 }
    }

    /// A river that carries and sorts gravel: neither a brook nor on a wide plain.
    fn gravel(&self) -> f64 {
        smoothstep(1_000.0, 5_000.0, self.drainage_km2) * smoothstep(20.0, 120.0, self.relief_m)
    }
}

struct Rule {
    /// The word in world files: for ever.
    key: &'static str,
    ore: Ore,
    /// How many on a million km² of land that suits it fully.
    per_mkm2: f64,
    /// How far from each other at least.
    apart_km: f64,
    why: &'static str,
    /// How well a cell suits, 0..1.
    suits: fn(&Cell) -> f64,
}

/// Gold in the rock comes before gold in gravel, which needs it.
const RULES: [Rule; 20] = [
    Rule { key: "banded iron", ore: Ore::Iron, per_mkm2: 4.0, apart_km: 120.0, why: "Banded iron in very old rock, laid down when the seas first held oxygen.", suits: |c| c.is(&[Rock::Shield]) },
    Rule { key: "bog iron", ore: Ore::Iron, per_mkm2: 6.0, apart_km: 150.0, why: "Bog iron: groundwater leaves it in cool, wet lowland, and it grows back.", suits: |c| c.is(&[Rock::Young]) * c.climate(&COOL_WET) * (1.0 - smoothstep(100.0, 250.0, c.relief_m)) },
    Rule { key: "copper at old magma", ore: Ore::Copper, per_mkm2: 18.0, apart_km: 110.0, why: "Hot water around old magma left it here, behind a trench where the sea floor dives.", suits: |c| c.arc * c.is(&[Rock::Volcanic, Rock::Granite, Rock::Folded]) * smoothstep(100.0, 400.0, c.relief_m) },
    Rule { key: "copper in sandstone", ore: Ore::Copper, per_mkm2: 1.1, apart_km: 250.0, why: "In sandstone and shale of a wide old basin, where salty water carried it.", suits: |c| c.is(&[Rock::Sandstone]) * smoothstep(0.1, -0.8, c.cut) * (1.0 - c.belt()) },
    Rule { key: "tin in granite", ore: Ore::Tin, per_mkm2: 9.0, apart_km: 110.0, why: "Veins in granite, in the core of a mountain belt.", suits: |c| c.is(&[Rock::Granite]) * c.belt() },
    Rule { key: "tin in gravel", ore: Ore::Tin, per_mkm2: 11.0, apart_km: 110.0, why: "River gravel with tin washed out of the granite near by.", suits: |c| if c.granite { c.gravel() } else { 0.0 } },
    Rule { key: "gold in old mountains", ore: Ore::Gold, per_mkm2: 4.5, apart_km: 120.0, why: "Quartz veins in the roots of worn-down mountains.", suits: |c| c.old * c.is(&[Rock::Folded, Rock::Granite, Rock::Shield]) },
    Rule { key: "gold in young mountains", ore: Ore::Gold, per_mkm2: 3.0, apart_km: 150.0, why: "Quartz veins from the time when these mountains rose.", suits: |c| c.young * c.is(&[Rock::Folded]) },
    Rule { key: "gold under volcanoes", ore: Ore::Gold, per_mkm2: 6.0, apart_km: 150.0, why: "Hot springs under a volcano left it in cracks of the rock.", suits: |c| c.arc.max(0.5 * c.rift) * c.is(&[Rock::Volcanic]) },
    Rule { key: "gold in gravel", ore: Ore::Gold, per_mkm2: 22.0, apart_km: 90.0, why: "River gravel with gold washed out of the rock upstream.", suits: |c| if c.gold { c.gravel() } else { 0.0 } },
    Rule { key: "silver under volcanoes", ore: Ore::Silver, per_mkm2: 9.0, apart_km: 130.0, why: "Veins that hot water left in volcanic rock.", suits: |c| c.arc * c.is(&[Rock::Volcanic]) },
    Rule { key: "silver in limestone", ore: Ore::Silver, per_mkm2: 2.5, apart_km: 160.0, why: "With lead in limestone, where hot salty water ate into it.", suits: |c| c.is(&[Rock::Limestone]) * (0.4 + 0.6 * smoothstep(0.05, 0.3, c.belt())) },
    Rule { key: "coal at mountains", ore: Ore::Coal, per_mkm2: 9.0, apart_km: 130.0, why: "Buried swamps in the basin that sank in front of the mountains.", suits: |c| if c.foot { c.is(&[Rock::Sandstone]) * (1.0 - c.young) } else { 0.0 } },
    Rule { key: "coal in basins", ore: Ore::Coal, per_mkm2: 1.6, apart_km: 200.0, why: "Buried swamps between layers of sandstone and shale.", suits: |c| if c.foot { 0.0 } else { c.is(&[Rock::Sandstone]) * smoothstep(0.6, -0.4, c.cut) * (1.0 - c.belt()) } },
    Rule { key: "rock salt", ore: Ore::Salt, per_mkm2: 2.2, apart_km: 200.0, why: "Thick beds of rock salt, left by a sea that dried up.", suits: |c| c.is(&[Rock::Sandstone, Rock::Limestone]) * smoothstep(0.4, -0.7, c.cut) * (1.0 - c.belt()) },
    Rule { key: "salt lake", ore: Ore::Salt, per_mkm2: 25.0, apart_km: 150.0, why: "A lake in dry country: its water leaves only into the air, and the salt stays.", suits: |c| if c.lake { c.climate(&DRY) } else { 0.0 } },
    Rule { key: "rubies", ore: Ore::Gems, per_mkm2: 2.2, apart_km: 200.0, why: "Rubies and sapphires in marble, cooked deep under the mountains.", suits: |c| c.belt() * (1.0 - c.arc) * c.is(&[Rock::Folded]) },
    Rule { key: "diamonds", ore: Ore::Gems, per_mkm2: 1.2, apart_km: 250.0, why: "Diamonds in a pipe of rock that shot up through the oldest ground from far below.", suits: |c| c.is(&[Rock::Shield]) },
    Rule { key: "stone", ore: Ore::Stone, per_mkm2: 4.0, apart_km: 110.0, why: "Good stone near the surface, in hills where it is easy to cut.", suits: |c| c.is(&[Rock::Limestone, Rock::Granite, Rock::Folded]) * smoothstep(40.0, 200.0, c.relief_m) * (1.0 - smoothstep(1500.0, 2800.0, c.height_m)) },
    Rule { key: "river clay", ore: Ore::Clay, per_mkm2: 9.0, apart_km: 120.0, why: "Fine mud that a river laid down on its plain.", suits: |c| c.is(&[Rock::Young]) * smoothstep(5_000.0, 40_000.0, c.drainage_km2) },
];

const COOL_WET: [Koppen; 8] = [Koppen::Cfb, Koppen::Cfc, Koppen::Dfa, Koppen::Dfb, Koppen::Dfc, Koppen::Dwb, Koppen::Dwc, Koppen::Dsb];
const DRY: [Koppen; 4] = [Koppen::BWh, Koppen::BWk, Koppen::BSh, Koppen::BSk];

const STREAM_FINDS: u32 = 93;

/// The deposits of a world: those stored with its people, or else worked out now.
pub fn of(w: &World) -> Vec<Deposit> {
    match &w.alive {
        Some(a) if !a.deposits.is_empty() => a.deposits.clone(),
        _ => find(&Rocks::of(w)),
    }
}

/// Work out all deposits of the world, sorted by ore and cell.
pub fn find(rocks: &Rocks) -> Vec<Deposit> {
    let grid = &rocks.grid;
    let to_km2 = 4.0 * std::f64::consts::PI * rocks.radius_km.powi_det(2);
    let lakes = rocks.ground.hydrology.map(|h| &h.lake_depth_m);
    let mut cells = par_map(grid.n, |a| {
        let d = grid.dir[a];
        let height = rocks.ground.height_m.sample(d);
        if height <= 0.0 {
            return None;
        }
        let read = |f: &rg_geo::CubeField<f32>| f.sample(d) as f64;
        Some(Cell {
            area_km2: grid.weight[a] as f64 * to_km2,
            rock: rocks.at(d),
            young: read(&rocks.young_belt),
            old: read(&rocks.old_belt),
            arc: read(&rocks.arc),
            rift: read(&rocks.rift),
            cut: read(&rocks.cut),
            height_m: height as f64,
            relief_m: read(&rocks.relief_m),
            drainage_km2: rocks.drainage_km2[a] as f64,
            koppen: koppen_at(rocks, d),
            lake: lakes.is_some_and(|l| l.nearest(d) > 2.0),
            foot: false,
            granite: false,
            gold: false,
        })
    });
    let is = |cells: &[Option<Cell>], of: &dyn Fn(&Cell) -> bool| -> Vec<bool> { cells.iter().map(|c| c.as_ref().is_some_and(of)).collect() };
    let foot = around(rocks, is(&cells, &|c| c.young > 0.5), 5);
    let granite = around(rocks, is(&cells, &|c| c.rock == Rock::Granite && c.belt() > 0.3), 2);
    for (a, c) in cells.iter_mut().enumerate() {
        if let Some(c) = c {
            (c.foot, c.granite) = (foot[a], granite[a]);
        }
    }

    let mut out: Vec<Deposit> = Vec::new();
    for (r, rule) in RULES.iter().enumerate() {
        if rule.key == "gold in gravel" {
            let mut has = vec![false; grid.n];
            for d in out.iter().filter(|d| d.ore == Ore::Gold) {
                has[d.cell as usize] = true;
            }
            for (c, gold) in cells.iter_mut().zip(around(rocks, has, 3)) {
                if let Some(c) = c {
                    c.gold = gold;
                }
            }
        }
        let s = salt(rocks.seed, STREAM_FINDS).wrapping_add(r as u32);
        let suits: Vec<f64> = par_map(grid.n, |a| cells[a].as_ref().map_or(0.0, |c| (rule.suits)(c).clamp(0.0, 1.0)));
        let land = suits.iter().zip(&cells).filter_map(|(w, c)| Some(w * c.as_ref()?.area_km2)).sum::<f64>();
        let many = (rule.per_mkm2 * land / 1.0e6).round() as usize;
        // A draw without putting back: a cell that suits twice as well tends to come first.
        let mut order: Vec<(f64, usize)> = (0..grid.n).filter(|&a| suits[a] > 0.02).map(|a| (-chance(a, s).0.ln_det() / (suits[a] * cells[a].as_ref().map_or(0.0, |c| c.area_km2)), a)).collect();
        order.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        let mut taken: Vec<DVec3> = out.iter().filter(|d| d.ore == rule.ore).map(|d| d.at).collect();
        let nearest_dot = (rule.apart_km / rocks.radius_km).cos_det();
        let mut found = 0;
        for (_, a) in order {
            if found == many {
                break;
            }
            let Some(at) = spot(rocks, a, s) else { continue };
            if taken.iter().any(|t| t.dot(at) > nearest_dot) {
                continue;
            }
            taken.push(at);
            found += 1;
            let size = match chance(a, s).1 {
                u if u < 0.05 => Size::Great,
                u if u < 0.25 => Size::Large,
                _ => Size::Small,
            };
            out.push(Deposit { ore: rule.ore, size, at, cell: a as u32, rock: rocks.at(at), why: rule.why });
        }
    }
    out.sort_by_key(Deposit::key);
    out.dedup_by_key(|d| d.key());
    out
}

/// Two numbers above 0 and up to 1 for a cell.
fn chance(a: usize, salt: u32) -> (f64, f64) {
    let (x, y, _) = pcg3d(a as u32, salt, 0x0F1D);
    let part = |v: u32| (v as f64 + 1.0) / 4_294_967_296.0;
    (part(x), part(y))
}

/// A place in the cell with the rock of its middle, on dry land, so that the deposits don't stand in
/// rows. None if the cell is all lake (a salt lake is found on its shore).
fn spot(rocks: &Rocks, a: usize, salt: u32) -> Option<DVec3> {
    let d = rocks.grid.dir[a];
    let (x, y) = d.any_orthonormal_pair();
    let wide = 0.9 * rocks.grid.spacing_rad();
    let rock = rocks.at(d);
    let dry = |p: DVec3| rocks.ground.height_m.sample(p) > 0.0 && rocks.ground.hydrology.is_none_or(|h| rg_terrain::lake_share(&h.lake_depth_m, p) <= 0.0);
    let places = (0..16u32).map(|k| {
        let (u, v, _) = pcg3d(a as u32, salt, k + 1);
        let off = |v: u32| (v as f64 / 4_294_967_296.0 - 0.5) * wide;
        (d + x * off(u) + y * off(v)).normalize()
    });
    let dry_ones: Vec<DVec3> = places.filter(|&p| dry(p)).collect();
    dry_ones.iter().copied().find(|&p| rocks.at(p) == rock).or(dry_ones.first().copied())
}

fn koppen_at(rocks: &Rocks, d: DVec3) -> Option<Koppen> {
    let c = rocks.ground.climate;
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    let x = ((lon / std::f64::consts::TAU + 0.5) * c.width as f64) as u32 % c.width;
    let y = (((0.5 - lat / std::f64::consts::PI) * c.height as f64) as u32).min(c.height - 1);
    Koppen::from_u8(c.koppen.data[c.koppen.index(x, y)])
}

/// The cells marked, and those so many steps around them.
fn around(rocks: &Rocks, marked: Vec<bool>, steps: usize) -> Vec<bool> {
    (0..steps).fold(marked, |m, _| par_map(rocks.grid.n, |a| m[a] || rocks.grid.neighbors(a).iter().any(|&b| m[b as usize])))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A deposit by every rule, for the sample of a world file.
    pub(crate) fn one_of_each(at: DVec3) -> Vec<Deposit> {
        let sizes = [Size::Small, Size::Large, Size::Great];
        RULES.iter().enumerate().map(|(k, r)| Deposit { ore: r.ore, size: sizes[k % 3], at, cell: k as u32, rock: Rock::ALL[k % 7], why: r.why }).collect()
    }

    use crate::alive::tests::small_world;
    use std::collections::BTreeSet;

    /// Every ore with every size, on dry land, one of each in a cell, and far enough apart.
    #[test]
    fn deposits_are_where_they_can_be() {
        let w = small_world();
        let rocks = Rocks::of(&w);
        let all = find(&rocks);
        assert!(all == find(&rocks));
        for ore in Ore::ALL {
            assert!(all.iter().any(|d| d.ore == ore), "no {}", ore.label());
        }
        assert!([Size::Small, Size::Large, Size::Great].iter().all(|s| all.iter().any(|d| d.size == *s)));
        assert_eq!(all.iter().map(Deposit::key).collect::<BTreeSet<_>>().len(), all.len());
        for (i, d) in all.iter().enumerate() {
            assert!(w.tectonics.height_m.sample(d.at) > 0.0 && d.rock == rocks.at(d.at));
            assert!(all[..i].iter().all(|o| o.ore != d.ore || o.at.angle_between(d.at) * rocks.radius_km > 80.0));
        }
        // On an Earth, some for every million square kilometres.
        let land = w.tectonics.land_fraction as f64 * 510.0;
        assert!((4.0..20.0).contains(&(all.len() as f64 / land)), "{} on {land} million km²", all.len());
    }

    #[test]
    fn a_finer_world_has_the_same_deposits() {
        let coarse = small_world();
        let mut p = coarse.params.clone();
        p.tectonics.res = 96;
        assert!(find(&Rocks::of(&coarse)) == find(&Rocks::of(&crate::generate(&p))));
    }

    #[test]
    fn reasons_are_plain_sentences() {
        for r in &RULES {
            assert!(r.why.ends_with('.') && r.why.len() < 100, "{}", r.why);
        }
        // Each is stored by its own key.
        assert_eq!(RULES.iter().map(|r| r.key).collect::<BTreeSet<_>>().len(), RULES.len());
        assert_eq!(RULES.iter().map(|r| r.why).collect::<BTreeSet<_>>().len(), RULES.len());
    }
}
