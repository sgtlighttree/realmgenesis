//! What each region has to sell, where it goes, and which roads and routes are busy
//! (`docs/design/alive-world-roads-and-provinces.md` §7). Not an economy: towns don't grow or
//! shrink by it, and nothing that comes earlier depends on it.

use crate::rocks::finds::{Deposit, Ore, Size};
use rg_geo::DetMath;
use super::rg_routes::travel::{HARBOUR_DAYS, QUAY_DAYS};
use super::rg_routes::{RoadClass, Routes};
use super::rg_settle::{Settlement, Society};
use rg_climate::{ClimateFields, Koppen};
use rg_geo::CubeField;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm01, par_map, par_map_heavy, smoothstep};
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

/// Keep the order: it is the order of the table [`GOODS`]. New ones go at the end.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Good {
    Grain,
    Cattle,
    Horses,
    Wool,
    Timber,
    Furs,
    Fish,
    Salt,
    Wine,
    OliveOil,
    Cotton,
    Silk,
    Spices,
    Incense,
    Stone,
    Iron,
    Copper,
    Silver,
    Crafts,
    Tin,
    Gold,
    Gems,
    Coal,
    Pottery,
}

const COUNT: usize = 24;

struct Facts {
    good: Good,
    word: &'static str,
    /// Value of a kilogram, where wheat is 10: decides how far it is worth carrying.
    price: f64,
    /// What a person without it spends on it, relative to the other goods.
    need: f64,
    /// How strong it is in an ordinary region: a town is known for what it has more of than others.
    usual: f64,
}

/// Only the order of the prices is meant to be right. All our own choice.
const GOODS: [Facts; COUNT] = [
    Facts { good: Good::Grain, word: "grain", price: 10.0, need: 2.0, usual: 0.40 },
    Facts { good: Good::Cattle, word: "cattle", price: 30.0, need: 1.0, usual: 0.42 },
    Facts { good: Good::Horses, word: "horses", price: 80.0, need: 0.4, usual: 0.38 },
    Facts { good: Good::Wool, word: "wool", price: 75.0, need: 1.2, usual: 0.28 },
    Facts { good: Good::Timber, word: "timber", price: 3.0, need: 1.0, usual: 0.42 },
    Facts { good: Good::Furs, word: "furs", price: 400.0, need: 0.6, usual: 0.25 },
    Facts { good: Good::Fish, word: "fish", price: 12.0, need: 1.0, usual: 0.45 },
    Facts { good: Good::Salt, word: "salt", price: 10.0, need: 1.5, usual: 0.25 },
    Facts { good: Good::Wine, word: "wine", price: 20.0, need: 1.2, usual: 0.30 },
    Facts { good: Good::OliveOil, word: "olive oil", price: 40.0, need: 0.8, usual: 0.25 },
    Facts { good: Good::Cotton, word: "cotton", price: 100.0, need: 0.8, usual: 0.45 },
    Facts { good: Good::Silk, word: "silk", price: 8000.0, need: 0.8, usual: 0.15 },
    Facts { good: Good::Spices, word: "spices", price: 800.0, need: 1.0, usual: 0.26 },
    Facts { good: Good::Incense, word: "incense", price: 200.0, need: 0.4, usual: 0.15 },
    Facts { good: Good::Stone, word: "fine stone", price: 2.0, need: 0.4, usual: 0.25 },
    Facts { good: Good::Iron, word: "iron", price: 30.0, need: 1.0, usual: 0.20 },
    Facts { good: Good::Copper, word: "copper", price: 75.0, need: 0.6, usual: 0.18 },
    Facts { good: Good::Silver, word: "silver", price: 5000.0, need: 0.6, usual: 0.12 },
    Facts { good: Good::Crafts, word: "crafts", price: 200.0, need: 1.5, usual: 0.35 },
    Facts { good: Good::Tin, word: "tin", price: 150.0, need: 0.3, usual: 0.15 },
    Facts { good: Good::Gold, word: "gold", price: 60_000.0, need: 0.6, usual: 0.12 },
    Facts { good: Good::Gems, word: "gems", price: 100_000.0, need: 0.3, usual: 0.12 },
    Facts { good: Good::Coal, word: "coal", price: 1.5, need: 0.3, usual: 0.25 },
    Facts { good: Good::Pottery, word: "pottery", price: 15.0, need: 0.4, usual: 0.25 },
];

impl Good {
    pub const ALL: [Good; COUNT] = {
        let mut all = [Good::Grain; COUNT];
        let mut k = 0;
        while k < COUNT {
            all[k] = GOODS[k].good;
            k += 1;
        }
        all
    };

    /// In plain words, in lower case.
    pub fn word(self) -> &'static str {
        GOODS[self as usize].word
    }
}

/// "wine, salt and fish".
pub fn listed(words: &[&str]) -> String {
    match words {
        [] => String::new(),
        [one] => one.to_string(),
        [first @ .., last] => format!("{} and {last}", first.join(", ")),
    }
}

/// A good that a town sells or buys, and the town (`SettlementId`) most of it goes to or comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Deal {
    pub good: Good,
    pub with: u32,
}

/// One town's part in the trade.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Market {
    /// `SettlementId`.
    pub town: u32,
    /// 1 = nowhere else do more goods change hands or go from cart to ship.
    pub rank: u32,
    /// What it is known for, the most important first; at most three.
    pub sells: Vec<Deal>,
    /// What it brings in from elsewhere, the same way.
    pub buys: Vec<Deal>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Trade {
    /// In the order of `Society::settlements`.
    pub markets: Vec<Market>,
    /// How busy each road of `Routes::roads` is: 1 = the busiest way of the world.
    pub roads: Vec<f32>,
    /// The same for `Routes::sea`.
    pub sea: Vec<f32>,
}

pub(super) struct Input<'a> {
    pub seed: u64,
    pub radius_km: f64,
    /// Normal's ground, like everything the people see.
    pub height_m: &'a CubeField<f32>,
    pub lake_depth_m: Option<&'a CubeField<f32>>,
    pub climate: &'a ClimateFields,
    pub deposits: &'a [Deposit],
    pub society: &'a Society,
    pub routes: &'a Routes,
}

/// Country people bring their goods from this far, km: two days on foot there and back.
const AROUND_KM: f64 = 75.0;
/// A town sells what its land gives at least this well (0..1), at most so many goods.
const SELLS: f64 = 0.25;
const MOST: usize = 3;
/// What is dug near a town is worth to its trade as much as so many people's work, by the size of
/// the find: a great one supplies the world from a small town.
fn output(size: Size) -> f64 {
    match size {
        Size::Small => 5_000.0,
        Size::Large => 30_000.0,
        Size::Great => 200_000.0,
    }
}

/// How far around a find towns live from it, km: people walk farther to a great one.
fn draws_from(size: Size) -> f64 {
    AROUND_KM * match size {
        Size::Small => 1.0,
        Size::Large => 1.5,
        Size::Great => 2.0,
    }
}

/// Clay is sold as pots.
fn sold_as(ore: Ore) -> Good {
    match ore {
        Ore::Iron => Good::Iron,
        Ore::Copper => Good::Copper,
        Ore::Tin => Good::Tin,
        Ore::Gold => Good::Gold,
        Ore::Silver => Good::Silver,
        Ore::Coal => Good::Coal,
        Ore::Salt => Good::Salt,
        Ore::Gems => Good::Gems,
        Ore::Stone => Good::Stone,
        Ore::Clay => Good::Pottery,
    }
}

/// Carriage, in the money of the price edict of 301 CE per kg of wheat and km (design document,
/// S2): by sea, down and up a river, by wagon.
const BY_SEA: f64 = 0.00067;
const DOWNSTREAM: f64 = 0.0034;
const UPSTREAM: f64 = 0.0068;
const BY_WAGON: f64 = 0.035;
/// On a path, with pack animals: our choice, as the next three.
const BY_PACK: f64 = 0.06;
/// Loading and unloading.
const HANDLING: f64 = 0.1;
/// Days on the way that halve the wish to trade. News and trust travel no faster than goods.
const PATIENCE_DAYS: f64 = 25.0;
/// The good for whose price merchants choose their way.
const TYPICAL_PRICE: f64 = 40.0;
/// What goods that only pass through count for, beside those that change hands there.
const PASSING: f64 = 0.1;
/// Wagons make 24 km on a day on which people walk 30.
const WAGON: f64 = 30.0 / 24.0;

pub(super) fn trade(input: &Input) -> Trade {
    let towns = &input.society.settlements;
    let mut has = strengths(input);
    let mined = mines(input, &mut has);
    let offers: Vec<Vec<(usize, f64)>> = has.iter().map(offers).collect();
    // Who sells each good: position in the list of towns, and how much.
    let mut sellers: Vec<Vec<(usize, f64)>> = vec![Vec::new(); COUNT];
    for (t, o) in offers.iter().enumerate() {
        for &(g, share) in o {
            sellers[g].push((t, share * towns[t].population as f64 + mined[t][g]));
        }
    }
    let net = Net::new(input.routes);
    let knot_of: BTreeMap<u32, usize> = input.routes.knots.iter().enumerate().filter_map(|(k, n)| Some((n.town?, k))).collect();
    let knots: Vec<Option<usize>> = towns.iter().map(|t| knot_of.get(&t.id.0).copied()).collect();
    let bought = par_map_heavy(towns.len(), |t| knots[t].map(|k| net.buy(towns[t].population as f64, &has[t], k, &sellers, &knots)));

    let mut through = vec![0.0f64; net.legs.len()];
    let mut at = vec![0.0f64; towns.len()];
    let mut sold: BTreeMap<(usize, usize), Tally> = BTreeMap::new(); // by seller and good
    let town_at: BTreeMap<usize, usize> = knots.iter().enumerate().filter_map(|(t, k)| Some(((*k)?, t))).collect();
    let mut buys: Vec<Vec<Deal>> = vec![Vec::new(); towns.len()];
    for (t, b) in bought.iter().enumerate() {
        let Some(b) = b else { continue };
        for &(leg, value) in &b.legs {
            through[leg] += value;
        }
        for (knot, value) in &b.knots {
            if let Some(&t) = town_at.get(knot) {
                at[t] += value;
            }
        }
        let mut goods: BTreeMap<usize, Tally> = BTreeMap::new();
        for &(g, from, value) in &b.deals {
            goods.entry(g).or_default().add(value, from);
            sold.entry((from, g)).or_default().add(value, t);
        }
        buys[t] = top(goods.into_iter().collect(), towns);
    }
    let sells = |t: usize| top(sold.range((t, 0)..(t, COUNT)).map(|(k, &v)| (k.1, v)).collect(), towns);
    let mut markets: Vec<Market> = buys.into_iter().enumerate().map(|(t, buys)| Market { town: towns[t].id.0, rank: 0, sells: sells(t), buys }).collect();
    let mut order: Vec<usize> = (0..towns.len()).collect();
    order.sort_by(|&a, &b| at[b].total_cmp(&at[a]).then(towns[a].id.cmp(&towns[b].id)));
    for (k, t) in order.into_iter().enumerate() {
        markets[t].rank = k as u32 + 1;
    }
    let most = through.iter().fold(0.0f64, |a, &b| a.max(b)).max(1e-9);
    // Four digits: what the last ones say isn't worth storing.
    let mut busy = through.iter().map(|v| ((v / most * 1e4).round() / 1e4) as f32);
    let roads = busy.by_ref().take(input.routes.roads.len()).collect();
    Trade { markets, roads, sea: busy.collect() }
}

/// A good's whole value, and the partner with the largest part of it.
#[derive(Clone, Copy, Default)]
struct Tally {
    value: f64,
    with: usize,
    most: f64,
}

impl Tally {
    fn add(&mut self, value: f64, with: usize) {
        self.value += value;
        if value > self.most {
            (self.with, self.most) = (with, value);
        }
    }
}

/// The three most valuable goods, without those that hardly matter beside the first.
fn top(mut goods: Vec<(usize, Tally)>, towns: &[Settlement]) -> Vec<Deal> {
    goods.sort_by(|a, b| b.1.value.total_cmp(&a.1.value).then(a.0.cmp(&b.0)));
    let first = goods.first().map_or(0.0, |d| d.1.value);
    goods.into_iter().take(MOST).filter(|d| d.1.value > 0.1 * first).map(|(g, d)| Deal { good: Good::ALL[g], with: towns[d.with].id.0 }).collect()
}

/// The goods a town has more of than others, and how its trade is shared among them.
fn offers(has: &[f64; COUNT]) -> Vec<(usize, f64)> {
    let mut all: Vec<(usize, f64)> = (0..COUNT).filter(|&g| has[g] >= SELLS).map(|g| (g, has[g] / GOODS[g].usual)).collect();
    all.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    all.truncate(MOST);
    let sum: f64 = all.iter().map(|o| o.1).sum();
    all.into_iter().map(|(g, s)| (g, s / sum)).collect()
}

/// Give the finds to the towns near them: how strong each town is in what is dug there goes into
/// `has` (0..1). Returns the [`output`] of its mines, which the towns around one find share.
fn mines(input: &Input, has: &mut [[f64; COUNT]]) -> Vec<[f64; COUNT]> {
    let towns = &input.society.settlements;
    let mut mined = vec![[0.0; COUNT]; towns.len()];
    for d in input.deposits {
        let g = sold_as(d.ore) as usize;
        let reach = draws_from(d.size);
        // Chords do: the reach is short.
        let near: Vec<(usize, f64)> = towns.iter().enumerate().map(|(t, town)| (t, town.dir.distance(d.at) * input.radius_km)).filter(|n| n.1 <= reach).map(|(t, km)| (t, 1.0 - 0.5 * km / reach)).collect();
        // Nearness counts three times, so that the town beside the mine has most of it.
        let all: f64 = near.iter().map(|n| n.1.powi_det(3)).sum();
        let strong = match d.size {
            Size::Small => 0.55,
            Size::Large => 0.8,
            Size::Great => 1.0,
        };
        for (t, near) in near {
            has[t][g] = has[t][g].max(strong * near);
            mined[t][g] += output(d.size) * near.powi_det(3) / all;
        }
    }
    mined
}

/// How well the land around each town gives each good, 0..1, without what is dug.
fn strengths(input: &Input) -> Vec<[f64; COUNT]> {
    let grid = super::society_grid();
    let salt = (input.seed ^ (input.seed >> 32)) as u32 ^ 0x7A4D_E000;
    let cells = par_map(grid.n, |a| yields(input, &grid, salt, a));
    let towns = &input.society.settlements;
    par_map_heavy(towns.len(), |t| {
        let (at, here) = (towns[t].dir, grid.nearest_node(towns[t].dir));
        // The cell and two rings around it, as far as they are near enough.
        let mut near = vec![here];
        for _ in 0..2 {
            for a in near.clone() {
                near.extend(grid.neighbors(a).iter().map(|&b| b as usize));
            }
            near.sort_unstable();
            near.dedup();
        }
        near.retain(|&a| a == here || grid.dir[a].distance(at) * input.radius_km <= AROUND_KM);
        let mut sum = [0.0; COUNT];
        for &a in &near {
            for (s, y) in sum.iter_mut().zip(cells[a]) {
                *s += y / near.len() as f64;
            }
        }
        // A tenth of the land is enough to make a region known for its salt or its fish.
        for g in [Good::Salt, Good::Fish] {
            sum[g as usize] = (2.5 * sum[g as usize]).min(1.0);
        }
        let people = towns[t].population as f64;
        sum[Good::Crafts as usize] = people / (people + 80_000.0);
        sum
    })
}

/// How well one cell gives each good, 0..1. The rules follow where these goods come from on
/// Earth; the numbers are ours. What is dug comes from the deposits ([`mines`]).
fn yields(input: &Input, grid: &Grid, salt: u32, a: usize) -> [f64; COUNT] {
    use Koppen::*;
    let d = grid.dir[a];
    let sample = grid.node_sample[a] as usize;
    let height = input.height_m.sample(d) as f64;
    let around: Vec<f64> = grid.neighbors(a).iter().map(|&b| input.height_m.sample(grid.dir[b as usize]) as f64).collect();
    let c = input.climate;
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    let x = ((lon / std::f64::consts::TAU + 0.5) * c.width as f64) as u32 % c.width;
    let y = (((0.5 - lat / std::f64::consts::PI) * c.height as f64) as u32).min(c.height - 1);
    let mut out = [0.0; COUNT];
    let mut set = |g: Good, v: f64| out[g as usize] = v.clamp(0.0, 1.0);
    if height <= 0.0 {
        // Shelves feed the most fish, cold ones above all.
        let warm = c.temp_c[c.index(x, y)].iter().sum::<f32>() as f64 / 12.0;
        set(Good::Fish, (1.0 - smoothstep(100.0, 600.0, -height)) * (1.0 - 0.6 * smoothstep(12.0, 24.0, warm)));
        return out;
    }
    let Some(k) = Koppen::from_u8(c.koppen.data[c.koppen.index(x, y)]) else { return out };
    let land = input.society.habitability.data[sample] as f64;
    let people = input.society.rural_per_km2.data[sample] as f64;
    let relief = around.iter().map(|h| (h.max(0.0) - height).abs()).fold(0.0, f64::max);
    let coast = around.iter().any(|&h| h <= 0.0);
    let below = |m: f64| 1.0 - smoothstep(m, 1.6 * m, height);
    // Some regions have it and others don't, where the climate alone would say yes.
    let found = |stream: u32, freq: f64, least: f64| smoothstep(least, least + 0.12, fbm01(d, salt ^ (stream * 0x0101), freq, 3));
    let is = |list: &[(&[Koppen], f64)]| list.iter().find(|l| l.0.contains(&k)).map_or(0.0, |l| l.1);

    set(Good::Grain, 1.4 * land * below(1200.0) * is(&[(&[Af, Am, ET, EF, BWh, BWk], 0.4), (&[Aw, BSh], 0.7), (&Koppen::ALL, 1.0)]));
    set(Good::Cattle, is(&[(&[Aw, BSh, Cfb], 0.9), (&[Cfa, Cwa, Cwb, Dfb, BSk], 0.6), (&[Dfa, Dwb], 0.5)]) * below(1500.0));
    set(Good::Horses, is(&[(&[BSk], 1.0), (&[BSh], 0.6), (&[Dfa, Dwa, Dsa, Dsb], 0.5), (&[BWk], 0.4)]) * (1.0 - smoothstep(300.0, 900.0, relief)));
    set(Good::Wool, is(&[(&[Cfb, Cfc, Csb, Cwb], 0.8), (&[BSk, Csa, Dsb], 0.6)]) + 0.4 * smoothstep(500.0, 1200.0, height) * is(&[(&[Cfa, Cfb, Csa, Csb, Cwa, Cwb, Dfb, Dsb, Dwb, BSk], 1.0)]));
    let forest = is(&[(&[Af, Am, Cfb, Cfc, Dfb, Dfc, Dwb, Dwc], 1.0), (&[Cfa, Cwa, Cwb, Dfa, Dwa, Dsb, Dsc], 0.7), (&[Aw, Csb], 0.3)]);
    set(Good::Timber, forest * (1.0 - smoothstep(8.0, 45.0, people)) * below(2000.0));
    set(Good::Furs, is(&[(&[Dfc, Dfd, Dwc, Dwd, Dsc, Dsd], 1.0), (&[ET], 0.6), (&[Dfb, Dwb], 0.35)]) * (1.0 - smoothstep(3.0, 25.0, people)));
    // Pans on a dry coast, and the shores of lakes in dry land.
    let lake = input.lake_depth_m.is_some_and(|l| l.nearest(d) > 0.0 || grid.neighbors(a).iter().any(|&b| l.nearest(grid.dir[b as usize]) > 0.0));
    let dry = is(&[(&[BWh, BWk], 1.0), (&[BSh, BSk], 0.8), (&[Csa], 0.5)]);
    set(Good::Salt, if coast { dry } else if lake { dry * is(&[(&[BWh, BWk, BSh, BSk], 1.0)]) } else { 0.0 });
    set(Good::Wine, is(&[(&[Csa, Csb], 1.0), (&[Cfa, BSk], 0.35), (&[Cfb], 0.4)]) * below(700.0) * smoothstep(0.1, 0.4, land));
    set(Good::OliveOil, is(&[(&[Csa], 1.0), (&[Csb, BSh], 0.4)]) * below(600.0) * smoothstep(0.05, 0.3, land));
    set(Good::Cotton, is(&[(&[Cwa, BSh, Aw], 1.0), (&[Cfa, BWh], 0.5)]) * below(900.0) * smoothstep(0.1, 0.4, land) * found(1, 4.0, 0.45));
    set(Good::Silk, is(&[(&[Cwa, Cfa], 1.0), (&[Cwb], 0.6)]) * smoothstep(5.0, 25.0, people) * found(2, 3.0, 0.55));
    set(Good::Spices, is(&[(&[Af, Am], 1.0), (&[Aw], 0.3)]) * below(900.0) * found(3, 4.0, 0.45));
    set(Good::Incense, is(&[(&[BWh], 1.0), (&[BSh], 0.6)]) * found(4, 4.0, 0.55));
    out
}

#[derive(Clone, Copy, PartialEq)]
enum By {
    Cart,
    Ship,
    Boat,
}

/// The roads and routes as merchants see them.
struct Net {
    /// By leg: cart, ship or boat.
    by: Vec<By>,
    /// By leg (roads first, then ships): price per kg of wheat, and days, for goods that go from
    /// the first end to the second and back.
    legs: Vec<[(f64, f64); 2]>,
    /// From each knot: where to, by which leg, and whether that is from its second end to its first.
    around: Vec<Vec<(usize, usize, bool)>>,
}

/// What one town brings in.
#[derive(Clone)]
struct Bought {
    /// Good, seller (position in the list of towns) and value.
    deals: Vec<(usize, usize, f64)>,
    /// Value on each leg used, and the value that changes hands or vehicles at each knot.
    legs: Vec<(usize, f64)>,
    knots: Vec<(usize, f64)>,
}

impl Net {
    fn new(routes: &Routes) -> Net {
        let mut net = Net { by: Vec::new(), legs: Vec::new(), around: vec![Vec::new(); routes.knots.len()] };
        for r in &routes.roads {
            let days = r.walk_h / 6.0;
            let per_km = if r.class == RoadClass::Trail { BY_PACK } else { BY_WAGON };
            net.add(By::Cart, r.ends, [(per_km * 30.0 * days, WAGON * days); 2]);
        }
        for s in &routes.sea {
            let (out, home) = if s.river { (DOWNSTREAM, UPSTREAM) } else { (BY_SEA, BY_SEA) };
            let wait = if s.river { QUAY_DAYS } else { HARBOUR_DAYS };
            net.add(if s.river { By::Boat } else { By::Ship }, s.ends, [(HANDLING + out * s.km, wait + s.out_days), (HANDLING + home * s.km, wait + s.home_days)]);
        }
        net
    }

    fn add(&mut self, by: By, ends: [u32; 2], both: [(f64, f64); 2]) {
        let [a, b] = ends.map(|e| e as usize);
        self.around[a].push((b, self.legs.len(), false));
        self.around[b].push((a, self.legs.len(), true));
        self.legs.push(both);
        self.by.push(by);
    }

    /// Bring a town (at `knot`) what it lacks: from everyone who sells it, more from those who
    /// have much and are near. The result doesn't depend on other buyers.
    fn buy(&self, people: f64, has: &[f64; COUNT], knot: usize, sellers: &[Vec<(usize, f64)>], knots: &[Option<usize>]) -> Bought {
        // From the town outwards, but with the costs of the way in.
        let n = self.around.len();
        let mut best: Vec<Option<(u64, f64, f64)>> = vec![None; n];
        let mut way: Vec<Option<(usize, usize)>> = vec![None; n];
        let mut order = Vec::new();
        let mut done = vec![false; n];
        best[knot] = Some((0, 0.0, 0.0));
        let mut heap = BinaryHeap::from([Reverse((0u64, knot))]);
        while let Some(Reverse((_, a))) = heap.pop() {
            if std::mem::replace(&mut done[a], true) {
                continue;
            }
            order.push(a);
            let (t, cost, days) = best[a].expect("it was reached");
            for &(b, leg, backwards) in &self.around[a] {
                // Goods come from `b` to `a`.
                let (c, d) = self.legs[leg][usize::from(!backwards)];
                // Whole numbers, so that the choice is the same on every machine.
                let next = t + ((c / TYPICAL_PRICE + d / PATIENCE_DAYS) * 1e6) as u64 + 1;
                if best[b].is_none_or(|o| next < o.0) {
                    best[b] = Some((next, cost + c, days + d));
                    way[b] = Some((a, leg));
                    heap.push(Reverse((next, b)));
                }
            }
        }
        let mut from_knot = vec![0.0; n];
        let mut deals = Vec::new();
        for (g, facts) in GOODS.iter().enumerate() {
            let need = people * facts.need * (1.0 - has[g] / SELLS).max(0.0);
            if need == 0.0 {
                continue;
            }
            let pulls: Vec<(usize, usize, f64)> = sellers[g].iter().filter_map(|&(s, much)| {
                let at = knots[s]?;
                let (_, cost, days) = best[at]?;
                let far = 1.0 + cost / facts.price + days / PATIENCE_DAYS;
                (at != knot).then(|| (s, at, much / far.powi_det(3)))
            }).collect();
            // A little of everything can be done without: far from all sellers people do.
            let all = pulls.iter().map(|p| p.2).sum::<f64>() + ENOUGH;
            for (s, at, pull) in pulls {
                let value = need * pull / all;
                deals.push((g, s, value));
                from_knot[at] += value;
            }
        }
        // Down the tree of ways to the town, the farthest first.
        let mut legs = Vec::new();
        let mut handled = from_knot.clone();
        for &a in order.iter().rev() {
            let value = from_knot[a];
            if let (true, Some((b, leg))) = (value > 0.0, way[a]) {
                legs.push((leg, value));
                from_knot[b] += value;
                // What only sails past brings a port little.
                let changes = way[b].is_none_or(|(_, next)| self.by[next] != self.by[leg]);
                handled[b] += if changes { value } else { PASSING * value };
            }
        }
        Bought { deals, legs, knots: handled.into_iter().enumerate().filter(|k| k.1 > 0.0).collect() }
    }
}

/// Offers (people × share, weakened by the way) that cover half the need.
const ENOUGH: f64 = 20_000.0;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{settle_again, tests::peopled_world};
    use std::collections::BTreeSet;

    #[test]
    fn trade_makes_sense() {
        assert_eq!((listed(&["salt"]), listed(&["wine", "salt", "fish"])), ("salt".into(), "wine, salt and fish".into()));
        assert!(GOODS.iter().enumerate().all(|(k, g)| g.good as usize == k), "the table is in the order of the enum");
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let (t, towns) = (&a.trade, &a.society.settlements);
        assert!(t.markets.iter().map(|m| m.town).eq(towns.iter().map(|t| t.id.0)));
        assert_eq!(t.markets.iter().map(|m| m.rank as usize).collect::<BTreeSet<_>>(), (1..=towns.len()).collect());
        assert_eq!((t.roads.len(), t.sea.len()), (a.routes.roads.len(), a.routes.sea.len()));
        let busiest = t.roads.iter().chain(&t.sea).fold(0.0f32, |m, &b| m.max(b));
        assert!(busiest == 1.0 && t.roads.iter().chain(&t.sea).all(|b| (0.0..=1.0).contains(b)));

        // Nobody trades with himself or with a town that isn't there, and what comes from a
        // town is what that town sells.
        let mut kinds = BTreeSet::new();
        for m in &t.markets {
            assert!(m.sells.len() <= MOST && m.buys.len() <= MOST);
            for d in m.sells.iter().chain(&m.buys) {
                assert!(d.with != m.town && a.market(d.with).is_some(), "{m:?}");
            }
            assert!(m.buys.iter().all(|d| m.sells.iter().all(|s| s.good != d.good)), "it brings in what it is known for: {m:?}");
            kinds.extend(m.sells.iter().map(|d| d.good));
        }
        assert!(kinds.len() >= 12, "only {kinds:?} are sold");
        // The claims fit the land.
        let sellers = |g: Good| towns.iter().zip(&t.markets).filter(move |m| m.1.sells.iter().any(|d| d.good == g)).map(|m| m.0);
        let share = |g: Good, ok: &dyn Fn(&str) -> bool| {
            let all: Vec<bool> = sellers(g).map(|t| ok(crate::koppen_code(t.koppen))).collect();
            all.iter().filter(|&&b| b).count() as f64 / all.len().max(1) as f64
        };
        for (g, cold) in [(Good::Spices, false), (Good::OliveOil, false), (Good::Cotton, false), (Good::Furs, true)] {
            if sellers(g).count() > 5 {
                let right = share(g, &|k| k.starts_with(['D', 'E']) == cold);
                assert!(right > 0.85, "{g:?}: {right:.2} in the right climate");
            }
        }
        let near_water = |t: &Settlement| {
            let (x, y) = t.dir.any_orthonormal_pair();
            let far = (0..64).map(|k| ((k as f64 * 0.785).sin_cos_det(), (1 + k / 8) as f64 * 14.0 / 6371.0));
            far.map(|((s, c), r)| (t.dir + (x * c + y * s) * r).normalize()).any(|d| w.tectonics.height_m.sample(d) <= 0.0 || w.hydrology.as_ref().unwrap().lake_depth_m.nearest(d) > 0.0)
        };
        assert!(sellers(Good::Fish).count() > 10 && sellers(Good::Fish).all(near_water));
        // What is dug is sold near a find, and a great one supplies more towns than a small one.
        let radius_km = w.params.tectonics.radius_m / 1000.0;
        let beside = |t: &Settlement, d: &Deposit| t.dir.distance(d.at) * radius_km <= draws_from(d.size);
        let mut buyers = [Size::Small, Size::Large, Size::Great].map(|size| (size, 0, 0));
        for ore in Ore::ALL.into_iter().filter(|&o| o != Ore::Salt) {
            let finds: Vec<&Deposit> = a.deposits.iter().filter(|d| d.ore == ore).collect();
            assert!(sellers(sold_as(ore)).all(|t| finds.iter().any(|d| beside(t, d))), "{ore:?} from nowhere");
            for d in finds {
                let from_here = |m: &&Market| m.buys.iter().any(|b| b.good == sold_as(ore) && towns.iter().any(|t| t.id.0 == b.with && beside(t, d)));
                let count = buyers.iter_mut().find(|b| b.0 == d.size).unwrap();
                *count = (d.size, count.1 + 1, count.2 + t.markets.iter().filter(from_here).count());
            }
        }
        let [small, _, great] = buyers.map(|(_, finds, buyers)| buyers as f64 / finds as f64);
        assert!(great > 3.0 * small, "finds and buyers: {buyers:?}");
        // Great markets are large towns or stand where ways meet, not hamlets.
        let first: Vec<_> = towns.iter().zip(&t.markets).filter(|m| m.1.rank <= 10).collect();
        let ways = |t: &Settlement| {
            let ends = a.routes.roads.iter().map(|r| r.ends).chain(a.routes.sea.iter().map(|r| r.ends)).flatten();
            ends.filter(|&k| a.routes.knots[k as usize].town == Some(t.id.0)).count()
        };
        let large = |t: &Settlement| t.population >= 20_000;
        assert!(first.iter().all(|m| large(m.0) || ways(m.0) >= 3) && first.iter().filter(|m| large(m.0)).count() >= 5, "{first:?}");

        // One small town less: hardly anyone sells something else.
        let mut edits = w.params.alive.edits.clone();
        let small = towns.iter().max_by_key(|t| t.rank).unwrap();
        edits.remove_town(w.params.tectonics.seed, small);
        let after = settle_again(&w, &crate::alive::AliveParams { edits, ..w.params.alive.clone() }, &|_| true).unwrap();
        let goods = |m: &Market| m.sells.iter().map(|d| d.good).collect::<Vec<_>>();
        let changed = t.markets.iter().filter(|m| after.market(m.town).is_some_and(|n| goods(n) != goods(m))).count();
        assert!(changed * 50 <= towns.len(), "{changed} of {} sell something else", towns.len());
    }
}
