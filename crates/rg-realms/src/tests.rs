use super::*;
use glam::DVec3;
use rg_climate::{Koppen, LatLonGrid};
use rg_geo::CubeField;
use rg_tectonics::util::fbm;
use std::sync::OnceLock;

/// A small made-up planet. People live wherever there is land; the best-placed cells far from
/// each other are towns, and some of those capitals.
struct Planet {
    height: CubeField<f32>,
    people: CubeField<f32>,
    habitability: CubeField<f32>,
    koppen: LatLonGrid<u8>,
    rivers: Vec<RiverStretch>,
    towns: Vec<Town>,
}

impl Planet {
    fn new(res: u32, height: impl Fn(DVec3) -> f64) -> Planet {
        let height = CubeField::from_fn(res, |d| height(d) as f32);
        let habitability = CubeField::from_fn(res, |d| if height.sample(d) > 0.0 { (1.0 - d.z * d.z) as f32 } else { 0.0 });
        let cell_km2 = 4.0 * std::f64::consts::PI * 6371.0f64.powi(2) / (6 * res * res) as f64;
        let people = CubeField { res, data: habitability.data.iter().map(|h| h * 6.0 * cell_km2 as f32).collect() };
        let koppen = LatLonGrid::from_fn(90, 45, |lat, _| if lat.abs() > 1.1 { Koppen::Dfc as u8 } else { Koppen::Cfb as u8 });
        Planet { height, people, habitability, koppen, rivers: Vec::new(), towns: Vec::new() }
    }

    /// The town in the cell that holds `d`.
    fn town(&self, d: DVec3, population: u32, capital: bool) -> Town {
        let grid = Grid::new(self.people.res);
        let node = grid.nearest_node(d.normalize());
        Town { id: grid.node_sample[node], dir: grid.dir[node], population, capital }
    }

    fn input(&self) -> RealmsInput<'_> {
        RealmsInput {
            radius_m: 6_371_000.0,
            height_m: &self.height,
            lake_depth_m: None,
            rivers: &self.rivers,
            koppen: &self.koppen,
            people: &self.people,
            habitability: &self.habitability,
            towns: &self.towns,
        }
    }

    /// Noise continents with a few hundred towns.
    fn continents(res: u32) -> Planet {
        let mut p = Planet::new(res, |d| fbm(d, 11, 1.5, 5, 0.5) * 5000.0);
        // Spread evenly by the golden angle; every ninth is a capital.
        for k in 0..600 {
            let z = 1.0 - (2.0 * k as f64 + 1.0) / 600.0;
            let (s, c) = (k as f64 * 2.399963).sin_cos();
            let d = DVec3::new(c * (1.0 - z * z).sqrt(), s * (1.0 - z * z).sqrt(), z);
            let t = p.town(d, 3000 + 700 * (k * 37 % 101), k % 9 == 0);
            if p.height.sample(t.dir) > 0.0 {
                p.towns.push(t);
            }
        }
        p
    }

    fn get() -> &'static Planet {
        static P: OnceLock<Planet> = OnceLock::new();
        P.get_or_init(|| Planet::continents(96))
    }
}

fn divided() -> &'static Realms {
    static R: OnceLock<Realms> = OnceLock::new();
    R.get_or_init(|| realms(&Planet::get().input(), &RealmParams::default(), &Edits::default()))
}

fn owner_at(f: &CubeField<u16>, d: DVec3) -> u16 {
    let grid = Grid::new(f.res);
    f.data[grid.node_sample[grid.nearest_node(d)] as usize]
}

/// A square ring of half-width `r` radians around `d`.
fn square(d: DVec3, r: f64) -> Shape {
    let east = DVec3::Z.cross(d).normalize();
    let north = d.cross(east);
    Shape::Polygon([(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(x, y)| (d + east * (x * r) + north * (y * r)).normalize()).to_vec())
}

#[test]
fn same_input_same_realms() {
    let again = realms(&Planet::get().input(), &RealmParams::default(), &Edits::default());
    assert!(again == *divided());
    assert!(again.states.len() > 20 && again.cultures.len() > 10, "{} states, {} cultures", again.states.len(), again.cultures.len());
}

#[test]
fn parents_come_before_their_children() {
    for (k, c) in divided().cultures.iter().enumerate() {
        match c.parent {
            Some(p) => {
                assert!((p.culture as usize) < k);
                assert_eq!(c.family, divided().cultures[p.culture as usize].family);
            }
            None => assert_eq!(c.family as usize, k),
        }
    }
    assert!(divided().cultures.iter().any(|c| c.parent.is_some()));
}

/// The land cells joined to `start` by land that `with` accepts.
fn joined(grid: &Grid, land: &[bool], start: usize, with: impl Fn(usize) -> bool) -> Vec<bool> {
    let mut seen = vec![false; grid.n];
    let mut todo = vec![start];
    seen[start] = true;
    while let Some(a) = todo.pop() {
        for &b in grid.neighbors(a) {
            let b = b as usize;
            if !seen[b] && land[b] && with(b) {
                seen[b] = true;
                todo.push(b);
            }
        }
    }
    seen
}

#[test]
fn every_state_is_joined_to_its_seat_except_overseas() {
    let (p, r) = (Planet::get(), divided());
    let grid = Grid::new(p.people.res);
    let land: Vec<bool> = ground::Ground::new(&p.input(), &grid, 1).cells.iter().map(|c| c.is_land).collect();
    let owner = |a: usize| r.state.data[grid.node_sample[a] as usize];
    for (k, s) in r.states.iter().enumerate() {
        let seat = grid.sample_node[s.id.0 as usize] as usize;
        assert_eq!(owner(seat), k as u16, "a state holds its seat");
        let home = joined(&grid, &land, seat, |a| owner(a) == k as u16);
        let continent = joined(&grid, &land, seat, |_| true);
        // Every cell that is not joined to the seat is overseas and in a listed part.
        let mut parts: Vec<Vec<bool>> = Vec::new();
        for d in &s.detached {
            assert!(!d.by_hand);
            parts.push(joined(&grid, &land, grid.sample_node[d.cell as usize] as usize, |a| owner(a) == k as u16));
        }
        for a in (0..grid.n).filter(|&a| land[a] && owner(a) == k as u16 && !home[a]) {
            assert!(!continent[a], "state {k} has an exclave on its own continent");
            assert!(parts.iter().any(|p| p[a]), "state {k} has an unlisted part");
        }
    }
}

/// Lines meet in threes, and the rings of all owners cover exactly the cells they own.
#[test]
fn borders_are_shared_and_close() {
    let r = divided();
    let grid = Grid::new(r.state.res);
    let mut ends = std::collections::BTreeMap::<[u64; 3], usize>::new();
    for b in &r.state_borders.lines {
        assert!(b.left != b.right && b.line.len() >= 2);
        if b.line[0] != b.line[b.line.len() - 1] {
            for p in [b.line[0], b.line[b.line.len() - 1]] {
                *ends.entry(p.to_array().map(f64::to_bits)).or_default() += 1;
            }
        }
    }
    // Two where only the kind of border changes, three at a real junction.
    assert!(ends.values().all(|&n| n == 2 || n == 3), "a line ends in the open");
    assert!(ends.values().any(|&n| n == 3));

    let mut area = vec![0.0; r.states.len()];
    for a in 0..grid.n {
        let o = r.state.data[grid.node_sample[a] as usize];
        if o != NOBODY {
            area[o as usize] += grid.weight[a] as f64 * 4.0 * std::f64::consts::PI;
        }
    }
    for (o, cells) in area.iter().enumerate() {
        // Signed area of thin triangles from the planet's axis point; left side positive.
        let rings = r.state_borders.rings(o as u16);
        assert!(!rings.is_empty());
        let pivot = r.states[o].seat;
        let ring_area: f64 = rings.iter().flat_map(|ring| (0..ring.len()).map(move |k| (ring[k], ring[(k + 1) % ring.len()]))).map(|(p, q)| {
            // Van Oosterom & Strackee 1983: solid angle of a triangle.
            2.0 * pivot.dot(p.cross(q)).atan2(1.0 + pivot.dot(p) + p.dot(q) + q.dot(pivot))
        }).sum();
        // Smoothing rounds corners off, which matters for tiny states only.
        let slack = 0.05 * cells + 6.0 * grid.spacing_rad().powi(2);
        assert!((ring_area - cells).abs() < slack, "state {o}: rings {ring_area:.5}, cells {cells:.5}");
    }
}

/// Two equal capitals on a flat island share it at a border somewhere in the middle. A great
/// river three cells (about 115 km) to one side pulls the border onto itself.
#[test]
fn a_border_settles_on_a_river() {
    let at = |lon: f64| DVec3::new(lon.cos(), lon.sin(), 0.0);
    // Mean longitude of the border, and its mean distance from `line`.
    let border = |river: Option<f64>, line: f64| {
        let mut p = Planet::new(256, |d| if d.x > 0.0 && d.z.abs() < 0.12 && d.y.abs() < 0.25 { 100.0 } else { -3000.0 });
        if let Some(river) = river {
            // Due south, with a gentle bend, in stretches of about 30 km.
            let point = |k: i32| DVec3::new((river + 0.002 * (k as f64 * 0.4).sin()).cos(), (river + 0.002 * (k as f64 * 0.4).sin()).sin(), 0.13 - 0.005 * k as f64).normalize();
            p.rivers = (0..52).map(|k| RiverStretch { from: point(k), to: point(k + 1), discharge_m3s: 20_000.0 }).collect();
        }
        p.towns = vec![p.town(at(-0.15), 100_000, true), p.town(at(0.15), 100_000, true)];
        let r = realms(&p.input(), &RealmParams { lesser_states: 0.0, cultures: Some(1), ..Default::default() }, &Edits::default());
        let lon: Vec<f64> = r.state_borders.lines.iter().filter(|b| b.kind == BorderKind::Land).flat_map(|b| &b.line).map(|p| p.y.atan2(p.x)).collect();
        assert!(!lon.is_empty());
        let mean = |f: &dyn Fn(f64) -> f64| lon.iter().map(|&l| f(l)).sum::<f64>() / lon.len() as f64;
        (mean(&|l| l), mean(&|l| (l - line).abs()))
    };
    let (middle, _) = border(None, 0.0);
    for side in [-0.018, 0.018] {
        let river = middle + side;
        let before = border(None, river).1;
        let after = border(Some(river), river).1;
        assert!(after < 0.004 && after < 0.3 * before, "{after:.4} from the river, {before:.4} without it");
    }
}

#[test]
fn nobody_crosses_a_wide_sea() {
    // Two islands about 4,000 km apart, all the towns on one.
    let mut p = Planet::new(96, |d| if d.distance(DVec3::X) < 0.2 || d.distance(DVec3::new(0.8, 0.6, 0.0)) < 0.2 { 100.0 } else { -3000.0 });
    p.towns = vec![p.town(DVec3::X, 200_000, true)];
    let r = realms(&p.input(), &RealmParams { reach: 10.0, ..Default::default() }, &Edits::default());
    assert_eq!(owner_at(&r.state, DVec3::X), 0);
    assert_eq!(owner_at(&r.state, DVec3::new(0.8, 0.6, 0.0)), NOBODY);
}

/// Paint beats claims, claims beat the generator, on any seed and grid.
#[test]
fn edits_win_and_survive_regeneration() {
    let (p, r) = (Planet::get(), divided());
    // The two largest states; the first gets a piece of the second's heartland.
    let mut by_size: Vec<&State> = r.states.iter().collect();
    by_size.sort_by(|a, b| b.land_km2.total_cmp(&a.land_km2));
    let (a, b) = (by_size[0], by_size[1]);
    let north = DVec3::Z.cross(b.seat).normalize().cross(b.seat) * -1.0;
    let stroke = Shape::Brush { path: vec![b.seat, (b.seat + north * 0.05).normalize()], radius_rad: 0.04 };
    let edits = Edits {
        state_paint: vec![Paint { area: stroke, owner: Some(a.id) }, Paint { area: square(a.seat, 0.05), owner: None }],
        claims: vec![Claim { area: square(b.seat, 0.12), state: b.id }],
        culture_paint: vec![Paint { area: square(a.seat, 0.1), owner: Some(CultureId(b.id.0)) }],
    };
    let coarse = Planet { towns: Vec::new(), ..Planet::continents(48) };
    for (planet, seed) in [(p, 1), (p, 77)] {
        let r = realms(&planet.input(), &RealmParams { seed, ..Default::default() }, &edits);
        let who = |id: StateId| r.states.iter().position(|s| s.id == id).unwrap() as u16;
        assert_eq!(owner_at(&r.state, b.seat), who(a.id), "paint wins over a claim and a seat");
        assert_eq!(owner_at(&r.state, a.seat), NOBODY, "land can be painted free");
        let rest = &r.states[who(b.id) as usize];
        let unedited = realms(&planet.input(), &RealmParams { seed, ..Default::default() }, &Edits::default());
        let before = unedited.states.iter().find(|s| s.id == b.id).unwrap().land_km2;
        assert!(rest.land_km2 > 0.6 * before, "a state that loses its seat keeps the rest: {:.2e} of {before:.2e}, seed {seed}", rest.land_km2);
        let culture = owner_at(&r.culture, a.seat) as usize;
        assert_eq!(r.cultures[culture].id, CultureId(b.id.0), "an edit can found a culture");
    }
    // Another grid: ids name cells of the old one, but shapes still hold, here for free land.
    let free = Edits { state_paint: vec![Paint { area: square(a.seat, 0.08), owner: None }], ..Default::default() };
    let r = realms(&coarse.input(), &RealmParams::default(), &free);
    assert_eq!(owner_at(&r.state, a.seat), NOBODY);
}

/// The tcotg rule, with the generator off: claimed land belongs to the claimant, an overlap to
/// the nearest settlement, and everything else to nobody.
#[test]
fn overlapping_claims_go_to_the_nearest_settlement() {
    let mut p = Planet::new(96, |d| if d.x > 0.5 { 100.0 } else { -3000.0 });
    let at = |y: f64| DVec3::new(1.0, y, 0.0).normalize();
    p.towns = vec![p.town(at(-0.2), 50_000, true), p.town(at(0.2), 50_000, true)];
    let [west, east] = [0, 1].map(|k| StateId(p.towns[k].id));
    let edits = Edits { claims: vec![Claim { area: square(at(-0.1), 0.2), state: west }, Claim { area: square(at(0.1), 0.2), state: east }], ..Default::default() };
    let r = realms(&p.input(), &RealmParams { generated: false, ..Default::default() }, &edits);
    let owner = |y: f64| match owner_at(&r.state, at(y)) {
        NOBODY => None,
        k => Some(r.states[k as usize].id),
    };
    assert_eq!([owner(-0.25), owner(-0.05), owner(0.05), owner(0.25)], [Some(west), Some(west), Some(east), Some(east)]);
    assert_eq!(owner(-0.45), None);
}

#[test]
fn shapes_know_their_inside() {
    let d = DVec3::new(0.3, -0.5, 0.8).normalize();
    let ring = square(d, 0.1);
    let Shape::Polygon(corners) = &ring else { unreachable!() };
    let reversed = Shape::Polygon(corners.iter().rev().copied().collect());
    let east = DVec3::Z.cross(d).normalize();
    for shape in [&ring, &reversed] {
        assert!(shape.contains(d) && shape.contains((d + east * 0.09).normalize()));
        assert!(!shape.contains((d + east * 0.12).normalize()) && !shape.contains(-d));
    }
    let dab = Shape::Brush { path: vec![d], radius_rad: 0.05 };
    assert!(dab.contains((d + east * 0.04).normalize()) && !dab.contains((d + east * 0.06).normalize()));
}
