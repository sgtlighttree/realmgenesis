use rg_geo::DetMath;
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
        let cell_km2 = 4.0 * std::f64::consts::PI * 6371.0f64.powi_det(2) / (6 * res * res) as f64;
        let people = CubeField { res, data: habitability.data.iter().map(|h| h * 6.0 * cell_km2 as f32).collect() };
        let koppen = LatLonGrid::from_fn(90, 45, |lat, _| if lat.abs() > 1.1 { Koppen::Dfc as u8 } else { Koppen::Cfb as u8 });
        Planet { height, people, habitability, koppen, rivers: Vec::new(), towns: Vec::new() }
    }

    /// The town in the cell that holds `d`.
    fn town(&self, d: DVec3, population: u32, capital: bool) -> Town {
        let grid = Grid::new(self.people.res);
        let node = grid.nearest_node(d.normalize());
        Town { id: grid.node_sample[node], dir: grid.dir[node], population, capital, generated: Some(population), gone: false, instead_of: None, first: None }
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
            let (s, c) = (k as f64 * 2.399963).sin_cos_det();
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
            2.0 * pivot.dot(p.cross(q)).atan2_det(1.0 + pivot.dot(p) + p.dot(q) + q.dot(pivot))
        }).sum();
        // Smoothing rounds corners off, which matters for tiny states only.
        let slack = 0.05 * cells + 6.0 * grid.spacing_rad().powi_det(2);
        assert!((ring_area - cells).abs() < slack, "state {o}: rings {ring_area:.5}, cells {cells:.5}");
    }
}

/// Two equal capitals on a flat island share it at a border somewhere in the middle. A great
/// river three cells (about 115 km) to one side pulls the border onto itself.
#[test]
fn a_border_settles_on_a_river() {
    let at = |lon: f64| DVec3::new(lon.cos_det(), lon.sin_det(), 0.0);
    // Mean longitude of the border, and its mean distance from `line`.
    let border = |river: Option<f64>, line: f64| {
        let mut p = Planet::new(256, |d| if d.x > 0.0 && d.z.abs() < 0.12 && d.y.abs() < 0.25 { 100.0 } else { -3000.0 });
        if let Some(river) = river {
            // Due south, with a gentle bend, in stretches of about 30 km.
            let point = |k: i32| DVec3::new((river + 0.002 * (k as f64 * 0.4).sin_det()).cos_det(), (river + 0.002 * (k as f64 * 0.4).sin_det()).sin_det(), 0.13 - 0.005 * k as f64).normalize();
            p.rivers = (0..52).map(|k| RiverStretch { from: point(k), to: point(k + 1), discharge_m3s: 20_000.0 }).collect();
        }
        p.towns = vec![p.town(at(-0.15), 100_000, true), p.town(at(0.15), 100_000, true)];
        let r = realms(&p.input(), &RealmParams { lesser_states: 0.0, cultures: Some(1), ..Default::default() }, &Edits::default());
        let lon: Vec<f64> = r.state_borders.lines.iter().filter(|b| b.kind == BorderKind::Land).flat_map(|b| &b.line).map(|p| p.y.atan2_det(p.x)).collect();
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
        state_paint: vec![Paint { area: stroke, to: To::Owner(a.id) }, Paint { area: square(a.seat, 0.05), to: To::Nobody }],
        claims: vec![Claim { area: square(b.seat, 0.12), state: b.id }],
        culture_paint: vec![Paint { area: square(a.seat, 0.1), to: To::Owner(CultureId(b.id.0)) }],
        ..Default::default()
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
    let free = Edits { state_paint: vec![Paint { area: square(a.seat, 0.08), to: To::Nobody }], ..Default::default() };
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

/// Taking a seat away, or a state, or founding one, changes the neighbourhood only.
#[test]
fn edits_of_states_stay_local() {
    let (p, before) = (Planet::get(), divided());
    let ids = |r: &Realms| r.states.iter().map(|s| s.id).collect::<std::collections::BTreeSet<_>>();
    let run = |towns: &[Town], edits: &Edits| realms(&RealmsInput { towns, ..p.input() }, &RealmParams::default(), edits);
    // How much land has another owner, and how far from `d` the furthest of it is.
    let changed = |r: &Realms, d: DVec3| {
        let id = |r: &Realms, k: usize| r.states.get(r.state.data[k] as usize).map(|s| s.id);
        let cells: Vec<f64> = before.state.iter_samples().filter(|s| id(before, s.0) != id(r, s.0)).map(|s| s.4.angle_between(d)).collect();
        (cells.len(), cells.into_iter().fold(0.0, f64::max))
    };
    let lesser = before.states.iter().find(|s| !s.great).unwrap();
    let great = before.states.iter().find(|s| s.great).unwrap();
    for lost in [lesser, great] {
        let mut towns = p.towns.clone();
        towns.iter_mut().find(|t| t.id == lost.id.0).unwrap().gone = true;
        let gone = run(&towns, &Edits::default());
        let dissolved = run(&p.towns, &Edits { dissolved: vec![lost.id], ..Default::default() });
        for r in [&gone, &dissolved] {
            let mut rest = ids(before);
            rest.remove(&lost.id);
            assert!(ids(r).is_subset(&ids(before)) && rest.difference(&ids(r)).count() <= 1, "no new state appears");
            let (n, far) = changed(r, lost.seat);
            assert!(n > 0 && far < 1.0, "{n} cells, up to {far:.2} rad away");
        }
    }
    // The other way round: a town that wasn't a seat, and one put there by hand.
    let plain = *p.towns.iter().find(|t| !ids(before).contains(&StateId(t.id))).unwrap();
    let mut towns = p.towns.clone();
    towns.iter_mut().find(|t| t.id == plain.id).unwrap().generated = None;
    for towns in [&p.towns, &towns] {
        let r = run(towns, &Edits { founded: vec![StateId(plain.id)], ..Default::default() });
        let new = r.states.iter().find(|s| s.id.0 == plain.id).unwrap();
        assert!(new.land_km2 > 0.0 && new.seat == plain.dir);
        assert!(changed(&r, plain.dir).1 < 1.0);
    }
    // A moved seat takes its state along.
    for seat in [lesser, great] {
        let mut towns = p.towns.clone();
        let k = towns.iter().position(|t| t.id == seat.id.0).unwrap();
        let to = Planet::town(p, (seat.seat + DVec3::Z.cross(seat.seat) * 0.05).normalize(), towns[k].population, towns[k].capital);
        towns[k].gone = true;
        towns.push(Town { generated: None, instead_of: Some(seat.id.0), ..to });
        let r = run(&towns, &Edits::default());
        let new = r.states.iter().find(|s| s.id.0 == to.id).unwrap();
        assert!(new.great == seat.great && r.states.iter().all(|s| s.id != seat.id));
        assert!(changed(&r, seat.seat).1 < 1.0);
    }
}

#[test]
fn paint_can_be_rubbed_out() {
    let (p, r) = (Planet::get(), divided());
    let seat = r.states[0].seat;
    let paint = |radius: f64, to| Paint { area: Shape::Brush { path: vec![seat], radius_rad: radius }, to };
    let edits = Edits { state_paint: vec![paint(0.1, To::Nobody), paint(0.2, To::Generated)], ..Default::default() };
    assert!(realms(&p.input(), &RealmParams::default(), &edits).state == r.state);
}

/// Every cell of a state is in one of its provinces, each province is in one piece with its seat
/// or made of whole parts of the state, and their lines are the state's own where both run.
#[test]
fn provinces_cover_their_state() {
    let (p, r) = (Planet::get(), divided());
    let grid = Grid::new(p.people.res);
    let land: Vec<bool> = ground::Ground::new(&p.input(), &grid, 1).cells.iter().map(|c| c.is_land).collect();
    let at = |f: &CubeField<u16>, a: usize| f.data[grid.node_sample[a] as usize];
    for a in 0..grid.n {
        let state = r.provinces.get(at(&r.province, a) as usize).map_or(NOBODY, |p| p.state);
        assert_eq!(state, at(&r.state, a), "on land and along the coast");
    }
    for (k, s) in r.states.iter().enumerate() {
        let mine: Vec<&Province> = r.provinces.iter().filter(|p| p.state == k as u16).collect();
        assert!(mine[0].id.0 == s.id.0 && mine[0].kind == ProvinceKind::Crownland);
        let (land, people) = mine.iter().fold((0.0, 0.0), |(l, n), p| (l + p.land_km2, n + p.people));
        assert!((land / s.land_km2 - 1.0).abs() < 1e-9 && (people / s.people - 1.0).abs() < 1e-9);
    }
    let mut ids: Vec<ProvinceId> = r.provinces.iter().map(|p| p.id).collect();
    ids.sort_unstable();
    ids.dedup();
    assert!(ids.len() == r.provinces.len() && ids.len() > r.states.len(), "{} provinces, {} states", ids.len(), r.states.len());
    for (k, q) in r.provinces.iter().enumerate() {
        let seat = grid.sample_node[q.id.0 as usize] as usize;
        assert_eq!(at(&r.province, seat), k as u16, "a province holds its seat");
        let home = joined(&grid, &land, seat, |a| at(&r.province, a) == k as u16);
        let of_state = joined(&grid, &land, seat, |a| at(&r.state, a) == q.state);
        let strays = (0..grid.n).filter(|&a| land[a] && at(&r.province, a) == k as u16 && !home[a]);
        assert!(strays.into_iter().all(|a| !of_state[a]), "province {k} has an exclave that land joins to it");
    }
    let bits = |d: &DVec3| d.to_array().map(f64::to_bits);
    let state_points: std::collections::BTreeSet<_> = r.state_borders.lines.iter().flat_map(|b| &b.line).map(bits).collect();
    let state_of = |o: u16| r.provinces.get(o as usize).map_or(NOBODY, |p| p.state);
    let (mut on, mut off) = (0, 0);
    for b in r.province_borders.lines.iter().filter(|b| state_of(b.left) != state_of(b.right)) {
        for q in &b.line {
            if state_points.contains(&bits(q)) { on += 1 } else { off += 1 }
        }
    }
    // Where a line folds back, each may leave out other points.
    assert!(off * 200 < on, "{off} of {on} points beside the state border");
}

/// Paint moves land inside a state, founds a province around a town and ends one.
/// Provinces have a body: none is just a strip along a river between two others, and the land right
/// around a seat is its own.
#[test]
fn provinces_are_no_ribbons() {
    let (p, r) = (Planet::get(), divided());
    let grid = Grid::new(p.people.res);
    let land: Vec<bool> = ground::Ground::new(&p.input(), &grid, 1).cells.iter().map(|c| c.is_land).collect();
    let at = |f: &CubeField<u16>, a: usize| f.data[grid.node_sample[a] as usize];
    let near = |a: usize| grid.neighbors(a).iter().map(|&b| b as usize);
    let inner = |a: usize| near(a).all(|b| !land[b] || at(&r.state, b) != at(&r.state, a) || at(&r.province, b) == at(&r.province, a));
    let mut ribbons = 0;
    for (k, q) in r.provinces.iter().enumerate().filter(|q| q.1.kind != ProvinceKind::Crownland) {
        let mine: Vec<usize> = (0..grid.n).filter(|&a| land[a] && at(&r.province, a) == k as u16).collect();
        let body = mine.iter().filter(|&&a| inner(a) || near(a).any(|b| land[b] && at(&r.province, b) == k as u16 && inner(b))).count();
        ribbons += usize::from(body * 2 < mine.len());
        let seat = grid.sample_node[q.id.0 as usize] as usize;
        let other_seat = |a: usize| r.provinces.iter().any(|o| o.id != q.id && near(a).any(|b| b == grid.sample_node[o.id.0 as usize] as usize) || grid.sample_node[o.id.0 as usize] as usize == a && o.id != q.id);
        let lost = near(seat).filter(|&a| land[a] && at(&r.state, a) == q.state && at(&r.province, a) != k as u16 && !other_seat(a)).count();
        assert_eq!(lost, 0, "province {k} doesn't hold the land around its seat");
    }
    assert!(ribbons * 50 <= r.provinces.len(), "{ribbons} of {} are strips", r.provinces.len());
}

#[test]
fn provinces_can_be_painted() {
    let (p, before) = (Planet::get(), divided());
    let big = before.states.iter().max_by(|a, b| a.land_km2.total_cmp(&b.land_km2)).unwrap();
    let k = before.states.iter().position(|s| s.id == big.id).unwrap() as u16;
    let mine: Vec<&Province> = before.provinces.iter().filter(|q| q.state == k).collect();
    let (first, other) = (mine[0], mine[1]);
    let run = |paint: Vec<(DVec3, To<ProvinceId>)>| {
        let province_paint = paint.into_iter().map(|(d, to)| Paint { area: Shape::Brush { path: vec![d], radius_rad: 0.02 }, to }).collect();
        realms(&p.input(), &RealmParams::default(), &Edits { province_paint, ..Default::default() })
    };
    let holder = |r: &Realms, d: DVec3| r.provinces.get(owner_at(&r.province, d) as usize).map(|p| p.id);
    let there = |r: &Realms, id: ProvinceId| r.provinces.iter().any(|q| q.id == id);
    // Over the seat of another: that one is gone. No state changes.
    let r = run(vec![(other.seat, To::Owner(first.id))]);
    assert!(holder(&r, other.seat) == Some(first.id) && !there(&r, other.id) && r.state == before.state);
    let r = run(vec![(other.seat, To::Nobody)]);
    assert!(!there(&r, other.id) && holder(&r, other.seat).is_some());
    // The state's own seat can lie in a province of another town.
    let r = run(vec![(first.seat, To::Owner(other.id))]);
    assert!(holder(&r, first.seat) == Some(other.id) && !there(&r, first.id));
    // A town that rules nothing yet.
    let plain = p.towns.iter().find(|t| owner_at(&before.state, t.dir) == k && !there(before, ProvinceId(t.id))).unwrap();
    let r = run(vec![(plain.dir, To::Owner(ProvinceId(plain.id)))]);
    assert_eq!(holder(&r, plain.dir), Some(ProvinceId(plain.id)));
    // Most of a province is painted over to its neighbour, all but the land around its seat: what
    // is left is narrow, and still a province.
    let victim = before.provinces.iter().filter(|q| q.state == k && q.id != first.id).max_by(|a, b| a.land_km2.total_cmp(&b.land_km2)).unwrap();
    let grid = Grid::new(p.people.res);
    let v = before.provinces.iter().position(|q| q.id == victim.id).unwrap() as u16;
    let held = |a: usize| before.province.data[grid.node_sample[a] as usize] == v;
    let rest: Vec<(DVec3, To<ProvinceId>)> = (0..grid.n).filter(|&a| held(a) && grid.dir[a].angle_between(victim.seat) > 0.03).map(|a| (grid.dir[a], To::Owner(first.id))).collect();
    assert!(!rest.is_empty());
    let r = run(rest);
    assert!(there(&r, victim.id));
    let ids = |r: &Realms| r.provinces.iter().map(|q| q.id).collect::<Vec<_>>();
    assert_eq!(ids(&r), ids(before), "no province goes because of paint beside its seat");
    // Nobody paints in another state.
    let foreign = before.states.iter().find(|s| s.id != big.id).unwrap();
    assert!(run(vec![(foreign.seat, To::Owner(first.id))]).province == before.province);
}
