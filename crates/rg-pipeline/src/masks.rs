//! What covers the ground, as masks for artists and game engines (`docs/design/games-and-3d.md`).
//!
//! Two kinds:
//! - **Covers** ([`Cover`]): forest, grass, desert, tundra, rock, snow, beach and the bed under water.
//!   In every point their shares add up to exactly 255, as engines want for painting a landscape.
//! - **Measures** ([`Measure`]): wetness, flow, river plain, slope, curvature, rivers, lakes and sea.
//!   Each stands for itself.
//!
//! Everything comes from the world: the climate of each place, corrected for its height, the shape
//! of the ground, and where the water runs. A little noise breaks up the edges.

use crate::close_up::CloseUp;
use crate::export_raster::Ground;
use crate::layers::{self, ClimateSample};
use crate::palette::Rgb;
use crate::river_lines::{land_spans, Courses};
use crate::World;
use glam::DVec3;
use rg_geo::{CubeFace, CubeField, DetMath, Window};
use rg_noise::{gradient3, roughness, salt};
use rg_tectonics::util::{par_map, smoothstep};
use rg_terrain::TerrainSampler;

/// What the ground is covered with. The first four fit into one RGBA picture, the others into a
/// second one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cover {
    Forest,
    Grass,
    Desert,
    Tundra,
    Rock,
    Snow,
    Beach,
    /// The ground under seas and lakes.
    Bed,
}

impl Cover {
    pub const ALL: [Cover; 8] = [Cover::Forest, Cover::Grass, Cover::Desert, Cover::Tundra, Cover::Rock, Cover::Snow, Cover::Beach, Cover::Bed];

    /// Its name in files.
    pub fn word(self) -> &'static str {
        match self {
            Cover::Forest => "forest",
            Cover::Grass => "grass",
            Cover::Desert => "desert",
            Cover::Tundra => "tundra",
            Cover::Rock => "rock",
            Cover::Snow => "snow",
            Cover::Beach => "beach",
            Cover::Bed => "bed",
        }
    }

    pub fn meaning(self) -> &'static str {
        match self {
            Cover::Forest => "trees",
            Cover::Grass => "grass, steppe and fields",
            Cover::Desert => "dry, bare earth and sand",
            Cover::Tundra => "too cold for trees: moss, low shrubs, stones",
            Cover::Rock => "bare rock on steep and high ground",
            Cover::Snow => "snow and ice that last all year",
            Cover::Beach => "sand on flat shores, a little under water too",
            Cover::Bed => "ground under seas and lakes",
        }
    }

    /// A plain colour for it, to tell the layers apart in an engine before they have textures.
    pub fn colour(self) -> Rgb {
        match self {
            Cover::Forest => [52, 84, 42],
            Cover::Grass => [118, 134, 72],
            Cover::Desert => [200, 170, 122],
            Cover::Tundra => [134, 126, 98],
            Cover::Rock => [112, 106, 100],
            Cover::Snow => [236, 240, 245],
            Cover::Beach => [214, 198, 158],
            Cover::Bed => [92, 100, 92],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    Wetness,
    Flow,
    Plain,
    Slope,
    Curvature,
    Rivers,
    Lakes,
    Sea,
}

impl Measure {
    pub const ALL: [Measure; 8] = [Measure::Wetness, Measure::Flow, Measure::Plain, Measure::Slope, Measure::Curvature, Measure::Rivers, Measure::Lakes, Measure::Sea];

    pub fn word(self) -> &'static str {
        match self {
            Measure::Wetness => "wetness",
            Measure::Flow => "flow",
            Measure::Plain => "plain",
            Measure::Slope => "slope",
            Measure::Curvature => "curvature",
            Measure::Rivers => "rivers",
            Measure::Lakes => "lakes",
            Measure::Sea => "sea",
        }
    }

    pub fn meaning(self) -> &'static str {
        match self {
            Measure::Wetness => "how damp the ground is: low ground near water in rainy country; 255 in water",
            Measure::Flow => "how much water runs there, from a trickle to the largest river (each step of 20 is about twice as much)",
            Measure::Plain => "flat ground beside rivers, where they leave mud and sand",
            Measure::Slope => "degrees = gray * 90 / 255",
            Measure::Curvature => "128 is even ground, lighter are ridges and edges, darker are hollows and valleys",
            Measure::Rivers => "part of the point that is river, at least one point wide",
            Measure::Lakes => "255 = lake",
            Measure::Sea => "255 = sea",
        }
    }
}

/// Rows of points over a piece of the planet, the first in the top left corner.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Place {
    /// A flat square, north up.
    Square(Window),
    /// One face of the cube around the planet, seen from outside. The points at its edges are
    /// exactly those of the next faces.
    Face { face: CubeFace, points: usize, radius_m: f64 },
}

impl Place {
    pub fn points(&self) -> usize {
        match self {
            Place::Square(w) => w.n,
            Place::Face { points, .. } => *points,
        }
    }

    pub fn radius_m(&self) -> f64 {
        match self {
            Place::Square(w) => w.radius_m,
            Place::Face { radius_m, .. } => *radius_m,
        }
    }

    /// Distance between neighbouring points, m. On a cube's face: the mean.
    pub fn cell_m(&self) -> f64 {
        match self {
            Place::Square(w) => w.cell_m(),
            Place::Face { points, radius_m, .. } => std::f64::consts::FRAC_PI_2 * radius_m / (points - 1) as f64,
        }
    }

    /// Direction of the point in column `x`, row `y`, also a little outside.
    pub fn dir(&self, x: f64, y: f64) -> DVec3 {
        match self {
            Place::Square(w) => w.dir(x, y),
            Place::Face { face, points, .. } => {
                let last = (points - 1) as f64;
                // Written so that the two edges are exactly -1 and 1, and points on both sides of the
                // middle each other's mirror image: then two faces have the very same points on
                // the edge between them. (The tangent of a quarter of pi isn't exactly 1.)
                let at = |k: f64| if k.abs() == last { k / last } else { (k / last * std::f64::consts::FRAC_PI_4).tan_det() };
                let (n, right, up) = face.frame();
                (n + right * at(2.0 * x - last) + up * at(last - 2.0 * y)).normalize()
            }
        }
    }

    /// The inverse of [`Place::dir`], also outside. None far away.
    pub fn find(&self, dir: DVec3) -> Option<(f64, f64)> {
        match self {
            Place::Square(w) => w.place(dir),
            Place::Face { face, points, .. } => {
                let (n, right, up) = face.frame();
                let ahead = dir.dot(n);
                let last = (points - 1) as f64;
                let at = |axis: DVec3| (dir.dot(axis) / ahead).atan_det() / std::f64::consts::FRAC_PI_4;
                (ahead > 0.4).then(|| ((at(right) + 1.0) * 0.5 * last, (1.0 - at(up)) * 0.5 * last))
            }
        }
    }
}

/// What a source knows about one point.
#[derive(Clone, Copy, Debug, Default)]
struct Stand {
    /// The ground, beds of lakes and seas included, m.
    ground_m: f32,
    /// The same with lakes filled. Above 0 on land.
    top_m: f32,
    lake: bool,
    /// Height above the river, lake or sea that the water from here comes to first, m.
    above_water_m: f32,
    /// Water that runs off the slope there, 0 to 1. Rivers come on top of it as lines.
    trickle: f32,
}

/// A river as a line: places, half its width (m) and its size (0 to 1).
struct Stream {
    points: Vec<DVec3>,
    half_m: Vec<f64>,
    size: f64,
}

/// A piece of ground with all that is known about it. Everything is `points × points`, row by row.
pub struct Piece {
    pub place: Place,
    /// Distance between the world's own points there, m. Anything finer is only drawn smoothly.
    pub own_cell_m: f64,
    /// Heights of the ground, beds of lakes and seas included, m.
    pub ground_m: Vec<f32>,
    /// The same with lakes filled to their level.
    pub top_m: Vec<f32>,
    pub lake: Vec<bool>,
    /// How far the ground rises per metre to the right and per metre up in the picture.
    pub slope: Vec<[f32; 2]>,
    /// Shares of each [`Cover`], together 255.
    pub cover: Vec<[u8; 8]>,
    /// Each [`Measure`].
    pub measure: Vec<[u8; 8]>,
    /// The colour of the ground, sRGB.
    pub colour: Vec<Rgb>,
}

/// Rivers with this much land (km²) have the full strength in [`Measure::Flow`].
const LARGEST_KM2: f64 = 1.0e6;

/// 0 to 1 for the land above a place, on a logarithmic scale from `least_km2` to [`LARGEST_KM2`].
fn size_of(area_km2: f64, least_km2: f64) -> f64 {
    ((area_km2 / least_km2).max(1.0).ln_det() / (LARGEST_KM2 / least_km2).ln_det()).clamp(0.0, 1.0)
}

impl Piece {
    /// A close-up with `points` along each side. Between the close-up's own points (it has
    /// [`crate::close_up::SAMPLES`]) the ground runs on smoothly, with small bumps added:
    /// `bumps` is their strength, 1 is natural, 0 none. `on` gets the finished share (0 to 1);
    /// returning false stops it, and there is no piece.
    pub fn of_close_up(world: &World, c: &CloseUp, points: usize, bumps: f64, on: &dyn Fn(f64) -> bool) -> Option<Piece> {
        let w = c.window;
        let window = Window { n: points, ..w };
        let source = CloseSource::new(c, salt(world.params.tectonics.seed, STREAM_BUMPS), bumps, window.cell_m());
        let least_km2 = (w.cell_m() * 1e-3).powi_det(2);
        let streams: Vec<Stream> = c
            .rivers()
            .iter()
            .flat_map(|line| {
                // The first and last point are guides. Rivers grow on their way: in pieces.
                let line = &line[1..line.len() - 1];
                line.chunks(12).enumerate().map(move |(k, part)| {
                    let end = (12 * k + part.len() + 1).min(line.len());
                    let part = &line[12 * k..end];
                    Stream { points: part.iter().map(|p| p.dir).collect(), half_m: part.iter().map(|p| 0.5 * p.width_m as f64).collect(), size: size_of(part[0].area_km2 as f64, least_km2) }
                })
            })
            .collect();
        let k = w.cell_m() / window.cell_m();
        let at = move |x: f64, y: f64| (x / k, y / k);
        Piece::new(world, Place::Square(window), w.cell_m(), &|x, y, d| { let (x, y) = at(x, y); source.stand(x, y, d) }, &streams, on)
    }

    /// Any place on the planet as the whole planet has it, without its close-ups. `on`: as in
    /// [`Piece::of_close_up`].
    pub fn of_planet(world: &World, planet: &PlanetSource, place: Place, on: &dyn Fn(f64) -> bool) -> Option<Piece> {
        Piece::new(world, place, planet.cell_m, &|_, _, d| planet.stand(d), &planet.streams, on)
    }

    fn new(world: &World, place: Place, own_cell_m: f64, stand: &(impl Fn(f64, f64, DVec3) -> Stand + Sync), streams: &[Stream], on: &dyn Fn(f64) -> bool) -> Option<Piece> {
        let n = place.points();
        let cell_m = place.cell_m();
        // Shapes are judged over the distance between the world's own points, or nothing between
        // them would count as a ridge. With points around the picture for its edges.
        let step = ((own_cell_m / cell_m).round() as usize).clamp(1, 16);
        let wide = n + 2 * step;
        let stands: Vec<Stand> = in_bands(wide * wide, &|share| on(0.4 * share), |i| {
            let (x, y) = ((i % wide) as f64 - step as f64, (i / wide) as f64 - step as f64);
            stand(x, y, place.dir(x, y))
        })?;
        let of = |x: usize, y: usize| &stands[(y + step) * wide + x + step];
        // Heights around a point, `s` points away: left, right, above, below.
        let around = |x: usize, y: usize, s: usize| {
            let at = |dx: usize, dy: usize| {
                let v = &stands[(y + dy) * wide + x + dx];
                // At sea and in lakes the slope is that of the bed.
                if stands[(y + step) * wide + x + step].lake { v.ground_m } else { v.top_m }
            };
            [at(step - s, step), at(step + s, step), at(step, step - s), at(step, step + s)].map(f64::from)
        };
        // On a cube's face the points lie closer together at its corners.
        let spacing = |x: usize, y: usize| match place {
            Place::Square(_) => [cell_m; 2],
            Place::Face { .. } => {
                let (x, y) = (x as f64, y as f64);
                [place.dir(x + 0.5, y).distance(place.dir(x - 0.5, y)), place.dir(x, y + 0.5).distance(place.dir(x, y - 0.5))].map(|d| d * place.radius_m())
            }
        };
        let slope: Vec<[f32; 2]> = par_map(n * n, |i| {
            let (x, y) = (i % n, i / n);
            let [l, r, t, b] = around(x, y, 1);
            let [dx, dy] = spacing(x, y);
            [((r - l) / (2.0 * dx)) as f32, ((t - b) / (2.0 * dy)) as f32]
        });
        let (river, flow) = draw(&place, streams, own_cell_m);
        let seed = world.params.tectonics.seed;
        let (patches, fine) = (salt(seed, STREAM_PATCHES), salt(seed, STREAM_PATCHES + 1));
        let turns = place.radius_m() / (own_cell_m * 28.0);
        let looks: Vec<(CoverBytes, CoverBytes, Rgb)> = in_bands(n * n, &|share| on(0.4 + 0.6 * share), |i| {
            let (x, y) = (i % n, i / n);
            let s = of(x, y);
            let d = place.dir(x as f64, y as f64);
            let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
            let sea = s.top_m <= 0.0;
            let [l, r, t, b] = around(x, y, step);
            let [dx, dy] = spacing(x, y).map(|m| m * 2.0 * step as f64);
            let (across, up) = ((r - l) / dx, (t - b) / dy);
            let bend = (0.25 * (l + r + t + b) - if s.lake { s.ground_m } else { s.top_m } as f64) / (step as f64 * cell_m);
            let steep = across.hypot_det(up);
            // Which way it faces, for the sun: 1 towards the pole.
            let north = match place {
                Place::Square(_) => up,
                Place::Face { .. } => {
                    let toward = place.dir(x as f64, y as f64 - 1.0) - place.dir(x as f64, y as f64 + 1.0);
                    let aside = place.dir(x as f64 + 1.0, y as f64) - place.dir(x as f64 - 1.0, y as f64);
                    (up * toward.z + across * aside.z) / toward.length().max(1e-12)
                }
            };
            let shady = -north * lat.signum() / (0.15 + steep);
            let climate = ClimateSample::at(world, lat, lon, s.top_m);
            let point = Point {
                stand: *s,
                sea,
                steep,
                shady,
                own_cell_m,
                river: river[i] as f64 / 255.0,
                patch: roughness(d * turns, 5, 0.62, patches),
                speck: gradient3(d * turns * 9.0, fine),
                glade: roughness(d * turns * 1.1, 6, 0.68, patches.wrapping_add(16)),
                ridge: smoothstep(0.05, 0.35, -bend * bend_scale(own_cell_m)),
            };
            let weather = Weather::of(&climate, lat);
            let (shares, wet, plain) = covers(&climate, &weather, &point);
            let shares = bytes_of(shares);
            let slope_deg = (slope[i][0].hypot_det(slope[i][1]) as f64).atan_det().to_degrees();
            let byte = |v: f64| (255.0 * v.clamp(0.0, 1.0)).round() as u8;
            let water = sea || s.lake;
            let flows = if water { 0.0 } else { (flow[i] as f64 / 255.0).max(s.trickle as f64) };
            let rivers = if water { 0 } else { river[i] };
            let measure = [byte(wet), byte(flows), byte(plain), byte(slope_deg / 90.0), byte(0.5 - bend * bend_scale(own_cell_m)), rivers, byte(s.lake as u8 as f64), byte(sea as u8 as f64)];
            let colour = paint(world, &climate, &weather, &shares, &point, (lat, lon));
            (shares, measure, colour)
        })?;
        Some(Piece {
            place,
            own_cell_m,
            ground_m: (0..n * n).map(|i| of(i % n, i / n).ground_m).collect(),
            top_m: (0..n * n).map(|i| of(i % n, i / n).top_m).collect(),
            lake: (0..n * n).map(|i| of(i % n, i / n).lake).collect(),
            slope,
            cover: looks.iter().map(|l| l.0).collect(),
            measure: looks.iter().map(|l| l.1).collect(),
            colour: looks.iter().map(|l| l.2).collect(),
        })
    }

    /// One cover as a picture.
    pub fn cover_of(&self, c: Cover) -> Vec<u8> {
        self.cover.iter().map(|v| v[c as usize]).collect()
    }

    pub fn measure_of(&self, m: Measure) -> Vec<u8> {
        self.measure.iter().map(|v| v[m as usize]).collect()
    }

    /// The normals for lighting, as pictures have them: red to the right, green up, blue out of the
    /// ground. `steeper`: 1 for true slopes. The sea is even.
    pub fn normal(&self, i: usize, steeper: f64) -> Rgb {
        let [x, y] = if self.top_m[i] <= 0.0 || self.lake[i] { [0.0; 2] } else { self.slope[i].map(|s| s as f64 * steeper) };
        let long = (1.0 + x * x + y * y).sqrt();
        [-x / long, -y / long, 1.0 / long].map(|v| (127.5 + 127.5 * v).round() as u8)
    }
}

/// [`par_map`] in 32 parts, with a report after each. None if stopped.
fn in_bands<T: Send + Default + Clone>(count: usize, on: &dyn Fn(f64) -> bool, f: impl Fn(usize) -> T + Sync) -> Option<Vec<T>> {
    let mut out = Vec::with_capacity(count);
    for part in 0..32 {
        let (from, to) = (count * part / 32, count * (part + 1) / 32);
        out.extend(par_map(to - from, |k| f(from + k)));
        if !on((part + 1) as f64 / 32.0) {
            return None;
        }
    }
    Some(out)
}

type CoverBytes = [u8; 8];

const STREAM_BUMPS: u32 = 0x6A_0001;
const STREAM_PATCHES: u32 = 0x6A_0010;

/// Slopes and bends are gentler the further apart the points are that they're measured between:
/// this share of what they are between points 150 m apart. (On real land about the power -0.3 to
/// -0.5 of the distance; ours is set by eye.)
fn gentler(cell_m: f64) -> f64 {
    (cell_m / 150.0).max(0.2).powf_det(-0.42)
}

fn bend_scale(cell_m: f64) -> f64 {
    3.2 / gentler(cell_m)
}

/// What the covers are decided from, beside the climate.
struct Point {
    stand: Stand,
    sea: bool,
    steep: f64,
    /// 1 on slopes away from the sun, -1 towards it.
    shady: f64,
    own_cell_m: f64,
    river: f64,
    /// Noise that breaks up edges: patches, and specks on them. -1 to 1.
    patch: f64,
    speck: f64,
    /// The same for clearings in woods.
    glade: f64,
    /// 0 to 1 on ridges and the edges of slopes.
    ridge: f64,
}

/// The climate in a few numbers, as `layers::satellite` judges it.
struct Weather {
    mean_c: f64,
    warmest_c: f64,
    coldest_c: f64,
    /// Rain against what plants need: under 0.5 is desert, under 1 steppe (Köppen's limits).
    moist: f64,
    /// Share of the year with less rain than plants use.
    drought: f64,
}

impl Weather {
    fn of(s: &ClimateSample, lat: f64) -> Self {
        let t = s.t.map(f64::from);
        let p = s.p.map(f64::from);
        let mean_c = t.iter().sum::<f64>() / 12.0;
        let year: f64 = p.iter().sum();
        let summer: f64 = (0..12).filter(|m| (3..=8).contains(m) == (lat >= 0.0)).map(|m| p[m]).sum();
        let need = (10.0 * (2.0 * mean_c + 28.0 * summer / year.max(1.0))).max(80.0);
        Self {
            mean_c,
            warmest_c: t.iter().copied().fold(f64::MIN, f64::max),
            coldest_c: t.iter().copied().fold(f64::MAX, f64::min),
            moist: year / need,
            drought: (0..12).map(|m| ((2.0 * t[m] - p[m]) / (t[m].max(5.0) + 10.0)).clamp(0.0, 1.0)).sum::<f64>() / 12.0,
        }
    }
}

/// The share of each cover, how wet the ground is, and how much of a river plain.
fn covers(climate: &ClimateSample, w: &Weather, p: &Point) -> ([f64; 8], f64, f64) {
    let easy = gentler(p.own_cell_m);
    let steep = p.steep / easy;
    // Low ground beside water. Between far-off points it is higher above it.
    let reach_m = 9.0 * (p.own_cell_m / 150.0).max(0.2).powf_det(0.4);
    let above = p.stand.above_water_m as f64;
    let low = (-above / reach_m).exp_det();
    let level = 1.0 - smoothstep(0.03, 0.16, steep);
    let water = p.sea || p.stand.lake;
    let plain = if water { 0.0 } else { smoothstep(0.40, 0.85, low * level) };
    let rainy = smoothstep(0.2, 1.6, w.moist);
    let wet = if water { 1.0 } else { ((0.12 + 0.88 * low) * (0.35 + 0.65 * level) * (0.35 + 0.65 * rainy) + 0.35 * p.stand.trickle as f64 * rainy).max(p.river) };

    // Sand on flat shores, some of it under water. How far the water's edge is, by height and slope.
    let edge_m = if p.stand.lake { (p.stand.top_m - p.stand.ground_m) as f64 } else { p.stand.top_m.abs() as f64 };
    let far = edge_m / (p.steep.max(0.004) * p.own_cell_m);
    let by_water = above < 12.0 || water;
    let wide = 0.9 + 1.1 * p.patch;
    let beach = if by_water { (1.0 - smoothstep(wide, wide + 0.9, far)) * (1.0 - smoothstep(0.10, 0.30, steep)) } else { 0.0 };
    let beach = if p.stand.lake { 0.5 * beach } else { beach };
    // Never far up the land or down in the sea. Points many km apart can't show a beach at all.
    let beach = beach * (1.0 - smoothstep(5.0, 15.0, edge_m)) * (1.0 - smoothstep(1500.0, 6000.0, p.own_cell_m));
    if water {
        return ([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.8 * beach, 1.0 - 0.8 * beach], wet, plain);
    }

    // Snow as on the satellite layer, but it slides off steep slopes and lasts longer in the shade.
    let shift = 0.5 * climate.ice_fine as f64 + 1.2 * p.shady - 1.0 * p.patch;
    let snow = ((-(w.mean_c - shift) - 4.0) / 10.0).clamp(0.0, 0.85).max(((-(w.warmest_c - shift) + 1.5) / 4.0).clamp(0.0, 1.0));
    // Above the last trees slopes and ridges are bare sooner than where roots hold the soil.
    let alpine = 1.0 - smoothstep(6.0, 10.5, w.warmest_c + 1.5 * p.patch);
    let uneven = steep + 0.16 * p.ridge + 0.10 * p.patch + 0.05 * p.speck;
    let cliff = smoothstep(0.50, 0.88, uneven + 0.16 * alpine);
    let snow = snow * (1.0 - 0.75 * cliff);
    // Where even moss has hardly a summer, only stones are left on all but level ground.
    let high = smoothstep(7.0, 2.5, w.warmest_c + 1.5 * p.patch) * 0.85;
    let rock = cliff.max(high * smoothstep(0.08, 0.36, uneven));

    // Plants. Valleys and shady slopes hold more water than the rain alone says.
    let moist = w.moist + 0.9 * low * level * smoothstep(0.12, 0.8, w.moist) + 0.18 * p.shady * smoothstep(0.02, 0.2, steep) + 0.22 * p.patch;
    let tundra = 1.0 - smoothstep(8.0, 12.0, w.warmest_c + 1.6 * p.patch + 0.6 * p.speck);
    let desert = 1.0 - smoothstep(0.38, 0.85, moist + 0.06 * p.speck);
    let season = smoothstep(0.12, 0.45, w.drought);
    let trees = smoothstep(0.75, 1.5, moist) * (1.0 - 0.55 * season * (1.0 - 0.8 * low)) * (1.0 - 0.35 * plain) * (1.0 - 0.6 * smoothstep(0.35, 0.8, steep));
    // Woods and clearings rather than a haze of trees everywhere.
    let forest = smoothstep(0.34, 0.66, 0.84 * trees + 0.80 * p.glade + 0.16 * p.patch + 0.08 * p.speck);

    // What lies on top of what: each takes its share of the rest.
    let mut rest = 1.0;
    let mut take = |share: f64| {
        let got = rest * share.clamp(0.0, 1.0);
        rest -= got;
        got
    };
    let (snow, beach, rock) = (take(snow), take(beach), take(rock));
    let (tundra, desert, forest) = (take(tundra), take(desert), take(forest));
    ([forest, rest, desert, tundra, rock, snow, beach, 0.0], wet, plain)
}

/// Shares as bytes that add up to exactly 255: what rounding leaves over goes to those that lost
/// the most.
fn bytes_of(shares: [f64; 8]) -> CoverBytes {
    let sum: f64 = shares.iter().sum();
    let exact = shares.map(|s| 255.0 * s / sum);
    let mut out = exact.map(|v| v.floor() as u8);
    let mut left = 255 - out.iter().map(|&v| v as i32).sum::<i32>();
    while left > 0 {
        let lost = |k: usize| exact[k] - out[k] as f64;
        let k = (0..8).fold(0, |a, b| if lost(b) > lost(a) { b } else { a });
        out[k] += 1;
        left -= 1;
    }
    out
}

/// The ground as seen from above without shadows: the tones of the satellite layer, by cover.
fn paint(world: &World, climate: &ClimateSample, w: &Weather, shares: &CoverBytes, p: &Point, (lat, lon): (f64, f64)) -> Rgb {
    use rg_climate::Koppen::*;
    if p.stand.lake {
        return layers::satellite_lake(climate);
    }
    if p.sea {
        // Never deeper than a shelf where a fjord is: it looks like the water it opens into.
        let sample = ClimateSample::at(world, lat, lon, p.stand.top_m);
        return layers::satellite(&sample, p.stand.top_m.min(-0.01), lat);
    }
    let tone = |k| layers::satellite_base(k).map(f64::from);
    let blend = |a: [f64; 3], b: [f64; 3], t: f64| -> [f64; 3] { std::array::from_fn(|c| a[c] + (b[c] - a[c]) * t) };
    let hot = smoothstep(13.0, 22.0, w.mean_c);
    let warm = smoothstep(10.0, 19.0, w.coldest_c);
    let woods = blend(blend(tone(Dfc), tone(Cfb), smoothstep(-8.0, 4.0, w.coldest_c)), tone(Af), warm).map(|c| c * 0.88);
    let green = blend([104.0, 118.0, 62.0], [120.0, 122.0, 62.0], warm);
    let grass = blend(blend(tone(BSk), tone(BSh), hot), green, smoothstep(0.7, 1.7, w.moist + 0.5 * smoothstep(0.2, 0.8, (-p.stand.above_water_m as f64 / 20.0).exp_det())));
    let desert = blend(tone(BWk), tone(BWh), hot);
    let tones = [woods, grass, desert, tone(ET), [118.0, 110.0, 102.0], [234.0, 238.0, 244.0], [212.0, 196.0, 154.0], [92.0, 100.0, 92.0]];
    let mut rgb = [0.0; 3];
    for (tone, &share) in tones.iter().zip(shares) {
        for c in 0..3 {
            rgb[c] += tone[c] * share as f64 / 255.0;
        }
    }
    // Uneven, as ground is; snow less so.
    let uneven = 1.0 + (0.055 * p.patch + 0.05 * p.speck) * (1.0 - 0.7 * shares[Cover::Snow as usize] as f64 / 255.0);
    let ground = rgb.map(|c| c * uneven);
    let river = layers::river_color(layers::Layer::Satellite).map(f64::from);
    blend(ground, river, 0.85 * p.river).map(|c| c.round().clamp(0.0, 255.0) as u8)
}

/// Lines of rivers over a place: how much of each point is river, and how strongly it flows.
fn draw(place: &Place, streams: &[Stream], own_cell_m: f64) -> (Vec<u8>, Vec<u8>) {
    let n = place.points();
    let (mut river, mut flow) = (vec![0u8; n * n], vec![0u8; n * n]);
    // The band in which the flow shows beside the river itself: half a point of the world's own.
    let soft = (0.6 * own_cell_m / place.cell_m()).clamp(0.7, 6.0);
    for s in streams {
        // Points a little outside still colour the edge.
        let at: Vec<Option<(f64, f64)>> = s.points.iter().map(|&d| place.find(d)).collect();
        for k in 1..at.len() {
            let (Some(a), Some(b)) = (at[k - 1], at[k]) else { continue };
            let half = (0.5 * (s.half_m[k - 1] + s.half_m[k]) / place.cell_m()).max(0.5);
            let reach = (half + 0.5).max(half + soft);
            let range = |p: f64, q: f64| ((p.min(q) - reach).ceil().max(0.0) as usize, ((p.max(q) + reach).floor() + 1.0).clamp(0.0, n as f64) as usize);
            let ((x0, x1), (y0, y1)) = (range(a.0, b.0), range(a.1, b.1));
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let length2 = (dx * dx + dy * dy).max(1e-12);
            for y in y0..y1 {
                for x in x0..x1 {
                    let (px, py) = (x as f64 - a.0, y as f64 - a.1);
                    let t = ((px * dx + py * dy) / length2).clamp(0.0, 1.0);
                    let far = (px - t * dx).hypot_det(py - t * dy);
                    let i = y * n + x;
                    river[i] = river[i].max(((half + 0.5 - far).clamp(0.0, 1.0) * 255.0).round() as u8);
                    flow[i] = flow[i].max(((1.0 - (far - half) / soft).clamp(0.0, 1.0) * s.size * 255.0).round() as u8);
                }
            }
        }
    }
    (river, flow)
}

// ---------------------------------------------------------------- close-ups

/// A close-up's own points, read smoothly in between.
struct CloseSource<'a> {
    of: &'a CloseUp,
    /// Water level of each lake, also a little beyond its shores, so that the shore runs where the
    /// ground comes up to it and not from point to point. NaN where no lake is near.
    level_m: Vec<f32>,
    above_water_m: Vec<f32>,
    trickle: Vec<f32>,
    salt: u32,
    bumps: f64,
    /// Between the points asked for, m.
    fine_m: f64,
}

/// A river, for [`CloseSource`]'s heights above water, has land of this many points above it.
const RIVER_POINTS: f32 = 300.0;

impl<'a> CloseSource<'a> {
    fn new(c: &'a CloseUp, salt: u32, bumps: f64, fine_m: f64) -> Self {
        let n = c.window.n;
        let mut level_m: Vec<f32> = (0..n * n).map(|i| if c.is_lake(i) { c.lake_level_m[i] } else { f32::NAN }).collect();
        for _ in 0..2 {
            let from = level_m.clone();
            for i in (0..n * n).filter(|&i| from[i].is_nan() && !c.is_sea(i)) {
                let (x, y) = (i % n, i / n);
                let near = [(x > 0).then(|| i - 1), (x + 1 < n).then_some(i + 1), (y > 0).then(|| i - n), (y + 1 < n).then_some(i + n)];
                level_m[i] = near.into_iter().flatten().map(|k| from[k]).fold(f32::NAN, f32::max);
            }
        }
        let cell_km2 = (c.window.cell_m() * 1e-3).powi_det(2) as f32;
        let is_water = |i: usize| c.is_sea(i) || c.is_lake(i) || c.drainage_km2[i] >= RIVER_POINTS * cell_km2;
        let mut above_water_m = above_water(&c.receiver, &is_water, &|i| c.top_m(i).max(0.0));
        near_edges(&mut above_water_m, n, &is_water);
        // Where the close-up fades into the planet it is smoother than land is, so all of it looks
        // like the plain of some river. Lift it out of that, but not the coast.
        let last = (n - 1) as f64;
        for (i, above) in above_water_m.iter_mut().enumerate() {
            let (x, y) = ((i % n) as f64, (i / n) as f64);
            let inside = x.min(y).min(last - x).min(last - y) * c.window.cell_m() / c.band_m.max(1.0);
            *above += (40.0 * (1.0 - smoothstep(0.3, 1.1, inside)) * smoothstep(5.0, 40.0, c.top_m(i) as f64)) as f32;
        }
        let trickle: Vec<f32> = (0..n * n).map(|i| if is_water(i) { size_of((RIVER_POINTS * cell_km2) as f64, cell_km2 as f64) } else { size_of(c.drainage_km2[i] as f64, cell_km2 as f64) } as f32).collect();
        // Water runs from point to point in only eight directions. The mean of the points around
        // takes the steps out.
        let trickle = blurred(&trickle, n);
        Self { of: c, level_m, above_water_m: blurred(&above_water_m, n), trickle, salt, bumps, fine_m }
    }

    fn stand(&self, x: f64, y: f64, d: DVec3) -> Stand {
        let c = self.of;
        let n = c.window.n;
        let last = (n - 1) as f64;
        let (x, y) = (x.clamp(0.0, last), y.clamp(0.0, last));
        let mut ground = smooth(&c.height_m, n, x, y);
        // The four points around, and how near each is.
        let (i, j) = ((x as usize).min(n - 2), (y as usize).min(n - 2));
        let (fx, fy) = (x - i as f64, y - j as f64);
        let near = [(j * n + i, (1.0 - fx) * (1.0 - fy)), (j * n + i + 1, fx * (1.0 - fy)), ((j + 1) * n + i, (1.0 - fx) * fy), ((j + 1) * n + i + 1, fx * fy)];
        let mean = |of: &[f32]| near.iter().map(|&(k, w)| of[k] as f64 * w).sum::<f64>();
        let above = mean(&self.above_water_m);
        // The level of the nearest point that has one.
        let level = near.iter().filter(|(k, _)| !self.level_m[*k].is_nan()).max_by(|a, b| a.1.total_cmp(&b.1)).map(|&(k, _)| self.level_m[k] as f64);
        let seas = near.iter().filter(|(k, _)| c.is_sea(*k)).count();
        let dry = |h: f64| if let Some(l) = level { h - l } else { h };
        if self.bumps > 0.0 {
            ground += self.bumps * self.bump(ground, dry(ground), above, x, y, d);
        }
        // What all points around are, the ground between them is too.
        if seas == 0 && level.is_none() {
            ground = ground.max(0.02);
        } else if seas == 4 {
            ground = ground.min(-0.02);
        }
        let lake = level.is_some_and(|l| ground < l) && seas < 4;
        let top = if lake { level.unwrap_or(ground).max(0.02) } else { ground };
        let water = lake || top <= 0.0;
        Stand { ground_m: ground as f32, top_m: top as f32, lake, above_water_m: if water { 0.0 } else { above as f32 }, trickle: mean(&self.trickle) as f32 }
    }

    /// Small bumps for the distances the close-up has no points for, higher on steep ground. None in
    /// water, on shores and in the beds of rivers, which stay as they are.
    fn bump(&self, ground: f64, dry_m: f64, above_m: f64, x: f64, y: f64, d: DVec3) -> f64 {
        let own = self.of.window.cell_m();
        if self.fine_m > 0.8 * own {
            return 0.0;
        }
        let n = self.of.window.n;
        let rise = |a: f64, b: f64| (a - b) / own;
        let steep = rise(smooth(&self.of.height_m, n, (x + 0.5).min((n - 1) as f64), y), ground).hypot_det(rise(smooth(&self.of.height_m, n, x, (y + 0.5).min((n - 1) as f64)), ground)) * 2.0;
        let share = smoothstep(1.0, 30.0, dry_m) * smoothstep(0.5, 25.0, above_m);
        if share <= 0.0 {
            return 0.0;
        }
        let (mut long, mut sum, mut k) = (2.6 * own, 0.0, 0);
        while long > 2.0 * self.fine_m {
            let wave = gradient3(d * (self.of.window.radius_m / long), self.salt.wrapping_add(k));
            // Sharper above than below, as worn slopes are.
            sum += long * (0.35 - wave.abs()) * 0.5;
            long *= 0.5;
            k += 1;
        }
        share * (0.004 + 0.17 * steep.min(1.2)) * sum
    }
}

/// Height above the first water that each point's own water comes to. `receiver`: where it runs next
/// (itself at the end). Infinite where that isn't known.
fn above_water(receiver: &[u32], is_water: &dyn Fn(usize) -> bool, height_m: &dyn Fn(usize) -> f32) -> Vec<f32> {
    let mut water_m = vec![f32::NAN; receiver.len()];
    let mut way = Vec::new();
    for start in 0..receiver.len() {
        let mut i = start;
        while water_m[i].is_nan() {
            if is_water(i) || receiver[i] as usize == i || way.len() > receiver.len() {
                // Water that leaves a close-up as a brook: nobody knows how far down its river is.
                water_m[i] = if is_water(i) { height_m(i) } else { f32::NEG_INFINITY };
                break;
            }
            way.push(i);
            i = receiver[i] as usize;
        }
        let level = water_m[i];
        way.drain(..).for_each(|k| water_m[k] = level);
    }
    (0..receiver.len()).map(|i| (height_m(i) - water_m[i]).max(0.0)).collect()
}

/// Where [`above_water`] knows nothing, the height of the nearest dry point that it knows, row and column
/// steps counted. Along the edges of a close-up all small valleys lead out of it.
fn near_edges(above_m: &mut [f32], n: usize, is_water: &dyn Fn(usize) -> bool) {
    let mut next: std::collections::VecDeque<usize> = (0..n * n).filter(|&i| above_m[i].is_finite() && !is_water(i)).collect();
    if next.is_empty() {
        above_m.fill(1.0e4);
    }
    while let Some(i) = next.pop_front() {
        let (x, y) = (i % n, i / n);
        for k in [(x > 0).then(|| i - 1), (x + 1 < n).then_some(i + 1), (y > 0).then(|| i - n), (y + 1 < n).then_some(i + n)].into_iter().flatten() {
            if above_m[k].is_infinite() {
                above_m[k] = above_m[i];
                next.push_back(k);
            }
        }
    }
}

/// The mean with the eight points around, the nearer the heavier.
fn blurred(of: &[f32], n: usize) -> Vec<f32> {
    par_map(n * n, |i| {
        let (x, y) = (i % n, i / n);
        let (mut sum, mut weight) = (0.0, 0.0);
        for (dy, wy) in [(0, 1.0), (1, 2.0), (2, 1.0)] {
            for (dx, wx) in [(0, 1.0), (1, 2.0), (2, 1.0)] {
                let (u, v) = (x + dx, y + dy);
                if u >= 1 && v >= 1 && u <= n && v <= n {
                    sum += wx * wy * of[(v - 1) * n + u - 1];
                    weight += wx * wy;
                }
            }
        }
        sum / weight
    })
}

/// Between the points along a smooth curve through them (Catmull-Rom).
fn smooth(of: &[f32], n: usize, x: f64, y: f64) -> f64 {
    let (i, j) = ((x as usize).min(n - 2) as i64, (y as usize).min(n - 2) as i64);
    let weights = |t: f64| {
        let (t2, t3) = (t * t, t * t * t);
        [0.5 * (-t + 2.0 * t2 - t3), 0.5 * (2.0 - 5.0 * t2 + 3.0 * t3), 0.5 * (t + 4.0 * t2 - 3.0 * t3), 0.5 * (t3 - t2)]
    };
    let (wx, wy) = (weights(x - i as f64), weights(y - j as f64));
    let last = n as i64 - 1;
    let mut sum = 0.0;
    for (b, v) in wy.iter().enumerate() {
        let row = (j + b as i64 - 1).clamp(0, last) * n as i64;
        for (a, u) in wx.iter().enumerate() {
            sum += u * v * of[(row + (i + a as i64 - 1).clamp(0, last)) as usize] as f64;
        }
    }
    sum
}

// ---------------------------------------------------------------- the whole planet

/// The planet's ground and water, for [`Piece::of_planet`]. Takes a few seconds to make; keep it for
/// all pieces of a world.
pub struct PlanetSource<'a> {
    ground: Ground<'a>,
    cell_m: f64,
    above_water_m: CubeField<f32>,
    trickle: CubeField<f32>,
    streams: Vec<Stream>,
}

/// A river has at least this much land above it, km² (as those the globe shows).
const RIVER_KM2: f64 = 2.0e4;

impl<'a> PlanetSource<'a> {
    pub fn new(world: &'a World) -> Self {
        let height = &world.tectonics.height_m;
        let radius_m = world.params.tectonics.radius_m;
        let cell_m = std::f64::consts::FRAC_PI_2 * radius_m / height.res as f64;
        let cell_km2 = (cell_m * 1e-3).powi_det(2);
        let mut source = Self { ground: Ground::new(world), cell_m, above_water_m: CubeField::from_fn(1, |_| 1.0e4), trickle: CubeField::new(1), streams: Vec::new() };
        let Some(hy) = world.hydrology.as_ref().filter(|hy| hy.flow_dir.res == height.res) else { return source };
        // Where the water of each node runs next, as in `fjords.rs`.
        let grid = rg_tectonics::grid::Grid::new(height.res);
        let sample = |i: usize| grid.node_sample[i] as usize;
        let receiver: Vec<u32> = par_map(grid.n, |i| {
            let way = DVec3::from(hy.flow_dir.data[sample(i)].map(f64::from));
            if way == DVec3::ZERO {
                return i as u32;
            }
            let along = |b: u32| {
                let d = grid.dir[b as usize] - grid.dir[i];
                (d - grid.dir[i] * d.dot(grid.dir[i])).normalize_or_zero().dot(way)
            };
            grid.neighbors(i).iter().copied().max_by(|&a, &b| along(a).total_cmp(&along(b))).unwrap_or(i as u32)
        });
        let area = |i: usize| hy.drainage_km2.data[sample(i)] as f64;
        let is_water = |i: usize| height.data[sample(i)] <= 0.0 || area(i) >= RIVER_KM2 || hy.lake_depth_m.data.get(sample(i)).is_some_and(|&d| d > 2.0);
        let above: Vec<f32> = above_water(&receiver, &is_water, &|i| height.data[sample(i)].max(0.0)).into_iter().map(|m| m.min(1.0e4)).collect();
        let trickle: Vec<f32> = par_map(grid.n, |i| if height.data[sample(i)] <= 0.0 { 0.0 } else { size_of(area(i).min(RIVER_KM2), cell_km2) as f32 });
        let field = |of: &[f32]| CubeField { res: height.res, data: grid.sample_node.iter().map(|&k| of[k as usize]).collect::<Vec<f32>>() };
        source.above_water_m = field(&above);
        source.trickle = field(&trickle);
        source.streams = streams(world, &crate::terrain_sampler(world), cell_km2);
        source
    }

    fn stand(&self, d: DVec3) -> Stand {
        let ground_m = self.ground.height_m(d);
        let lake = self.ground.is_lake(d, ground_m);
        let water = lake || ground_m <= 0.0;
        // The planet knows how deep a lake is, not how high its water stands: its bed is the ground.
        Stand { ground_m, top_m: ground_m, lake, above_water_m: if water { 0.0 } else { self.above_water_m.sample(d) }, trickle: self.trickle.sample(d) }
    }
}

/// The planet's rivers, as the globe draws them.
fn streams(world: &World, surface: &TerrainSampler, cell_km2: f64) -> Vec<Stream> {
    let Some(hy) = &world.hydrology else { return Vec::new() };
    let courses = Courses::new(&hy.rivers, &[]);
    let of = |i: usize| -> Vec<Stream> {
        let reach = courses.reach(i);
        let area = hy.rivers[i].area_km2 as f64;
        // As wide as real rivers with so much land: `close_up::RiverPoint`.
        let half_m = 0.75 * area.sqrt();
        land_spans(&reach, surface)
            .into_iter()
            .map(|(from, to)| {
                let points: Vec<DVec3> = (0..=8).map(|k| reach.at(from + (to - from) * k as f64 / 8.0)).collect();
                Stream { half_m: vec![half_m; points.len()], points, size: size_of(area, cell_km2) }
            })
            .collect()
    };
    courses.drawn().flat_map(of).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighbouring_faces_share_their_edges() {
        let points = 17;
        let edge = |face: CubeFace| {
            let place = Place::Face { face, points, radius_m: 6.4e6 };
            let on_edge = move |i: usize| i.is_multiple_of(points) || i % points == points - 1 || i / points == 0 || i / points == points - 1;
            (0..points * points).filter(move |&i| on_edge(i)).map(move |i| place.dir((i % points) as f64, (i / points) as f64))
        };
        let all: Vec<DVec3> = CubeFace::ALL.into_iter().flat_map(edge).collect();
        // Every point of an edge is there twice, and those in the corners three times.
        for d in &all {
            let same = all.iter().filter(|e| *e == d).count();
            assert!(same == 2 || same == 3, "{same} points at {d}");
        }
        for face in CubeFace::ALL {
            let place = Place::Face { face, points, radius_m: 6.4e6 };
            let (x, y) = place.find(place.dir(3.0, 11.0)).unwrap();
            assert!((x - 3.0).abs() + (y - 11.0).abs() < 1e-9);
        }
    }

    #[test]
    fn covers_add_up_and_agree_with_the_water() {
        let world = crate::alive::tests::small_world();
        let c = crate::close_up::tests::with_rivers();
        let p = Piece::of_close_up(&world, &c, 257, 1.0, &|_| true).unwrap();
        let of = |i: usize, m: Measure| p.measure[i][m as usize];
        for i in 0..257 * 257 {
            assert_eq!(p.cover[i].iter().map(|&v| v as u32).sum::<u32>(), 255);
            let water = p.top_m[i] <= 0.0 || p.lake[i];
            assert_eq!(p.cover[i][Cover::Bed as usize] > 0, water);
            assert_eq!(of(i, Measure::Sea) == 255, p.top_m[i] <= 0.0);
            assert!(!water || of(i, Measure::Rivers) == 0);
        }
        // Land in the north, the big river, and the sea in the south, as in the close-up itself.
        assert_eq!((of(0, Measure::Sea), of(237 * 257, Measure::Sea)), (0, 255));
        assert!(of(175 * 257 + 125, Measure::Rivers) > 100);
    }
}
