//! A piece of the world as a landscape for a game engine: Godot 4, Unity 6 or Unreal 5, or as a mesh
//! for Blender and everything else (`docs/design/games-and-3d.md`).
//!
//! One export is one folder for one engine. Heights, sizes and row order are already as that engine
//! wants them, and a README inside says what to do, step by step. Godot and Unity also get a small
//! script that builds the landscape.
//!
//! In the game the piece may be smaller than it is (a close-up is 150 km wide), and its heights
//! exaggerated. All meters in the files are the game's; sea level is at 0.

pub mod glb;
mod readme;
#[cfg(test)]
pub(crate) mod tests;

use crate::close_up::CloseUp;
use crate::export_raster::{png_encoder, text, Files, HeightCoding, Pixels};
use crate::masks::{Cover, Measure, Piece, Place, PlanetSource};
use crate::World;
use rg_geo::{DetMath, Window};
use serde_json::json;
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Engine {
    Godot,
    Unity,
    Unreal,
    /// One `.glb` file, for Blender and most other programs.
    Mesh,
}

impl Engine {
    pub const ALL: [Engine; 4] = [Engine::Godot, Engine::Unity, Engine::Unreal, Engine::Mesh];

    /// For the screen.
    pub fn title(self) -> &'static str {
        match self {
            Engine::Godot => "Godot 4",
            Engine::Unity => "Unity 6",
            Engine::Unreal => "Unreal Engine 5",
            Engine::Mesh => "Blender and others (.glb)",
        }
    }

    /// The end of the folder's name.
    pub fn word(self) -> &'static str {
        match self {
            Engine::Godot => "godot",
            Engine::Unity => "unity",
            Engine::Unreal => "unreal",
            Engine::Mesh => "mesh",
        }
    }

    /// Points along each side that fit this engine, smallest first. For the mesh these are the points
    /// of its pictures; it has at most [`MESH_POINTS`] itself.
    pub fn sizes(self) -> &'static [usize] {
        match self {
            // Whole regions of Terrain3D.
            Engine::Godot => &[512, 1024, 2048, 4096],
            Engine::Unity | Engine::Mesh => &[513, 1025, 2049, 4097],
            // Those of Unreal's own table; 8129 would need about 8 GB of memory here.
            Engine::Unreal => &[505, 1009, 2017, 4033],
        }
    }

    pub fn usual_size(self) -> usize {
        self.sizes()[2]
    }
}

/// Points along each side of the mesh, at most.
pub const MESH_POINTS: usize = 513;

/// Width in the game, m, unless asked for otherwise.
pub const USUAL_WIDTH_M: f64 = 8000.0;

/// Heights, unless asked for otherwise: this many times as high. A land made 20 or 40 times smaller
/// looks flat in true proportion.
pub const USUAL_TALLER: f64 = 2.0;

/// Which ground.
#[derive(Clone, Copy)]
pub enum Source<'a> {
    CloseUp(&'a CloseUp),
    /// Any square of the planet (`n` doesn't matter). The planet itself knows little below about 10 km:
    /// a close-up has far more shape.
    Region(Window),
}

/// What to export.
#[derive(Clone, Copy)]
pub struct What<'a> {
    pub from: Source<'a>,
    /// One of the engine's [`Engine::sizes`].
    pub points: usize,
    /// Width in the game, m.
    pub width_m: f64,
    /// Heights are this many times as high as they would be in true proportion.
    pub taller: f64,
}

impl<'a> What<'a> {
    pub fn usual(from: Source<'a>, engine: Engine) -> Self {
        Self { from, points: engine.usual_size(), width_m: USUAL_WIDTH_M, taller: USUAL_TALLER }
    }

    fn window(&self) -> Window {
        match self.from {
            Source::CloseUp(c) => c.window,
            Source::Region(w) => w,
        }
    }

    /// One meter in the game for so many meters in the world, across. Heights: divided by `taller`.
    pub fn smaller(&self) -> f64 {
        self.window().size_m / self.width_m
    }
}

/// The piece, in the game's meters.
struct Scene<'a> {
    piece: &'a Piece,
    n: usize,
    width_m: f64,
    /// Heights of the world times this are heights in the game.
    height: f64,
    taller: f64,
    /// Lowest and highest ground (beds included).
    lowest_m: f64,
    highest_m: f64,
}

impl Scene<'_> {
    fn ground(&self, i: usize) -> f64 {
        self.piece.ground_m[i] as f64 * self.height
    }

    fn top(&self, i: usize) -> f64 {
        self.piece.top_m[i] as f64 * self.height
    }

    /// Between points, m.
    fn spacing(&self) -> f64 {
        self.width_m / (self.n - 1) as f64
    }

    /// Level of the lake at each point and one point beyond its shores, m; NaN elsewhere. The shore is
    /// then where the ground comes up through the water.
    fn lake_levels(&self) -> Vec<f32> {
        let (n, p) = (self.n, self.piece);
        // On the whole planet's ground a lake's level isn't known: those stay painted.
        let own = |i: usize| (p.lake[i] && p.top_m[i] > p.ground_m[i]).then(|| self.top(i) as f32);
        let mut out: Vec<f32> = (0..n * n).map(|i| own(i).unwrap_or(f32::NAN)).collect();
        for i in 0..n * n {
            let Some(level) = own(i) else { continue };
            let (x, y) = (i % n, i / n);
            for v in y.saturating_sub(1)..=(y + 1).min(n - 1) {
                for u in x.saturating_sub(1)..=(x + 1).min(n - 1) {
                    let k = v * n + u;
                    if out[k].is_nan() {
                        out[k] = level;
                    }
                }
            }
        }
        out
    }
}

/// Write `what` for `engine` into the new folder `<dir>/<name>_<engine>` (a mesh: the same) and return
/// that folder. `report` gets the finished share (0 to 1); returning false stops the export. Files
/// appear only when all of them are done.
pub fn export(world: &World, what: &What, engine: Engine, dir: &Path, name: &str, report: &dyn Fn(f64) -> bool) -> Result<PathBuf, String> {
    if !engine.sizes().contains(&what.points) {
        return Err(format!("{} can't take {} points; it takes {:?}", engine.title(), what.points, engine.sizes()));
    }
    // (Written so that NaN doesn't pass.)
    if !(what.width_m >= 1.0 && what.width_m <= 1.0e6 && what.taller > 0.0 && what.taller <= 100.0) {
        return Err("the width must be 1 m to 1000 km, and heights at most 100 times as high".into());
    }
    let stopped = || "export stopped".to_string();
    if !report(0.0) {
        return Err(stopped());
    }
    // Most of the time goes into the ground.
    let on = |share: f64| report(0.65 * share);
    let piece = match what.from {
        Source::CloseUp(c) => Piece::of_close_up(world, c, what.points, 1.0, &on),
        Source::Region(w) => Piece::of_planet(world, &PlanetSource::new(world), Place::Square(Window { n: what.points, ..w }), &on),
    }
    .ok_or_else(stopped)?;
    let height = what.taller / what.smaller();
    let (low, high) = piece.ground_m.iter().zip(&piece.top_m).fold((f32::MAX, f32::MIN), |(l, h), (&g, &t)| (l.min(g), h.max(t)));
    let scene = Scene {
        n: what.points,
        width_m: what.width_m,
        height,
        taller: what.taller,
        lowest_m: low as f64 * height,
        // Never quite flat: engines divide by the difference.
        highest_m: (high as f64 * height).max(low as f64 * height + 0.01),
        piece: &piece,
    };
    let folder = dir.join(format!("{name}_{}", engine.word()));
    let was_there = folder.exists();
    std::fs::create_dir_all(&folder).map_err(|e| format!("can't create {}: {e}", folder.display()))?;
    let mut out = Out { folder: &folder, files: Files::default(), report: &|share| report(0.65 + 0.35 * share), done: 0 };
    let written = match engine {
        Engine::Godot => godot(&scene, &mut out, name),
        Engine::Unity => unity(&scene, &mut out, name),
        Engine::Unreal => unreal(&scene, &mut out, name),
        Engine::Mesh => mesh(&scene, &mut out, name),
    }
    .and_then(|()| out.text("README.txt", &readme::of(engine, &scene, what, name)));
    let finished = out.files.finish(written.is_ok());
    if written.is_err() && !was_there {
        let _ = std::fs::remove_dir_all(&folder);
    }
    written.and(finished)?;
    report(1.0);
    Ok(folder)
}

/// Where the files go.
struct Out<'a> {
    folder: &'a Path,
    files: Files,
    report: &'a dyn Fn(f64) -> bool,
    done: usize,
}

/// About as many files as the largest export has.
const MOST_FILES: f64 = 21.0;

impl Out<'_> {
    fn raw(&mut self, name: &str, bytes: &[u8]) -> Result<(), String> {
        let mut f = self.files.create(self.folder, name)?;
        f.write_all(bytes).and_then(|()| f.flush()).map_err(|e| format!("can't write {name}: {e}"))?;
        self.done += 1;
        if (self.report)((self.done as f64 / MOST_FILES).min(1.0)) { Ok(()) } else { Err("export stopped".into()) }
    }

    fn text(&mut self, name: &str, words: &str) -> Result<(), String> {
        self.raw(name, words.as_bytes())
    }

    fn picture(&mut self, name: &str, n: usize, pixels: Pixels, bytes: &[u8], note: &str) -> Result<(), String> {
        let png = png_of(n, pixels, bytes, note)?;
        self.raw(name, &png)
    }
}

pub(crate) fn png_of(n: usize, pixels: Pixels, bytes: &[u8], note: &str) -> Result<Vec<u8>, String> {
    let mut png = Vec::new();
    png_encoder(&mut png, n as u32, n as u32, pixels, note)?.write_header().and_then(|mut w| w.write_image_data(bytes)).map_err(text)?;
    Ok(png)
}

/// 0 at the lowest ground, 65535 at the highest.
fn grey(s: &Scene, h: f64) -> u16 {
    ((h - s.lowest_m) / (s.highest_m - s.lowest_m) * 65_535.0).round().clamp(0.0, 65_535.0) as u16
}

fn little(of: impl Iterator<Item = u16>) -> Vec<u8> {
    of.flat_map(u16::to_le_bytes).collect()
}

/// The points row by row, from the south.
fn from_south(n: usize) -> impl Iterator<Item = usize> {
    (0..n).rev().flat_map(move |y| y * n..(y + 1) * n)
}

/// What every folder has: color, normals and the measures. `green_down`: the green of normal maps
/// points down in Unreal, up elsewhere.
fn pictures(s: &Scene, out: &mut Out, green_down: bool) -> Result<(), String> {
    let count = s.n * s.n;
    out.picture("color.png", s.n, Pixels::Color, &s.piece.colour.concat(), "Ground color without shadows, sRGB, north up.")?;
    out.picture("normal.png", s.n, Pixels::Normal, &normals(s, green_down), if green_down { "Normals against level ground: red east, green south." } else { "Normals against level ground: red east, green north." })?;
    for m in Measure::ALL {
        let of: Vec<u8> = (0..count).map(|i| s.piece.measure[i][m as usize]).collect();
        out.picture(&format!("mask_{}.png", m.word()), s.n, Pixels::Mask, &of, m.meaning())?;
    }
    Ok(())
}

fn normals(s: &Scene, green_down: bool) -> Vec<u8> {
    (0..s.n * s.n)
        .flat_map(|i| {
            let [r, g, b] = s.piece.normal(i, s.taller);
            [r, if green_down { 255 - g } else { g }, b]
        })
        .collect()
}

/// Four covers in each of two pictures: red, green, blue, and how solid.
fn covers(s: &Scene, out: &mut Out) -> Result<(), String> {
    for (file, from) in [("covers_1.png", 0), ("covers_2.png", 4)] {
        let words = (from..from + 4).map(|k| Cover::ALL[k].word()).collect::<Vec<_>>().join(", ");
        let of: Vec<u8> = s.piece.cover.iter().flat_map(|c| [c[from], c[from + 1], c[from + 2], c[from + 3]]).collect();
        out.picture(file, s.n, Pixels::Four, &of, &format!("Red, green, blue, alpha: {words}. All eight add up to 255. Not a color image."))?;
    }
    Ok(())
}

/// The numbers for scripts. Flat and with plain names: Unity's `JsonUtility` reads only fields it knows.
fn numbers(s: &Scene, name: &str, more: serde_json::Value) -> Result<String, String> {
    let (lat, lon) = match s.piece.place {
        Place::Square(w) => (w.centre.z.clamp(-1.0, 1.0).asin_det().to_degrees(), w.centre.y.atan2_det(w.centre.x).to_degrees()),
        Place::Face { .. } => (0.0, 0.0),
    };
    let mut all = json!({
        "format": "realmgenesis-game",
        "version": 1,
        "name": name,
        "center_lat": lat,
        "center_lon": lon,
        "points": s.n,
        "width_m": s.width_m,
        "spacing_m": s.spacing(),
        "lowest_m": s.lowest_m,
        "highest_m": s.highest_m,
        "layers": Cover::ALL.map(|c| json!({ "name": c.word(), "meaning": c.meaning(), "color": c.colour() })),
        "masks": Measure::ALL.map(|m| json!({ "file": format!("mask_{}.png", m.word()), "meaning": m.meaning() })),
    });
    if let (Some(a), serde_json::Value::Object(b)) = (all.as_object_mut(), more) {
        a.extend(b);
    }
    serde_json::to_string_pretty(&all).map_err(text)
}

// ---------------------------------------------------------------- the engines

/// Points of one region of Terrain3D: at most 1024, and at least four regions, so that the middle of
/// the landscape is at 0, 0 (regions begin at multiples of their size).
fn region_points(n: usize) -> usize {
    (n / 2).min(1024)
}

/// For Terrain3D (<https://terrain3d.readthedocs.io/en/stable/docs/import_export.html>).
fn godot(s: &Scene, out: &mut Out, name: &str) -> Result<(), String> {
    let count = s.n * s.n;
    out.raw("heights.r16", &little((0..count).map(|i| grey(s, s.ground(i)))))?;
    out.raw("control.bin", &s.piece.cover.iter().flat_map(|c| control(c).to_le_bytes()).collect::<Vec<u8>>())?;
    covers(s, out)?;
    pictures(s, out, false)?;
    let mut water = Vec::new();
    glb::write(&mut water, &water_meshes(s)).map_err(text)?;
    out.raw("water.glb", &water)?;
    out.text("terrain.json", &numbers(s, name, json!({ "region_points": region_points(s.n) }))?)?;
    out.text("terrain_builder.gd", include_str!("terrain_builder.gd"))?;
    out.text("build_terrain.gd", include_str!("build_terrain.gd"))
}

/// A point of Terrain3D's control map: which two textures lie there, and how much of the second
/// (<https://terrain3d.readthedocs.io/en/stable/docs/controlmap_format.html>). Our textures have the
/// numbers of the covers.
fn control(cover: &[u8; 8]) -> u32 {
    let largest = |not: usize| (0..8).filter(|&k| k != not).fold(None, |a: Option<usize>, b| if a.is_some_and(|a| cover[a] >= cover[b]) { a } else { Some(b) }).unwrap_or(0);
    let base = largest(8);
    let over = largest(base);
    let blend = 255 * cover[over] as u32 / (cover[base] as u32 + cover[over] as u32).max(1);
    (base as u32) << 27 | (over as u32) << 22 | blend << 14
}

fn unity(s: &Scene, out: &mut Out, name: &str) -> Result<(), String> {
    // The first row is at z = 0, and north should be ahead (+z).
    out.raw("heights.raw", &little(from_south(s.n).map(|i| grey(s, s.ground(i)))))?;
    // 0: no lake there.
    let levels = s.lake_levels();
    out.raw("lakes.raw", &little(from_south(s.n).map(|i| if levels[i].is_nan() { 0 } else { grey(s, levels[i] as f64).max(1) })))?;
    covers(s, out)?;
    pictures(s, out, false)?;
    out.text("terrain.json", &numbers(s, name, json!({}))?)?;
    std::fs::create_dir_all(out.folder.join("Editor")).map_err(text)?;
    out.text("Editor/RealmGenesisTerrain.cs", include_str!("RealmGenesisTerrain.cs"))
}

/// Unreal's Z scale: at 100, one grey step is 1/128 m
/// (<https://dev.epicgames.com/documentation/unreal-engine/landscape-technical-guide-in-unreal-engine>).
/// The smallest that holds all heights with sea level in the middle, with two decimals to type in.
fn unreal_z_scale(s: &Scene) -> f64 {
    let reach = s.highest_m.abs().max(s.lowest_m.abs());
    ((reach / 32_767.0 * 12_800.0 * 100.0).ceil() / 100.0).max(0.01)
}

fn unreal(s: &Scene, out: &mut Out, name: &str) -> Result<(), String> {
    let count = s.n * s.n;
    let z = unreal_z_scale(s);
    let coding = HeightCoding { step_m: z / 12_800.0 };
    let heights = |of: &dyn Fn(usize) -> f64| -> Vec<u8> { (0..count).flat_map(|i| coding.encode(of(i) as f32).to_be_bytes()).collect() };
    out.picture("heights.png", s.n, Pixels::Grey16, &heights(&|i| s.top(i)), "Landscape heights, lakes filled. Sea level is 32768.")?;
    if s.piece.lake.iter().any(|&l| l) {
        out.picture("heights_lake_beds.png", s.n, Pixels::Grey16, &heights(&|i| s.ground(i)), "The same with the beds of lakes.")?;
    }
    for c in Cover::ALL {
        out.picture(&format!("layer_{}.png", c.word()), s.n, Pixels::Mask, &s.piece.cover_of(c), c.meaning())?;
    }
    pictures(s, out, true)?;
    out.text("terrain.json", &numbers(s, name, json!({ "xy_scale": s.spacing() * 100.0, "z_scale": z }))?)
}

// ---------------------------------------------------------------- meshes

fn mesh(s: &Scene, out: &mut Out, name: &str) -> Result<(), String> {
    let n = s.n;
    let every = (n - 1).div_ceil(MESH_POINTS - 1);
    let m = (n - 1) / every + 1;
    let points: Vec<usize> = (0..m * m).map(|k| (k / m * n + k % m) * every).collect();
    let ground = glb::Mesh {
        name: "Ground".into(),
        positions: points.iter().map(|&i| s.position(i, s.ground(i))).collect(),
        // Straight up: the picture of the normals holds the whole slope against level ground. So the
        // light shows every point of the pictures, not only those of the mesh.
        normals: vec![[0.0, 1.0, 0.0]; m * m],
        uvs: points.iter().map(|&i| [i % n, i / n].map(|v| ((v as f64 + 0.5) / n as f64) as f32)).collect(),
        triangles: (0..m - 1).flat_map(|y| (0..m - 1).map(move |x| y * m + x)).flat_map(|k| two_triangles(k as u32, m as u32)).collect(),
        material: glb::Material {
            color: [1.0; 4],
            rough: 1.0,
            picture: Some(png_of(n, Pixels::Color, &s.piece.colour.concat(), "Ground color")?),
            normals: Some(png_of(n, Pixels::Normal, &normals(s, false), "Normals")?),
            is_table: false,
        },
    };
    let mut meshes = vec![ground];
    meshes.extend(water_meshes(s));
    let mut bytes = Vec::new();
    glb::write(&mut bytes, &meshes).map_err(text)?;
    out.raw(&format!("{name}.glb"), &bytes)
}

impl Scene<'_> {
    /// A point for a mesh: x east, y up, z south, the middle of the piece at 0, 0.
    fn position(&self, i: usize, height_m: f64) -> [f32; 3] {
        let at = |k: usize| (k as f64 * self.spacing() - 0.5 * self.width_m) as f32;
        [at(i % self.n), height_m as f32, at(i / self.n)]
    }
}

/// The two triangles below and right of point `k` of a mesh `wide` points wide, seen from above.
fn two_triangles(k: u32, wide: u32) -> [u32; 6] {
    [k, k + wide, k + 1, k + 1, k + wide, k + wide + 1]
}

/// Sea and lakes as flat meshes. The sea only if there is any.
fn water_meshes(s: &Scene) -> Vec<glb::Mesh> {
    let look = || glb::Material { color: [0.02, 0.09, 0.14, 0.85], rough: 0.1, picture: None, normals: None, is_table: false };
    let mesh = |name: &str, positions: Vec<[f32; 3]>, triangles: Vec<u32>| glb::Mesh { name: name.into(), normals: vec![[0.0, 1.0, 0.0]; positions.len()], positions, uvs: Vec::new(), triangles, material: look() };
    let n = s.n;
    let mut out = Vec::new();
    if s.lowest_m < 0.0 {
        let corners = [0, n - 1, (n - 1) * n, n * n - 1].map(|i| s.position(i, 0.0));
        out.push(mesh("Sea", corners.to_vec(), two_triangles(0, 2).to_vec()));
    }
    let levels = s.lake_levels();
    let (mut number, mut positions, mut triangles) = (vec![u32::MAX; n * n], Vec::new(), Vec::new());
    for y in 0..n - 1 {
        for x in 0..n - 1 {
            let square = [(x, y), (x + 1, y), (x, y + 1), (x + 1, y + 1)].map(|(x, y)| y * n + x);
            if square.iter().any(|&i| levels[i].is_nan()) || !square.iter().any(|&i| s.piece.lake[i]) {
                continue;
            }
            let [a, b, c, d] = square.map(|i| {
                if number[i] == u32::MAX {
                    number[i] = positions.len() as u32;
                    positions.push(s.position(i, levels[i] as f64));
                }
                number[i]
            });
            triangles.extend([a, c, b, b, c, d]);
        }
    }
    out.push(mesh("Lakes", positions, triangles));
    out
}
