//! A small software renderer: triangles with a z-buffer, a sun with shadows and soft light from the sky.

use glam::{DVec2, Mat4, Vec2, Vec3, Vec4};
use rg_scenery::town::tile_at;
use rg_scenery::{kit, scene, Detail, Frame, Land, Model, Piece, Town, LEVEL};

pub struct Tri {
    pub at: [Vec3; 3],
    pub normal: Vec3,
    pub color: Vec3,
    pub alpha: f32,
    /// Nearer to the camera by this much when it comes to what hides what (covers on the ground).
    pub lift: f32,
}

pub struct Picture {
    pub wide: usize,
    pub high: usize,
    /// Kept twice as large and averaged at the end.
    color: Vec<Vec3>,
    depth: Vec<f32>,
}

const SUN: Vec3 = Vec3::new(-0.62, -0.42, 0.66);

fn linear(c: [u8; 4]) -> Vec3 {
    Vec3::new(c[0] as f32, c[1] as f32, c[2] as f32).map(|v| (v / 255.0) * (v / 255.0))
}

/// The color of a corner with the piece's tint mixed in.
pub fn tinted(c: [u8; 4], tint: [u8; 4]) -> Vec3 {
    linear(c).lerp(linear(tint), c[3] as f32 / 255.0)
}

fn fill(view: &Mat4, wide: usize, high: usize, tri: &[Vec3; 3], mut dot: impl FnMut(usize, usize, f32, Vec3)) {
    let p = tri.map(|q| *view * q.extend(1.0));
    if p.iter().any(|q| q.w < 0.5) {
        return;
    }
    let s = p.map(|q| Vec3::new((q.x / q.w * 0.5 + 0.5) * wide as f32, (0.5 - q.y / q.w * 0.5) * high as f32, q.z / q.w));
    let area = (s[1] - s[0]).truncate().perp_dot((s[2] - s[0]).truncate());
    if area.abs() < 1e-9 {
        return;
    }
    let lo = s[0].min(s[1]).min(s[2]).max(Vec3::ZERO);
    let hi = s[0].max(s[1]).max(s[2]);
    for y in lo.y as usize..(hi.y.max(0.0).ceil() as usize).min(high) {
        for x in lo.x as usize..(hi.x.max(0.0).ceil() as usize).min(wide) {
            let q = Vec2::new(x as f32 + 0.5, y as f32 + 0.5);
            let a = (s[1].truncate() - q).perp_dot(s[2].truncate() - q) / area;
            let b = (s[2].truncate() - q).perp_dot(s[0].truncate() - q) / area;
            let c = 1.0 - a - b;
            if a >= 0.0 && b >= 0.0 && c >= 0.0 {
                let w = Vec3::new(a / p[0].w, b / p[1].w, c / p[2].w);
                let w = w / (w.x + w.y + w.z);
                dot(x, y, a * s[0].z + b * s[1].z + c * s[2].z, tri[0] * w.x + tri[1] * w.y + tri[2] * w.z);
            }
        }
    }
}

// Views as right-handed matrices with depth 0..1.
fn look_at(eye: Vec3, target: Vec3, up: Vec3) -> Mat4 {
    let f = (target - eye).normalize();
    let s = f.cross(up).normalize();
    let u = s.cross(f);
    Mat4::from_cols(s.extend(0.0), u.extend(0.0), (-f).extend(0.0), eye.extend(1.0)).inverse()
}

fn perspective(angle: f32, aspect: f32, near: f32, far: f32) -> Mat4 {
    let h = 1.0 / (0.5 * angle).tan();
    let r = far / (near - far);
    Mat4::from_cols(Vec4::X * (h / aspect), Vec4::Y * h, Vec4::new(0.0, 0.0, r, -1.0), Vec4::new(0.0, 0.0, r * near, 0.0))
}

fn orthographic(half: f32, far: f32) -> Mat4 {
    Mat4::from_scale(Vec3::new(1.0 / half, 1.0 / half, -1.0 / far))
}

/// Looks at `target` from `distance` m away, `pitch` and `bearing` in degrees (0 looks north).
pub fn draw(tris: &[Tri], wide: usize, high: usize, target: Vec3, distance: f32, pitch: f32, bearing: f32) -> Picture {
    let (w2, h2) = (wide * 2, high * 2);
    let (p, b) = (pitch.to_radians(), bearing.to_radians());
    let rotate = Mat4::from_rotation_z(-b) * Mat4::from_rotation_x(-p);
    let eye = target + rotate.transform_vector3(Vec3::new(0.0, -distance, 0.0));
    let up = rotate.transform_vector3(Vec3::Z);
    let view = perspective(24f32.to_radians(), wide as f32 / high as f32, distance * 0.1, distance * 6.0) * look_at(eye, target, up);
    // The sun's view, for shadows.
    let sun = SUN.normalize();
    let reach = distance * 0.62;
    let n = 4096;
    let from_sun = orthographic(reach, 8.0 * reach) * look_at(target + sun * 4.0 * reach, target, Vec3::Z);
    let mut shadow = vec![1.0f32; n * n];
    for t in tris.iter().filter(|t| t.lift == 0.0) {
        fill(&from_sun, n, n, &t.at, |x, y, z, _| shadow[y * n + x] = shadow[y * n + x].min(z));
    }
    let mut out = Picture { wide, high, color: vec![Vec3::new(0.62, 0.72, 0.8); w2 * h2], depth: vec![1.0; w2 * h2] };
    let bias = 1.2 / (8.0 * reach);
    let haze = Vec3::new(0.56, 0.66, 0.76);
    for t in tris {
        let towards = eye - t.at[0];
        if t.lift == 0.0 && t.normal.dot(towards) < 0.0 {
            continue;
        }
        let light = t.normal.dot(sun).max(0.0);
        let sky = 0.5 + 0.5 * t.normal.z;
        fill(&view, w2, h2, &t.at, |x, y, z, p| {
            let k = y * w2 + x;
            if z - t.lift * 2e-5 > out.depth[k] {
                return;
            }
            let s = from_sun.project_point3(p + t.normal * 0.4);
            let (sx, sy) = ((s.x * 0.5 + 0.5) * n as f32, (0.5 - s.y * 0.5) * n as f32);
            let mut lit = 0.0;
            for (dx, dy) in [(-0.7, -0.7), (0.7, -0.7), (0.7, 0.7), (-0.7, 0.7)] {
                let (x, y) = (sx + dx, sy + dy);
                let free = x < 0.0 || y < 0.0 || x >= n as f32 || y >= n as f32 || shadow[y as usize * n + x as usize] + bias > s.z;
                lit += if free { 0.25 } else { 0.0 };
            }
            let c = t.color * (Vec3::new(1.32, 1.22, 1.02) * light * lit + Vec3::new(0.42, 0.48, 0.58) * (0.45 + 0.55 * sky));
            let far = 1.0 - (-(p - eye).length().max(distance * 0.6) / (distance * 9.0) + 0.06).exp().min(1.0);
            let c = c.lerp(haze, far);
            out.color[k] = out.color[k].lerp(c, t.alpha);
            if t.alpha > 0.5 {
                out.depth[k] = z.min(out.depth[k]);
            }
        });
    }
    out
}

impl Picture {
    pub fn save(&self, path: &str) {
        let (w2, mut bytes) = (self.wide * 2, Vec::with_capacity(self.wide * self.high * 3));
        for y in 0..self.high {
            for x in 0..self.wide {
                let at = |dx: usize, dy: usize| self.color[(y * 2 + dy) * w2 + x * 2 + dx].min(Vec3::ONE);
                let c = (at(0, 0) + at(1, 0) + at(0, 1) + at(1, 1)) * 0.25;
                bytes.extend(c.to_array().map(|v| (v.clamp(0.0, 1.0).sqrt() * 255.0) as u8));
            }
        }
        let file = std::io::BufWriter::new(std::fs::File::create(path).expect("the picture's file"));
        let mut png = png::Encoder::new(file, self.wide as u32, self.high as u32);
        png.set_color(png::ColorType::Rgb);
        png.set_depth(png::BitDepth::Eight);
        png.write_header().and_then(|mut w| w.write_image_data(&bytes)).expect("writing the picture");
        println!("{path}");
    }
}

/// A model where its piece says.
pub fn stand(tris: &mut Vec<Tri>, model: &Model, p: &Piece) {
    let turn = Mat4::from_rotation_z(p.turn);
    let size = Vec3::from(p.size);
    for t in model.indices.chunks(3) {
        let c = [0, 1, 2].map(|k| model.corners[t[k] as usize]);
        let at = c.map(|c| turn.transform_point3(Vec3::from(c.at) * size) + Vec3::new(p.at[0], p.at[1], p.ground_m));
        let normal = turn.transform_vector3(Vec3::from(c[0].normal) / size).normalize();
        tris.push(Tri { at, normal, color: tinted(c[0].color, p.tint), alpha: 1.0, lift: 0.0 });
    }
}

/// The scenes of all tiles up to `reach` m around the middle of `view`, in its metres. `tris` holds
/// the ground; what lies on it comes next, and last what stands.
pub fn add_scenes(tris: &mut Vec<Tri>, view: Frame, detail: Detail, land: &dyn Land, towns: &[&Town], reach: f64) {
    let models = kit::models();
    let k = (reach / 500.0).ceil() as i32;
    let mut tiles: Vec<_> = (-k..=k).flat_map(|y| (-k..=k).map(move |x| DVec2::new(x as f64, y as f64) * 500.0)).map(|p| tile_at(view.dir(p), LEVEL)).collect();
    tiles.sort();
    tiles.dedup();
    let (mut covers, mut stands) = (Vec::new(), Vec::new());
    for tile in tiles {
        let start = std::time::Instant::now();
        let scene = scene(tile, view.radius_m, detail, land, towns);
        let from = Frame::of_tile(tile, view.radius_m);
        let turn = from.east.dot(view.north).atan2(from.east.dot(view.east)) as f32;
        let here = |at: [f32; 2]| view.at(from.dir(DVec2::new(at[0] as f64, at[1] as f64))).as_vec2();
        let triangles = scene.pieces.iter().map(|p| models[p.model as usize].indices.len() / 3).sum::<usize>();
        println!("{tile:?}: {} pieces, {triangles} triangles, {} of covers, {:?}", scene.pieces.len(), scene.covers.len() / 3, start.elapsed());
        for p in &scene.pieces {
            let at = here(p.at);
            if at.abs().max_element() < reach as f32 {
                stand(&mut stands, &models[p.model as usize], &Piece { at: at.to_array(), turn: p.turn + turn, ..*p });
            }
        }
        for c in scene.covers.chunks(3) {
            let at = [0, 1, 2].map(|k| here(c[k].at).extend(c[k].ground_m + 0.05));
            if at[0].truncate().abs().max_element() < reach as f32 {
                let normal = (at[1] - at[0]).cross(at[2] - at[0]).normalize();
                let alpha = c.iter().map(|c| c.color[3] as f32).sum::<f32>() / 765.0;
                covers.push(Tri { at, normal, color: tinted([c[0].color[0], c[0].color[1], c[0].color[2], 0], [0; 4]), alpha, lift: 1.0 + c[0].above_m * 20.0 });
            }
        }
    }
    covers.sort_by(|a, b| a.lift.total_cmp(&b.lift));
    tris.extend(covers);
    tris.extend(stands);
}
