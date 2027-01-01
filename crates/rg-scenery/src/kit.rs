//! The models, built in code. (Two to begin with; the numbers are only there to be drawn.)

use crate::{Corner, Model};
use glam::Vec3;

/// In the order of [`crate::Piece::model`].
pub fn models() -> Vec<Model> {
    let mut house = Builder::new("House");
    house.block(Vec3::new(-4.0, -3.0, 0.0), Vec3::new(4.0, 3.0, 4.0), [226, 214, 190, 0]);
    let (a, b, c, d) = (Vec3::new(-4.3, -3.4, 4.0), Vec3::new(4.3, -3.4, 4.0), Vec3::new(4.3, 3.4, 4.0), Vec3::new(-4.3, 3.4, 4.0));
    let (e, f) = (Vec3::new(-4.3, 0.0, 7.2), Vec3::new(4.3, 0.0, 7.2));
    let roof = [150, 82, 58, 200];
    house.face(&[a, b, f, e], roof);
    house.face(&[c, d, e, f], roof);
    house.face(&[b, c, f], roof);
    house.face(&[d, a, e], roof);
    let mut tree = Builder::new("Fir");
    tree.cone(Vec3::new(0.0, 0.0, 1.0), 2.2, 8.0, 6, [58, 92, 58, 200]);
    vec![house.0, tree.0]
}

/// Puts a model together from flat faces.
pub struct Builder(pub Model);

impl Builder {
    pub fn new(name: &'static str) -> Self {
        Self(Model { name, corners: Vec::new(), indices: Vec::new() })
    }

    /// A flat face, its corners counter-clockwise seen from outside.
    pub fn face(&mut self, points: &[Vec3], color: [u8; 4]) {
        let normal = (points[1] - points[0]).cross(points[2] - points[0]).normalize().to_array();
        let first = self.0.corners.len() as u32;
        self.0.corners.extend(points.iter().map(|p| Corner { at: p.to_array(), normal, color }));
        self.0.indices.extend((1..points.len() as u32 - 1).flat_map(|k| [first, first + k, first + k + 1]));
    }

    /// Without its floor: nobody sees it.
    pub fn block(&mut self, lo: Vec3, hi: Vec3, color: [u8; 4]) {
        let p = |x: bool, y: bool, z: bool| Vec3::new(if x { hi.x } else { lo.x }, if y { hi.y } else { lo.y }, if z { hi.z } else { lo.z });
        self.face(&[p(false, false, false), p(true, false, false), p(true, false, true), p(false, false, true)], color);
        self.face(&[p(true, false, false), p(true, true, false), p(true, true, true), p(true, false, true)], color);
        self.face(&[p(true, true, false), p(false, true, false), p(false, true, true), p(true, true, true)], color);
        self.face(&[p(false, true, false), p(false, false, false), p(false, false, true), p(false, true, true)], color);
        self.face(&[p(false, false, true), p(true, false, true), p(true, true, true), p(false, true, true)], color);
    }

    pub fn cone(&mut self, foot: Vec3, radius: f32, height: f32, sides: u32, color: [u8; 4]) {
        let rim = |k: u32| {
            let (s, c) = libm_sin_cos(k as f32 / sides as f32 * std::f32::consts::TAU);
            foot + Vec3::new(c * radius, s * radius, 0.0)
        };
        for k in 0..sides {
            self.face(&[rim(k), rim(k + 1), foot + Vec3::Z * height], color);
        }
    }
}

fn libm_sin_cos(a: f32) -> (f32, f32) {
    use rg_geo::DetMath;
    let (s, c) = (a as f64).sin_cos_det();
    (s as f32, c as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn models_are_sound() {
        for m in models() {
            assert!(!m.indices.is_empty() && m.indices.len() % 3 == 0 && m.indices.iter().all(|&i| (i as usize) < m.corners.len()), "{}", m.name);
            // Normals point away from the middle, so faces are the right way round.
            let middle = m.corners.iter().map(|c| Vec3::from(c.at)).sum::<Vec3>() / m.corners.len() as f32;
            let outside = m.corners.iter().filter(|c| (Vec3::from(c.at) - middle).dot(c.normal.into()) > 0.0).count();
            assert!(outside * 10 > m.corners.len() * 8, "{}: {outside} of {}", m.name, m.corners.len());
            assert!(m.corners.iter().all(|c| c.at[2] >= -3.0), "{} is under the ground", m.name);
        }
    }
}
