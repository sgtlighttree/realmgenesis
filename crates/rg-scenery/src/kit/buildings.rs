//! Houses and everything else people build.

use super::builder::{shade, v, Builder, Color};
use crate::Model;
use glam::{Vec2, Vec3};

// Roofs take three quarters of the piece's tint.
const ROOF: Color = [168, 92, 62, 190];
const THATCH: Color = [188, 160, 104, 120];
const PLASTER: Color = [236, 224, 200, 0];
const OCHRE: Color = [226, 198, 150, 0];
const TIMBER: Color = [124, 90, 62, 0];
const PLANK: Color = [150, 116, 82, 0];
const STONE: Color = [184, 176, 160, 0];
const DARK_STONE: Color = [150, 143, 131, 0];
const MUD: Color = [222, 192, 148, 110];
const DOOR: Color = [92, 64, 46, 0];
const PANE: Color = super::builder::LIT;

fn model(name: &'static str, make: impl FnOnce(&mut Builder)) -> Model {
    let mut b = Builder::new(name);
    make(&mut b);
    b.0
}

fn w(x: f32, y: f32) -> Vec2 {
    Vec2::new(x, y)
}

fn chimney(b: &mut Builder, x: f32, y: f32, low: f32, top: f32) {
    b.block(v(x - 0.45, y - 0.45, low), v(x + 0.45, y + 0.45, top), DARK_STONE);
}


pub fn near() -> Vec<Model> {
    vec![
        model("Cottage", |b| {
            b.gabled(w(-3.6, -2.6), w(3.6, 2.6), 2.5, 5.6, true, PLASTER, THATCH);
            b.patch(0, 2.6, 0.4, 0.0, w(1.1, 1.9), DOOR);
            b.patch(0, 2.6, -2.0, 0.9, w(0.9, 0.9), PANE);
            b.patch(2, 2.6, 1.2, 0.9, w(0.9, 0.9), PANE);
            chimney(b, 2.2, 0.0, 4.2, 6.3);
        }),
        model("House", |b| {
            b.gabled(w(-4.6, -3.4), w(4.6, 3.4), 3.6, 7.4, true, PLASTER, ROOF);
            b.patch(0, 3.4, 0.0, 0.0, w(1.3, 2.1), DOOR);
            for x in [-2.9, 2.9] {
                b.patch(0, 3.4, x, 1.3, w(1.1, 1.2), PANE);
                b.patch(2, 3.4, x, 1.3, w(1.1, 1.2), PANE);
            }
            b.patch(1, 4.6, 0.0, 4.2, w(0.9, 1.1), PANE);
            b.patch(3, 4.6, 0.0, 4.2, w(0.9, 1.1), PANE);
            chimney(b, -3.0, 0.5, 5.8, 8.3);
        }),
        model("Hipped house", |b| {
            b.walls(v(-5.0, -4.0, -1.5), v(5.0, 4.0, 5.2), OCHRE);
            b.hip_roof(w(-5.0, -4.0), w(5.0, 4.0), 5.1, 8.2, 0.6, ROOF);
            b.patch(0, 4.0, 0.0, 0.0, w(1.5, 2.3), DOOR);
            for x in [-3.2, 0.0, 3.2] {
                b.patch(0, 4.0, x, 3.3, w(1.0, 1.2), PANE);
                b.patch(2, 4.0, x, 3.3, w(1.0, 1.2), PANE);
            }
            b.patch(1, 5.0, 0.0, 3.3, w(1.0, 1.2), PANE);
            b.patch(3, 5.0, 0.0, 3.3, w(1.0, 1.2), PANE);
            chimney(b, 2.4, 1.2, 6.4, 9.2);
        }),
        model("L-shaped house", |b| {
            b.gabled(w(-5.5, -4.5), w(5.5, 0.5), 3.5, 6.8, true, PLASTER, ROOF);
            b.gabled(w(0.9, 0.5), w(5.3, 5.5), 3.3, 6.2, false, PLASTER, shade(ROOF, 0.96));
            b.gable_roof(w(0.9, -2.0), w(5.3, 0.6), 3.3, 6.2, 0.45, false, PLASTER, shade(ROOF, 0.96));
            b.patch(0, 4.5, -1.0, 0.0, w(1.3, 2.1), DOOR);
            b.patch(0, 4.5, -3.8, 1.3, w(1.1, 1.2), PANE);
            b.patch(0, 4.5, 2.4, 1.3, w(1.1, 1.2), PANE);
            b.patch(1, 5.3, 3.0, 1.3, w(1.1, 1.2), PANE);
            chimney(b, -3.8, -2.4, 5.5, 7.8);
        }),
        model("Town house", |b| {
            // Gable to the street, the upper floors leaning out a little.
            b.walls(v(-2.9, -4.6, -1.5), v(2.9, 4.6, 3.0), shade(STONE, 1.05));
            b.walls(v(-3.05, -4.95, 3.0), v(3.05, 4.75, 7.0), PLASTER);
            b.gable_roof(w(-3.05, -4.95), w(3.05, 4.75), 7.0, 11.0, 0.35, false, PLASTER, ROOF);
            b.patch(0, 4.95, 0.0, 3.0, w(6.1, 0.3), TIMBER);
            b.patch(0, 4.95, 0.0, 6.75, w(6.1, 0.3), TIMBER);
            b.patch(0, 4.6, -1.2, 0.0, w(1.3, 2.2), DOOR);
            b.patch(0, 4.6, 1.2, 0.9, w(1.5, 1.3), PANE);
            for x in [-1.5, 1.5] {
                b.patch(0, 4.95, x, 4.3, w(1.1, 1.4), PANE);
            }
            b.patch(0, 4.95, 0.0, 7.7, w(0.9, 1.2), PANE);
            b.patch(2, 4.75, 0.0, 4.3, w(1.1, 1.4), PANE);
            chimney(b, 1.2, 2.2, 8.6, 11.6);
        }),
        model("Wide town house", |b| {
            b.walls(v(-4.2, -4.4, -1.5), v(4.2, 4.4, 3.2), OCHRE);
            b.walls(v(-4.35, -4.7, 3.2), v(4.35, 4.6, 6.4), shade(PLASTER, 0.97));
            b.gable_roof(w(-4.35, -4.7), w(4.35, 4.6), 6.4, 10.4, 0.4, true, PLASTER, ROOF);
            b.patch(0, 4.7, 0.0, 3.2, w(8.7, 0.3), TIMBER);
            b.patch(0, 4.4, 0.0, 0.0, w(1.6, 2.4), DOOR);
            for x in [-2.8, 2.8] {
                b.patch(0, 4.4, x, 0.9, w(1.5, 1.3), PANE);
                b.patch(2, 4.6, x, 4.1, w(1.1, 1.3), PANE);
            }
            for x in [-2.9, 0.0, 2.9] {
                b.patch(0, 4.7, x, 4.1, w(1.1, 1.3), PANE);
            }
            chimney(b, 3.0, 0.8, 8.4, 11.2);
        }),
        model("Flat house", |b| {
            b.walls(v(-4.2, -3.8, -1.5), v(4.2, 3.8, 3.7), MUD);
            b.lid(v(-4.2, -3.8, 0.0), v(4.2, 3.8, 3.7), shade(MUD, 1.08));
            // The parapet, seen from above as a brighter rim with a sunken roof.
            b.lid(v(-3.8, -3.4, 0.0), v(3.8, 3.4, 3.74), shade(MUD, 0.86));
            b.block(v(0.8, 0.4, 3.7), v(3.8, 3.4, 6.0), shade(MUD, 1.03));
            b.patch(0, 3.8, -1.0, 0.0, w(1.2, 2.1), DOOR);
            b.patch(0, 3.8, 2.0, 1.8, w(0.7, 0.9), PANE);
            b.patch(1, 4.2, 0.0, 1.8, w(0.7, 0.9), PANE);
            b.patch(3, 4.2, 0.0, 1.8, w(0.7, 0.9), PANE);
        }),
        model("Tall flat house", |b| {
            b.walls(v(-3.6, -4.2, -1.5), v(3.6, 4.2, 6.6), MUD);
            b.lid(v(-3.6, -4.2, 0.0), v(3.6, 4.2, 6.6), shade(MUD, 1.08));
            b.lid(v(-3.2, -3.8, 0.0), v(3.2, 3.8, 6.64), shade(MUD, 0.86));
            b.block(v(-3.2, 1.0, 6.6), v(0.2, 3.8, 9.0), shade(MUD, 1.03));
            b.patch(0, 4.2, 0.6, 0.0, w(1.3, 2.2), DOOR);
            for x in [-1.9, 0.0, 1.9] {
                b.patch(0, 4.2, x, 4.4, w(0.7, 1.1), PANE);
                b.patch(2, 4.2, x, 4.4, w(0.7, 1.1), PANE);
            }
            b.patch(1, 3.6, 0.0, 4.4, w(0.7, 1.1), PANE);
            b.patch(3, 3.6, 0.0, 4.4, w(0.7, 1.1), PANE);
        }),
        model("Round hut", |b| {
            b.drum(v(0.0, 0.0, -1.0), 2.5, 2.5, 3.1, 9, false, [206, 176, 136, 0]);
            b.cone(v(0.0, 0.0, 1.8), 3.3, 3.5, 9, THATCH);
            b.patch(0, 2.45, 0.0, 0.0, w(1.0, 1.7), DOOR);
        }),
        model("Longhouse", |b| {
            b.gabled(w(-10.0, -3.2), w(10.0, 3.2), 2.3, 6.4, true, PLANK, THATCH);
            b.patch(0, 3.2, 0.0, 0.0, w(1.8, 2.0), DOOR);
            b.patch(1, 10.0, 0.0, 0.0, w(1.6, 2.1), DOOR);
            b.patch(3, 10.0, 0.0, 0.0, w(1.6, 2.1), DOOR);
            // Crossed beams on the gables.
            for x in [-10.4, 10.4] {
                b.stick(v(x, -0.9, 5.4), v(x, 0.7, 7.5), 0.14, 0.1, TIMBER);
                b.stick(v(x, 0.9, 5.4), v(x, -0.7, 7.5), 0.14, 0.1, TIMBER);
            }
        }),
        model("Tower", |b| {
            b.drum(v(0.0, 0.0, -2.0), 3.6, 3.1, 17.0, 10, false, STONE);
            b.drum(v(0.0, 0.0, 14.6), 3.7, 3.8, 1.8, 10, false, shade(STONE, 1.06));
            b.cone(v(0.0, 0.0, 16.2), 4.2, 6.2, 10, ROOF);
            b.patch(0, 3.45, 0.0, 0.0, w(1.3, 2.3), DOOR);
            for side in 0..4 {
                b.patch(side, 3.1, 0.0, 9.5, w(0.6, 1.6), PANE);
            }
        }),
        model("Keep", |b| {
            b.block(v(-8.0, -7.0, -3.0), v(8.0, 7.0, 15.0), STONE);
            b.lid(v(-7.3, -6.3, 0.0), v(7.3, 6.3, 15.05), DARK_STONE);
            for (x, y) in [(-8.0, -7.0), (8.0, -7.0), (8.0, 7.0), (-8.0, 7.0)] {
                b.drum(v(x, y, -3.0), 2.9, 2.6, 22.0, 7, false, shade(STONE, 1.04));
                b.cone(v(x, y, 19.0), 3.3, 5.2, 7, ROOF);
            }
            b.block(v(-3.0, -2.6, 15.0), v(3.0, 2.6, 21.0), shade(STONE, 0.97));
            b.hip_roof(w(-3.0, -2.6), w(3.0, 2.6), 21.0, 25.0, 0.5, ROOF);
            b.patch(0, 7.0, 0.0, 0.0, w(2.8, 3.8), DOOR);
            for x in [-3.5, 0.0, 3.5] {
                b.patch(0, 7.0, x, 9.5, w(0.9, 2.0), PANE);
                b.patch(2, 7.0, x, 9.5, w(0.9, 2.0), PANE);
            }
        }),
        model("Church", |b| {
            // Tower in front, nave behind, a small choir at the end.
            b.gabled(w(-4.6, -5.0), w(4.6, 12.0), 7.5, 13.5, false, shade(PLASTER, 1.02), ROOF);
            b.gabled(w(-3.0, 12.0), w(3.0, 16.0), 5.5, 9.5, false, shade(PLASTER, 0.98), ROOF);
            b.gabled(w(-9.0, 2.5), w(9.0, 8.5), 6.8, 11.5, true, PLASTER, ROOF);
            b.walls(v(-2.9, -10.6, -2.0), v(2.9, -4.8, 17.0), STONE);
            b.hip_roof(w(-2.9, -10.6), w(2.9, -4.8), 17.0, 30.0, 0.35, ROOF);
            b.patch(0, 10.6, 0.0, 0.0, w(2.0, 3.4), DOOR);
            b.patch(0, 10.6, 0.0, 12.6, w(1.4, 2.6), PANE);
            b.patch(1, 2.9, -7.7, 12.6, w(1.4, 2.6), PANE);
            b.patch(3, 2.9, 7.7, 12.6, w(1.4, 2.6), PANE);
            for y in [-2.5, 0.3, 10.3] {
                b.patch(1, 4.6, y, 2.6, w(1.0, 3.4), PANE);
                b.patch(3, 4.6, -y, 2.6, w(1.0, 3.4), PANE);
            }
        }),
        model("Temple", |b| {
            // A domed hall on steps, four small towers.
            b.block(v(-10.0, -10.0, -2.0), v(10.0, 10.0, 1.2), shade(STONE, 1.05));
            b.block(v(-7.5, -7.5, 1.2), v(7.5, 7.5, 8.5), [238, 226, 200, 0]);
            b.drum(v(0.0, 0.0, 8.5), 5.6, 5.6, 2.2, 10, false, shade(PLASTER, 0.96));
            let dome = [104, 150, 148, 150];
            b.drum(v(0.0, 0.0, 10.7), 5.9, 5.0, 2.8, 10, false, shade(dome, 0.94));
            b.drum(v(0.0, 0.0, 13.5), 5.0, 2.9, 2.2, 10, false, dome);
            b.cone(v(0.0, 0.0, 15.7), 3.1, 2.4, 10, shade(dome, 1.12));
            for (x, y) in [(-8.6, -8.6), (8.6, -8.6), (8.6, 8.6), (-8.6, 8.6)] {
                b.drum(v(x, y, 1.2), 0.95, 0.75, 14.0, 5, false, shade(PLASTER, 1.02));
                b.cone(v(x, y, 15.2), 1.15, 2.6, 5, dome);
            }
            b.patch(0, 7.5, 0.0, 1.2, w(2.8, 4.6), DOOR);
            for x in [-4.6, 4.6] {
                b.patch(0, 7.5, x, 3.0, w(1.2, 3.0), PANE);
            }
        }),
        model("Market hall", |b| {
            for x in [-6.6, -2.2, 2.2, 6.6] {
                for y in [-4.0, 4.0] {
                    b.walls(v(x - 0.4, y - 0.4, -1.5), v(x + 0.4, y + 0.4, 3.6), STONE);
                }
            }
            b.walls(v(-7.0, -4.4, 3.5), v(7.0, 4.4, 6.4), PLASTER);
            b.hip_roof(w(-7.0, -4.4), w(7.0, 4.4), 6.4, 11.0, 0.7, ROOF);
            b.walls(v(-1.1, -1.1, 9.0), v(1.1, 1.1, 12.6), shade(PLASTER, 0.97));
            b.hip_roof(w(-1.1, -1.1), w(1.1, 1.1), 12.6, 16.2, 0.3, ROOF);
            for x in [-4.5, -1.5, 1.5, 4.5] {
                b.patch(0, 4.4, x, 4.3, w(1.2, 1.4), PANE);
                b.patch(2, 4.4, x, 4.3, w(1.2, 1.4), PANE);
            }
        }),
        model("Windmill", |b| {
            b.drum(v(0.0, 0.0, -1.5), 3.5, 2.3, 11.0, 8, false, shade(PLASTER, 1.02));
            b.cone(v(0.0, 0.0, 9.4), 2.7, 2.8, 8, ROOF);
            b.patch(0, 3.2, 0.0, 0.0, w(1.2, 2.1), DOOR);
            let hub = v(0.0, -3.1, 9.6);
            b.stick(v(0.0, -1.0, 9.6), hub, 0.3, 0.3, TIMBER);
            for k in 0..4 {
                let (x, z) = [(0.5, 0.87), (-0.87, 0.5), (-0.5, -0.87), (0.87, -0.5)][k];
                let (out, side) = (v(x, 0.0, z), v(-z, 0.0, x));
                let (a, c) = (hub + out * 1.0, hub + out * 6.6);
                let sail = [242, 234, 214, 0];
                b.face(&[a + side * 0.15, c + side * 0.15, c + side * 1.6, a + side * 1.6].map(|p| p - Vec3::Y * 0.02), sail);
                b.face(&[a + side * 1.6, c + side * 1.6, c + side * 0.15, a + side * 0.15], shade(sail, 0.9));
                b.stick(hub, c, 0.14, 0.09, TIMBER);
            }
        }),
        model("Watermill", |b| {
            b.gabled(w(-4.5, -3.5), w(4.5, 3.5), 4.2, 8.2, true, STONE, ROOF);
            b.patch(0, 3.5, 0.0, 0.0, w(1.3, 2.1), DOOR);
            b.patch(0, 3.5, 2.8, 1.8, w(1.0, 1.1), PANE);
            // The wheel on the west side.
            let at = |k: u32, x: f32, r: f32| {
                use rg_geo::DetMath;
                let (s, c) = (k as f64 / 10.0 * std::f64::consts::TAU).sin_cos_det();
                v(x, c as f32 * r, 1.4 + s as f32 * r)
            };
            for k in 0..10 {
                b.face(&[at(k, -6.3, 2.6), at(k, -5.0, 2.6), at(k + 1, -5.0, 2.6), at(k + 1, -6.3, 2.6)], if k % 2 == 0 { PLANK } else { TIMBER });
                b.face(&[at(k, -6.3, 2.6), at(k + 1, -6.3, 2.6), v(-6.3, 0.0, 1.4)], if k % 2 == 0 { TIMBER } else { PLANK });
            }
        }),
        model("Barn", |b| {
            b.gabled(w(-6.5, -4.0), w(6.5, 4.0), 3.6, 8.0, true, [158, 104, 74, 0], [150, 122, 88, 120]);
            b.patch(0, 4.0, 0.0, 0.0, w(3.2, 3.2), DOOR);
            b.patch(2, 4.0, 0.0, 0.0, w(3.2, 3.2), DOOR);
            b.patch(1, 6.5, 0.0, 4.4, w(1.4, 1.4), DOOR);
        }),
        model("Granary", |b| {
            for (x, y) in [(-1.7, -1.7), (1.7, -1.7), (1.7, 1.7), (-1.7, 1.7)] {
                b.walls(v(x - 0.25, y - 0.25, -1.0), v(x + 0.25, y + 0.25, 1.1), DARK_STONE);
            }
            b.walls(v(-2.2, -2.2, 1.0), v(2.2, 2.2, 3.6), PLANK);
            b.hip_roof(w(-2.2, -2.2), w(2.2, 2.2), 3.6, 6.4, 0.6, THATCH);
            b.patch(0, 2.2, 0.0, 1.3, w(1.0, 1.7), DOOR);
        }),
        model("Well", |b| {
            b.drum(v(0.0, 0.0, -0.5), 1.15, 1.1, 1.5, 8, true, STONE);
            b.drum(v(0.0, 0.0, 0.52), 0.8, 0.8, 0.5, 8, true, [70, 96, 112, 0]);
            for x in [-0.95, 0.95] {
                b.stick(v(x, 0.0, 0.6), v(x, 0.0, 2.5), 0.1, 0.1, TIMBER);
            }
            b.gable_roof(w(-1.2, -0.8), w(1.2, 0.8), 2.4, 3.2, 0.2, true, TIMBER, ROOF);
        }),
        model("Wall", |b| {
            // One metre of wall along x, to be stretched; the walk behind the battlements is darker.
            b.walls(v(-0.5, -1.1, -6.0), v(0.5, 1.1, 6.6), STONE);
            b.lid(v(-0.5, -1.1, 0.0), v(0.5, 1.1, 6.6), DARK_STONE);
            b.block(v(-0.5, -1.35, 6.2), v(0.5, -0.85, 7.9), shade(STONE, 1.07));
        }),
        model("Gate", |b| {
            for x in [-5.4, 5.4] {
                b.walls(v(x - 2.4, -2.8, -4.0), v(x + 2.4, 2.8, 11.0), STONE);
                b.hip_roof(w(x - 2.4, -2.8), w(x + 2.4, 2.8), 11.0, 15.0, 0.4, ROOF);
                b.patch(0, 2.8, x, 6.5, w(0.7, 1.6), PANE);
                b.patch(2, 2.8, -x, 6.5, w(0.7, 1.6), PANE);
            }
            b.block(v(-3.1, -1.8, 5.2), v(3.1, 1.8, 8.6), shade(STONE, 1.05));
            b.face(&[v(-3.1, 1.8, 5.2), v(3.1, 1.8, 5.2), v(3.1, -1.8, 5.2), v(-3.1, -1.8, 5.2)], DARK_STONE);
        }),
        model("Wall tower", |b| {
            b.drum(v(0.0, 0.0, -6.0), 3.1, 2.8, 16.0, 8, false, shade(STONE, 1.03));
            b.drum(v(0.0, 0.0, 9.6), 3.3, 3.3, 1.5, 8, true, shade(STONE, 1.08));
            b.cone(v(0.0, 0.0, 11.1), 3.1, 3.8, 8, ROOF);
        }),
        model("Bridge", |b| {
            // Ten metres along x, seven wide, with two arches' worth of piers.
            b.block(v(-5.0, -2.6, 0.5), v(5.0, 2.6, 1.3), shade(STONE, 0.98));
            b.face(&[v(-5.0, 2.6, 0.5), v(5.0, 2.6, 0.5), v(5.0, -2.6, 0.5), v(-5.0, -2.6, 0.5)], DARK_STONE);
            for y in [-2.6, 2.6] {
                b.block(v(-5.0, y - 0.25, 0.9), v(5.0, y + 0.25, 2.2), shade(STONE, 1.06));
            }
            b.walls(v(-1.3, -2.9, -6.0), v(1.3, 2.9, 0.6), DARK_STONE);
        }),
        model("Pier", |b| {
            // Ten metres along y, out from the shore, on posts.
            b.block(v(-1.5, -5.0, 0.9), v(1.5, 5.0, 1.25), PLANK);
            for y in [-4.0, 0.0, 4.0] {
                for x in [-1.5, 1.5] {
                    b.walls(v(x - 0.18, y - 0.18, -5.0), v(x + 0.18, y + 0.18, 2.0), TIMBER);
                }
            }
        }),
        model("Boat", |b| {
            let hull = [132, 92, 62, 0];
            let (l, h) = (4.6, 1.1);
            let side = |s: f32| [v(-l * 0.8, s * 1.1, h), v(l * 0.45, s * 1.35, h), v(l, 0.0, h + 0.5), v(l * 0.7, 0.0, -0.3), v(-l * 0.7, s * 0.6, -0.3)];
            let (r, p) = (side(-1.0), side(1.0));
            for k in 0..3 {
                b.face(&[r[4], r[3 - k], r[2 - k]], hull);
                b.face(&[p[4], p[2 - k], p[3 - k]], hull);
            }
            b.face(&[p[4], r[4], r[0], p[0]], hull);
            b.face(&[r[0], r[1], v(l * 0.9, 0.0, h), p[1], p[0]].map(|q| q - Vec3::Z * 0.25), PLANK);
            b.stick(v(0.4, 0.0, 0.4), v(0.4, 0.0, 7.4), 0.13, 0.08, TIMBER);
            let sail = [240, 230, 206, 120];
            b.face(&[v(0.2, 0.1, 1.9), v(-3.6, 0.5, 2.0), v(0.3, 0.1, 7.0)], shade(sail, 0.94));
            b.face(&[v(-3.6, 0.45, 2.0), v(0.2, 0.05, 1.9), v(0.3, 0.05, 7.0)], sail);
        }),
        model("Fence", |b| {
            // One metre of it along x, to be stretched.
            for z in [0.5, 1.0] {
                b.walls(v(-0.5, -0.06, z), v(0.5, 0.06, z + 0.16), PLANK);
            }
            b.walls(v(-0.06, -0.1, -0.5), v(0.06, 0.1, 1.35), TIMBER);
        }),
        model("Hedge", |b| {
            // One metre along x, to be stretched.
            let c = [92, 120, 62, 170];
            let (lo, hi) = (v(-0.5, -0.9, -0.6), v(0.5, 0.9, 1.1));
            b.walls(lo, hi, shade(c, 0.88));
            b.face(&[v(-0.5, -0.9, 1.1), v(0.5, -0.9, 1.1), v(0.5, 0.0, 1.8), v(-0.5, 0.0, 1.8)], c);
            b.face(&[v(0.5, 0.9, 1.1), v(-0.5, 0.9, 1.1), v(-0.5, 0.0, 1.8), v(0.5, 0.0, 1.8)], c);
        }),
        model("Haystack", |b| {
            b.drum(v(0.0, 0.0, -0.3), 1.35, 1.6, 1.7, 7, false, [214, 182, 104, 0]);
            b.cone(v(0.0, 0.0, 1.4), 1.6, 1.9, 7, [226, 196, 118, 0]);
        }),
        model("Stall", |b| {
            b.block(v(-1.4, -0.9, 0.0), v(1.4, 0.1, 1.0), PLANK);
            for (x, y) in [(-1.5, -1.0), (1.5, -1.0), (1.5, 1.0), (-1.5, 1.0)] {
                b.stick(v(x, y, 0.0), v(x, y, 2.3), 0.07, 0.07, TIMBER);
            }
            b.gable_roof(w(-1.6, -1.1), w(1.6, 1.1), 2.2, 3.0, 0.2, true, [232, 220, 196, 220], [232, 220, 196, 220]);
        }),
        model("Crag", |b| {
            // A rock with a flat top 9 m up, for a castle; about 78 m across at its foot.
            const SIDES: u32 = 13;
            let ring = |k: u32, r: f32, z: f32, lump: f32| {
                use rg_geo::DetMath;
                let k = k % SIDES;
                let (s, c) = (k as f64 / SIDES as f64 * std::f64::consts::TAU).sin_cos_det();
                let r = r * (1.0 + lump * ((k * 5 % 7) as f32 / 3.0 - 1.0));
                v(c as f32 * r, s as f32 * r, z + 2.0 * lump * ((k * 3 % 5) as f32 - 2.0))
            };
            let (rock, grass) = ([140, 134, 122, 0], [128, 138, 88, 0]);
            for k in 0..SIDES {
                let rows = [(38.0, -5.5, 0.03), (36.0, 3.0, 0.06), (33.5, 9.0, 0.0)];
                for (n, w) in rows.windows(2).enumerate() {
                    let at = |k, (r, z, l): (f32, f32, f32)| ring(k, r, z, l);
                    let c = if n == 0 { shade([122, 126, 92, 0], 0.94 + 0.03 * (k % 4) as f32) } else { shade(rock, 0.9 + 0.06 * (k * 5 % 4) as f32) };
                    b.face(&[at(k, w[0]), at(k + 1, w[0]), at(k + 1, w[1])], c);
                    b.face(&[at(k, w[0]), at(k + 1, w[1]), at(k, w[1])], shade(c, 1.05));
                }
            }
            let top: Vec<Vec3> = (0..SIDES).map(|k| ring(k, 33.5, 9.0, 0.0)).collect();
            b.face(&top, grass);
        }),
    ]
}

/// Parts of a town from far away: a block of 36 × 30 m, with houses around its yards. No two roofs beside
/// each other are as dark or as high, or ridges run the same way for long: then it would look like stripes.
pub fn far() -> Vec<Model> {
    vec![
        model("Far houses", |b| {
            let wall = shade(PLASTER, 0.97);
            for (x0, y0, x1, y1, ridge, along_x, light) in [
                (-18.0, -15.0, -9.5, -6.5, 10.0, true, 0.84), (-9.5, -15.0, -3.5, -4.0, 9.2, false, 1.08), (-3.0, -14.5, 6.5, -6.5, 10.8, true, 0.94), (7.0, -15.0, 13.0, -5.0, 9.0, false, 1.14),
                (-17.5, 2.0, -10.0, 15.0, 9.4, false, 1.02), (-9.5, 7.0, 0.5, 15.0, 8.4, true, 0.88), (1.5, 3.5, 7.5, 14.5, 10.2, false, 1.1), (8.0, 6.5, 18.0, 15.0, 9.0, true, 0.8),
            ] {
                b.gabled(w(x0, y0), w(x1, y1), ridge - 4.0, ridge, along_x, wall, shade(ROOF, light));
            }
        }),
        model("Far flat houses", |b| {
            for (x0, y0, x1, y1, h, s) in [
                (-17.0, -12.0, -7.5, -2.5, 4.0, 1.0), (-7.3, -12.0, 2.0, -4.0, 6.4, 1.05), (2.3, -12.0, 9.0, -3.0, 3.8, 0.96), (9.2, -12.0, 17.0, -2.0, 5.2, 1.02),
                (-17.0, 2.0, -9.0, 12.0, 6.6, 0.98), (-8.8, 4.0, 0.0, 12.0, 4.0, 1.04), (0.3, 3.5, 7.5, 12.0, 4.4, 1.0), (7.8, 2.5, 17.0, 12.0, 6.0, 0.95),
            ] {
                b.block(v(x0, y0, -1.5), v(x1, y1, h), shade(MUD, s));
            }
        }),
    ]
}
