//! Ready-made shapes of the land, and small pictures to choose one by
//! (`docs/design/terrain-controls.md`). What the sliders do is in `rg_regional::shape`.

use crate::close_up::CloseUp;
use crate::layers::Layer;
use crate::World;
use rg_geo::DetMath;
use rg_regional::LandShape;
use rg_tectonics::util::par_map;

/// A name, what it is like, and the shape.
pub struct Preset {
    pub name: &'static str,
    pub hint: &'static str,
    pub shape: LandShape,
}

const NATURAL: LandShape = LandShape { layers: 0, blocks: 0, steps: 0, slopes: 0, valleys: 0, floors: 0, ice: 0, lowlands: 0 };

pub const PRESETS: [Preset; 7] = [
    Preset { name: "Natural", hint: "The land as it comes.", shape: NATURAL },
    Preset { name: "Alps", hint: "Sharp peaks over deep, broad valleys that glaciers dug.", shape: LandShape { slopes: 65, valleys: -25, floors: 45, ice: 80, ..NATURAL } },
    Preset { name: "Old worn hills", hint: "Low, rounded hills, as in mountains that have long stopped rising.", shape: LandShape { blocks: -50, slopes: -75, valleys: 40, floors: 30, ice: -70, ..NATURAL } },
    Preset { name: "Long ridges", hint: "Hard and soft rock side by side: ridge after ridge with valleys between.", shape: LandShape { layers: 100, blocks: -60, floors: 25, ..NATURAL } },
    Preset { name: "Canyon country", hint: "Flat hard layers: cliffs, ledges and table mountains.", shape: LandShape { layers: -60, steps: 100, valleys: -45, ice: -100, ..NATURAL } },
    Preset { name: "Badlands", hint: "Bare, soft ground cut up into countless gullies.", shape: LandShape { layers: -40, steps: 25, slopes: 45, valleys: 100, ice: -100, lowlands: 60, ..NATURAL } },
    Preset { name: "Basins and ranges", hint: "Broken into blocks: separate mountains with flat basins between.", shape: LandShape { layers: -40, blocks: 100, slopes: 20, floors: 60, ..NATURAL } },
];

/// A close-up from above in the colors of the Satellite layer, lit from the north-west, with its rivers
/// and lakes: RGBA8, `n × n`.
pub fn picture(c: &CloseUp, world: &World) -> Vec<u8> {
    let n = c.window.n;
    let colours = c.paint(world, Layer::Satellite, None);
    let relief = c.relief();
    // Slopes look flat from straight above, so there is a little more of them.
    const MORE: f64 = 1.6;
    let mut out = par_map(n * n, |i| {
        let [east, north, _, water] = relief[i].map(|v| v as f64);
        let light = if water > 0.0 {
            1.0
        } else {
            let (x, y) = (MORE * east, MORE * north);
            // Sun from the north-west, 40 degrees up, and some light from the sky.
            let sun = ((0.54 * x - 0.54 * y + 0.64) / (1.0 + x * x + y * y).sqrt()).max(0.0) / 0.64;
            0.32 + 0.68 * sun
        };
        let at = |k: usize| (colours[4 * i + k] as f64 * light).round().clamp(0.0, 255.0) as u8;
        [at(0), at(1), at(2), 255]
    });
    // Rivers as wide as they'd be seen: a pixel for the small ones that still show.
    for line in c.rivers() {
        for pair in line[1..line.len() - 1].windows(2) {
            let strong = ((pair[0].area_km2 as f64 / 60.0).log10_det() / 1.5).clamp(0.0, 0.85);
            let (Some(p), Some(q)) = (c.window.place(pair[0].dir), c.window.place(pair[1].dir)) else { continue };
            let parts = (2.0 * (q.0 - p.0).hypot_det(q.1 - p.1)).ceil().max(1.0);
            for k in 0..parts as usize {
                let t = k as f64 / parts;
                let (x, y) = ((p.0 + (q.0 - p.0) * t).round(), (p.1 + (q.1 - p.1) * t).round());
                if strong > 0.0 && c.window.contains((x, y)) {
                    let px = &mut out[y as usize * n + x as usize];
                    for (v, to) in px.iter_mut().zip([44.0, 74.0, 98.0]) {
                        // (Steps of a line overlap: never darker than the river.)
                        *v = (*v as f64 + (to - *v as f64) * strong).round() as u8;
                    }
                }
            }
        }
    }
    out.concat()
}
