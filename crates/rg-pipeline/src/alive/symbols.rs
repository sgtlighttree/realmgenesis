//! The map symbols of landmarks, for the app and the exported maps. Drawn by hand as points, so
//! they need no icon font.

use super::LandmarkKind;

/// One stroke or filled shape. Points from -1 to 1, y down.
#[derive(Debug)]
pub enum Part {
    Line(&'static [[f32; 2]]),
    /// Convex: that is all egui can fill.
    Fill(&'static [[f32; 2]]),
}

use Part::{Fill, Line};

/// Cut top, with a plume.
const VOLCANO: &[Part] = &[Fill(&[[-1.0, 0.8], [-0.3, -0.35], [0.3, -0.35], [1.0, 0.8]]), Line(&[[0.0, -0.45], [-0.15, -0.7], [0.15, -0.85], [0.0, -1.1]])];
const HOT_SPRING: &[Part] = &[
    Line(&[[-0.9, 0.5], [-0.5, 0.85], [0.5, 0.85], [0.9, 0.5]]),
    Line(&[[-0.45, 0.35], [-0.6, 0.0], [-0.35, -0.3], [-0.5, -0.65]]),
    Line(&[[0.05, 0.35], [-0.1, -0.05], [0.15, -0.45], [0.0, -0.9]]),
    Line(&[[0.55, 0.35], [0.4, 0.0], [0.65, -0.3], [0.5, -0.65]]),
];
const WATERFALL: &[Part] = &[
    Line(&[[-1.0, -0.75], [-0.35, -0.75], [-0.25, 0.55]]),
    Line(&[[-0.35, -0.75], [0.1, -0.7], [0.2, 0.55]]),
    Line(&[[0.1, -0.7], [0.5, -0.6], [0.65, 0.55]]),
    Line(&[[-0.6, 0.85], [1.0, 0.85]]),
];
const GORGE: &[Part] = &[Line(&[[-1.0, -0.75], [-0.45, -0.7], [-0.2, 0.75], [0.2, 0.75], [0.45, -0.7], [1.0, -0.75]])];
/// The usual sign for a pass: )(
const PASS: &[Part] = &[Line(&[[-0.8, -0.85], [-0.35, -0.35], [-0.35, 0.35], [-0.8, 0.85]]), Line(&[[0.8, -0.85], [0.35, -0.35], [0.35, 0.35], [0.8, 0.85]])];
const BRIDGE: &[Part] = &[Line(&[[-1.0, -0.7], [-0.6, -0.3], [0.6, -0.3], [1.0, -0.7]]), Line(&[[-1.0, 0.7], [-0.6, 0.3], [0.6, 0.3], [1.0, 0.7]])];
const FERRY: &[Part] = &[Fill(&[[-1.0, 0.2], [1.0, 0.2], [0.6, 0.8], [-0.6, 0.8]]), Fill(&[[-0.05, -0.95], [0.65, 0.0], [-0.05, 0.0]]), Line(&[[-0.05, 0.2], [-0.05, -0.95]])];
const LIGHTHOUSE: &[Part] = &[
    Fill(&[[-0.4, 0.95], [-0.22, -0.35], [0.22, -0.35], [0.4, 0.95]]),
    Fill(&[[-0.2, -0.5], [-0.2, -0.85], [0.2, -0.85], [0.2, -0.5]]),
    Line(&[[-0.45, -0.7], [-1.0, -0.95]]),
    Line(&[[0.45, -0.7], [1.0, -0.95]]),
];
const CASTLE: &[Part] = &[
    Fill(&[[-0.85, 0.8], [-0.85, -0.3], [0.85, -0.3], [0.85, 0.8]]),
    Fill(&[[-0.85, -0.3], [-0.85, -0.8], [-0.45, -0.8], [-0.45, -0.3]]),
    Fill(&[[-0.2, -0.3], [-0.2, -0.8], [0.2, -0.8], [0.2, -0.3]]),
    Fill(&[[0.45, -0.3], [0.45, -0.8], [0.85, -0.8], [0.85, -0.3]]),
];
const RUIN: &[Part] = &[Line(&[[-1.0, 0.8], [1.0, 0.8]]), Line(&[[-0.65, 0.8], [-0.65, -0.8]]), Line(&[[0.0, 0.8], [0.0, -0.1]]), Line(&[[0.65, 0.8], [0.65, 0.3]]), Line(&[[-0.95, -0.8], [-0.35, -0.8]])];
const TEMPLE: &[Part] = &[
    Fill(&[[-1.0, -0.3], [0.0, -0.95], [1.0, -0.3]]),
    Line(&[[-0.7, -0.3], [-0.7, 0.75]]),
    Line(&[[0.0, -0.3], [0.0, 0.75]]),
    Line(&[[0.7, -0.3], [0.7, 0.75]]),
    Line(&[[-1.0, 0.8], [1.0, 0.8]]),
];
/// Crossed swords, points up.
const BATTLEFIELD: &[Part] = &[Line(&[[-0.8, 0.85], [0.8, -0.85]]), Line(&[[0.8, 0.85], [-0.8, -0.85]]), Line(&[[-0.75, 0.25], [-0.2, 0.75]]), Line(&[[0.75, 0.25], [0.2, 0.75]])];
/// Crossed hammers.
const MINE: &[Part] = &[Line(&[[-0.75, 0.85], [0.5, -0.5]]), Line(&[[0.75, 0.85], [-0.5, -0.5]]), Line(&[[0.15, -0.85], [0.85, -0.15]]), Line(&[[-0.15, -0.85], [-0.85, -0.15]])];
const OTHER: &[Part] = &[Fill(&[[0.0, -0.8], [0.7, 0.0], [0.0, 0.8], [-0.7, 0.0]])];

pub fn symbol(kind: LandmarkKind) -> &'static [Part] {
    match kind {
        LandmarkKind::Volcano => VOLCANO,
        LandmarkKind::HotSpring => HOT_SPRING,
        LandmarkKind::Waterfall => WATERFALL,
        LandmarkKind::Gorge => GORGE,
        LandmarkKind::Pass => PASS,
        LandmarkKind::Bridge => BRIDGE,
        LandmarkKind::Ferry => FERRY,
        LandmarkKind::Lighthouse => LIGHTHOUSE,
        LandmarkKind::Castle => CASTLE,
        LandmarkKind::Ruin => RUIN,
        LandmarkKind::Temple => TEMPLE,
        LandmarkKind::Battlefield => BATTLEFIELD,
        LandmarkKind::Mine => MINE,
        LandmarkKind::Other => OTHER,
    }
}
