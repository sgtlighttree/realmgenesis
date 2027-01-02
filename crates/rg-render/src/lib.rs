//! GPU rendering. Takes `&wgpu::Device` / `&wgpu::Queue` and never sees eframe or egui.
//!
//! M0/MVP: one preview mesh of the whole planet plus equirectangular layer textures.
//! M1 replaces the mesh with the streamed tile quadtree.

// What is worked out here is only shown, never stored in a world, so it needn't be the same on
// every computer (rg-geo/src/det.rs).
#![allow(clippy::disallowed_methods)]

pub mod camera;
mod close_ups;
pub mod earth_camera;
pub mod flat_map;
pub mod graticule;
pub mod mesh;
mod paper;
pub mod planet;
pub mod rivers;
pub mod scenery;
pub mod terrain;
pub mod timer;
mod year;

pub use camera::OrbitCamera;
pub use earth_camera::EarthCamera;
pub use flat_map::{FlatMap, FlatView};
pub use paper::{DrawnLook, TINTS};
pub use mesh::{PlanetMesh, Vertex};
pub use scenery::{SceneryCount, SceneryRenderer};
pub use terrain::{SelectView, Selection, TileCache, TileInstance, TileUpload, TileVertex};
pub use planet::{ClimateImage, CloudImage, CoastImage, GradientImage, HeightImage, LayerImage, LayerLook, MapView, Overlay, OverlayKind, PlanetRenderer, RenderStyle, RiverImage, ViewMode, Xray, OVERLAYS};
pub use close_ups::{CloseUpColours, CloseUpImage, MOST_CLOSE_UPS};
pub use rivers::{CloseRiver, RiverPoint, WideWater};
