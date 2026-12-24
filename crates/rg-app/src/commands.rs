//! Everything the UI can ask the app to do. The UI never mutates world state directly: it
//! pushes `Command`s, and `RealmApp::apply` executes them. This seam is what lets the UI be
//! redesigned (or swapped for another toolkit) without touching the core.

use rg_pipeline::Layer;
use rg_render::ViewMode;

#[derive(Clone, Debug)]
pub enum Command {
    /// Rebuild the planet from the current parameters (tectonics + climate).
    Regenerate,
    /// Pick a new random seed, then regenerate.
    RandomizeSeed,
    /// Re-run only the climate with the current planet parameters.
    RerunClimate,
    SetLayer(Layer),
    SetView(ViewMode),
    ResetCamera,
    /// Show or hide the controls sidebar.
    TogglePanel,
    /// Stop or resume background terrain-tile generation. Stopping also drops every
    /// queued tile, so the CPU goes quiet within one tile's time.
    ToggleTileStreaming,
    /// Show or hide the console panel above the status bar.
    ToggleConsole,
    /// Stop the world generation in progress (Esc). It stops at the next checkpoint; the
    /// previous world stays.
    CancelGeneration,
    /// Save the world file (native only for now).
    SaveWorld,
    /// Load the most recent world file.
    LoadWorld,
    /// Write the maps for Blender and After Effects (`docs/design/exports-raster.md`): heights,
    /// colour and masks. Sent again while it runs, it stops the export.
    ExportMaps,
    /// Show or hide borders, towns and names together (B).
    TogglePeople,
    /// Save the planet view as a PNG in `~/RealmGenesis/shots/` (F12). Rendered by the app
    /// itself, so it needs no screen-recording permission.
    SaveScreenshot,
}
