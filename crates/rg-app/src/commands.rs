//! Everything the UI can ask the app to do. The UI never mutates world state directly: it
//! pushes `Command`s, and `RealmApp::apply` executes them. This seam is what lets the UI be
//! redesigned (or swapped for another toolkit) without touching the core.

use crate::people_edits::{ArmyEdit, LandmarkEdit, PeopleEdit, Thing};
use crate::ui::people_tools::Tool;
use rg_pipeline::Layer;
use rg_render::ViewMode;

/// Which world to open.
#[derive(Clone, Debug)]
pub enum Open {
    /// The one saved last.
    Latest,
    /// Let the user pick a file.
    Ask,
    File(std::path::PathBuf),
}

#[derive(Clone, Debug)]
pub enum Command {
    /// Rebuild the planet from the current parameters (tectonics + climate).
    Regenerate,
    /// Pick a new random seed, then regenerate.
    RandomizeSeed,
    /// Re-run only the climate with the current planet parameters.
    SetLayer(Layer),
    /// The planet in the look of a drawn map (`drawn_view.rs`), until a layer is set.
    SetMapLook(Box<rg_pipeline::looks::Look>),
    SetView(ViewMode),
    ResetCamera,
    /// Show or hide the controls sidebar.
    TogglePanel,
    /// Stop or resume background terrain-tile generation. Stopping also drops every
    /// queued tile, so the CPU goes quiet within one tile's time.
    ToggleTileStreaming,
    /// Time how long the graphics card takes for each part of the view (`measure_drawing.rs`).
    MeasureDrawing,
    /// Show or hide the developer window (timings, log).
    ToggleConsole,
    /// The first screen, with kinds of worlds to begin with: show it, or go back to the world.
    Welcome(bool),
    /// Begin another world of this kind.
    NewWorld(crate::ui::welcome::Kind),
    /// Open `~/RealmGenesis/` in the Finder.
    ShowFolder,
    /// Stop the world generation in progress (Esc). It stops at the next checkpoint; the
    /// previous world stays.
    CancelGeneration,
    /// Save the world into its file (native only).
    SaveWorld,
    /// Ask for a name first.
    SaveWorldAs,
    OpenWorld(Open),
    /// Write the maps for Blender and After Effects (`docs/design/exports-raster.md`): heights,
    /// colour and masks. Sent again while it runs, it stops the export.
    ExportMaps,
    /// Write what the view shows as a map for Illustrator (SVG).
    ExportView,
    /// Write the whole world as SVG and pictures, flattened as chosen for the finished map.
    ExportFlat,
    /// Draw the finished map as it is set (`finished_maps.rs`) and show it. It isn't written yet.
    DrawMap,
    /// Write the shown map: PNG, SVG and its fonts.
    SaveMap,
    /// Back to the planet.
    CloseMap,
    /// Write a part of the world down for a story: towns, travel times, climate (JSON).
    ExportGazetteer(rg_pipeline::alive::Scope),
    /// Write a town in 3D for Blender (`SettlementId`).
    ExportTown(u32),
    /// Show or hide borders, towns and names together (B).
    TogglePeople,
    /// Show the card of a town, state or culture, or none.
    Select(Option<Thing>),
    /// Empty text = back to a generated name.
    Rename { thing: Thing, text: String },
    /// The generator's next idea.
    NewName(Thing),
    /// Let a culture's language sound like this preset (`None` = as generated).
    SetSound { culture: u32, sound: Option<&'static str> },
    /// What the user writes about a thing. Empty: no note.
    WriteNote { thing: Thing, text: String },
    /// How two states (`StateId`) stand; `None`: as it is worked out.
    SetRelation { states: [u32; 2], stance: Option<rg_pipeline::alive::Stance> },
    /// The coat of arms of a state (`StateId`); `None`: the one drawn for it.
    SetArms { state: u32, arms: Option<rg_pipeline::alive::rg_arms::Arms> },
    /// How a town (`SettlementId`) builds, or the whole state it rules, and how many live in trees; `None`:
    /// like its people.
    SetBuildings { town: u32, state: bool, look: Option<(rg_scenery::Style, f64)> },
    /// Another idea for it.
    NewArms(u32),
    /// Write it as SVG and PNG.
    ExportArms(u32),
    /// Raise, move or change an army.
    EditArmy(ArmyEdit),
    /// Put a landmark on the map, or change one.
    EditLandmark(LandmarkEdit),
    /// Change borders, states, towns or roads by hand, then settle the people again.
    EditPeople(PeopleEdit),
    /// Take a tool for borders, towns or roads in hand, or put it down.
    TakeTool(Option<Tool>),
    /// Settle the people again with the current settings.
    UpdatePeople,
    /// Bake a close-up of this square and keep it in the world.
    MakeCloseUp(rg_geo::Window),
    /// Make one (its id) again, with the shape of the land as it is set now.
    RemakeCloseUp(u32),
    /// Make one that came by itself (its id) a part of the world.
    KeepCloseUp(u32),
    /// Stop making one.
    StopCloseUp,
    /// Take one (by its id) out of the world.
    RemoveCloseUp(u32),
    /// Write one as pictures for Blender and After Effects.
    ExportCloseUp(u32),
    /// Write a landscape for a game engine, as `app.game` says.
    ExportGame,
    /// Save the planet view as a PNG in `~/RealmGenesis/shots/` (F12). Rendered by the app
    /// itself, so it needs no screen-recording permission.
    SaveScreenshot,
}
