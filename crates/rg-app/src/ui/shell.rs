//! What the window itself remembers: the open tab, the search, the tools of the view. Nothing of
//! the world.

use super::measure::Measure;
use super::search::Search;
use super::tabs::Tab;
use egui::Rect;

pub struct Shell {
    pub tab: Tab,
    /// The welcome screen covers the view.
    pub welcome: bool,
    pub developer: bool,
    pub shortcuts: bool,
    pub search: Search,
    /// The measuring tool, when it is in hand.
    pub measure: Option<Measure>,
    /// The worlds of the first screen, once it was shown (`welcome.rs`).
    pub pictures: Vec<Option<egui::TextureHandle>>,
    /// The samples of the map looks (`finished_map.rs`).
    pub looks: Vec<Option<egui::TextureHandle>>,
    /// The author's own drawings as small pictures, by `Stamp::id` (`own_look.rs`).
    pub stamps: std::collections::HashMap<String, egui::TextureHandle>,
    /// Is the legend open: on the satellite view, whose colours speak for themselves, and on the others?
    pub legend_open: [bool; 2],
    /// What floated over the view in the last frame: names keep clear of it.
    pub over_view: Vec<Rect>,
    /// Worlds opened or saved lately, for the welcome screen and the menu.
    pub recent: Vec<std::path::PathBuf>,
    /// Copies of unsaved work from the last times (`autosave.rs`).
    pub copies: Vec<std::path::PathBuf>,
}

impl Default for Shell {
    fn default() -> Self {
        Self { tab: Tab::World, welcome: false, developer: false, shortcuts: false, search: Search::default(), measure: None, pictures: Vec::new(), stamps: Default::default(), looks: Vec::new(), legend_open: [false, true], over_view: Vec::new(), recent: Vec::new(), copies: Vec::new() }
    }
}
