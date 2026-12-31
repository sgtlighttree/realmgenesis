//! What belongs to the shown world while another one with settings of its own is being made. Without
//! it, stopping that would leave the old world with the new one's settings: no names, no borders and
//! no maps, and the next save would write that into its file.

use crate::app::RealmApp;
use crate::history::EditHistory;
use crate::people_edits::PeopleHistory;
use rg_pipeline::WorldParams;

pub struct Before {
    params: WorldParams,
    people: PeopleHistory,
    coasts: EditHistory,
}

/// Call this before the settings are replaced.
pub fn set_aside(app: &mut RealmApp) {
    if app.world.is_none() || app.before.is_some() {
        return;
    }
    let (people, coasts) = (std::mem::take(&mut app.people_history), std::mem::take(&mut app.coasts.history));
    app.before = Some(Box::new(Before { params: app.params.clone(), people, coasts }));
}

/// The other world isn't made after all.
pub fn put_back(app: &mut RealmApp) {
    let Some(b) = app.before.take() else { return };
    app.params = b.params;
    app.people_history = b.people;
    app.coasts.opened(&app.params.tectonics);
    app.coasts.history = b.coasts;
}

/// The settings that go with the shown world.
pub fn of_shown(app: &RealmApp) -> &WorldParams {
    app.before.as_ref().map_or(&app.params, |b| &b.params)
}
