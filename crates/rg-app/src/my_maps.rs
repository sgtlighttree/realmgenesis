//! Finished maps that stay with their world (`docs/design/map-looks.md`). A map is kept from the
//! moment the user changes a name on it, saves it as a picture, or says so. Only its plan is kept;
//! the map is drawn again from it.
//!
//! `app.params.maps` is what counts. The shown world gets a copy when nobody else holds it, and at
//! the latest when it is saved (`documents.rs`).

use crate::app::RealmApp;
use crate::finished_maps::{self, one_side, Shows, Wishes};
use rg_pipeline::grid::Grid;
use rg_pipeline::looks::{Extent, KeptMap, MapPlan};
use std::sync::Arc;

fn seed(app: &RealmApp) -> Option<u64> {
    app.world.as_ref().map(|w| w.params.tectonics.seed)
}

/// The kept maps of the shown world.
pub fn of_this_world(app: &RealmApp) -> impl Iterator<Item = &KeptMap> {
    let seed = seed(app);
    app.params.maps.iter().filter(move |m| Some(m.seed) == seed)
}

/// The kept map that is worked on.
pub fn current(app: &RealmApp) -> Option<&KeptMap> {
    let id = app.finished_maps.kept?;
    of_this_world(app).find(|m| m.id == id)
}

/// Keep the drawn map with the world, as it is now.
pub fn keep(app: &mut RealmApp) {
    let Some(seed) = seed(app).filter(|_| app.before.is_none()) else { return };
    let (maps, all) = (&mut app.finished_maps, &mut app.params.maps);
    let Some(drawn) = &maps.drawn else { return };
    let plan = maps.wanted(&drawn.plan);
    match all.iter_mut().find(|m| Some(m.id) == maps.kept && m.seed == seed) {
        Some(m) => m.plan = plan,
        None => {
            let id = all.iter().map(|m| m.id + 1).max().unwrap_or(0);
            // From now on it keeps its place, wherever the user looks.
            settle(&mut maps.wishes, &plan);
            all.push(KeptMap { id, seed, plan });
            maps.kept = Some(id);
        }
    }
}

/// Once a frame: the list and the shown world learn what changed.
pub fn follow(app: &mut RealmApp) {
    if std::mem::take(&mut app.finished_maps.to_keep) {
        keep(app);
    }
    // Not while a thread reads the world: that would copy all of it for a few lines of text.
    // Nor while another world is being made: the list is that one's.
    if app.before.is_none()
        && let Some(w) = app.world.as_mut().and_then(Arc::get_mut)
        && w.params.maps != app.params.maps
    {
        w.params.maps = app.params.maps.clone();
    }
}

/// The place of a map.
fn settle(w: &mut Wishes, plan: &MapPlan) {
    w.shows = match plan.extent {
        Extent::World => Shows::World,
        Extent::Region { middle_deg, width_km } => Shows::Place { middle_deg, width_km },
    };
    w.middle_deg = (plan.extent == Extent::World).then_some(plan.projection.middle_deg);
}

/// The wishes that lead to this plan.
fn wishes(plan: &MapPlan) -> Wishes {
    let kind = plan.projection.kind;
    let mut w = Wishes {
        title: plan.title.clone(),
        look: plan.look.clone(),
        shows: Shows::World,
        kind,
        centred: !one_side(kind) && plan.projection.middle_deg[1] != 0.0,
        middle_deg: None,
        paper: plan.paper,
        upright: plan.upright,
        compass: plan.compass,
        scale: plan.scale,
        legend: plan.legend,
        grid: plan.grid.map(|g| g.cells),
        cell_km: plan.grid.map(|g| g.size_km).filter(|&km| match (plan.extent, plan.grid) {
            (Extent::Region { width_km, .. }, Some(g)) => km != Grid::fitting(g.cells, width_km).size_km,
            _ => true,
        }),
        numbers: plan.grid.is_none_or(|g| g.numbers),
        names: plan.names.clone(),
    };
    settle(&mut w, plan);
    w
}

/// Show a kept map again.
pub fn open(app: &mut RealmApp, id: u32) -> Result<String, String> {
    if app.finished_maps.drawing() {
        return Err("the last map is still being drawn".into());
    }
    let world = app.world.clone().ok_or("there is no world yet")?;
    let map = of_this_world(app).find(|m| m.id == id).ok_or("this map is gone")?.clone();
    let maps = &mut app.finished_maps;
    maps.close();
    let kind = maps.wishes.kind;
    maps.wishes = wishes(&map.plan);
    if map.plan.extent != Extent::World {
        maps.wishes.kind = kind; // a region says nothing about it
    }
    maps.begin_names(map.plan.names.clone());
    maps.kept = Some(id);
    finished_maps::start(app, world, map.plan, None, false)
}

/// Leave the kept map as it is; what is drawn next is a new one.
pub fn begin_another(app: &mut RealmApp) {
    let maps = &mut app.finished_maps;
    maps.close();
    maps.begin_names(Default::default());
    (maps.kept, maps.to_keep) = (None, false);
    maps.wishes.middle_deg = None;
    maps.wishes.title.clear();
    if let Shows::Place { .. } = maps.wishes.shows {
        maps.wishes.shows = Shows::View;
    }
}

/// Take a map off the list. [`bring_back`] undoes it.
pub fn remove(app: &mut RealmApp, id: u32) {
    let Some(at) = app.params.maps.iter().position(|m| m.id == id && Some(m.seed) == seed(app)) else { return };
    if app.finished_maps.kept == Some(id) {
        begin_another(app);
    }
    app.finished_maps.removed = Some(app.params.maps.remove(at));
}

pub fn bring_back(app: &mut RealmApp) {
    if let Some(mut m) = app.finished_maps.removed.take() {
        if app.params.maps.iter().any(|o| o.id == m.id) {
            m.id = app.params.maps.iter().map(|o| o.id + 1).max().unwrap_or(0);
        }
        app.params.maps.push(m);
        app.params.maps.sort_by_key(|m| m.id);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::{MapProjection, ProjectionKind};
    use rg_pipeline::grid::Cells;
    use rg_pipeline::looks::Look;

    #[test]
    fn a_kept_map_opens_as_it_was() {
        let look = Look { sea: [1, 2, 3], ..Look::atlas() };
        let mut region = MapPlan::new("The North", Extent::Region { middle_deg: [60.0, 12.0], width_km: 900.0 }, look.clone());
        region.grid = Some(Grid { size_km: 50.0, ..Grid::fitting(Cells::Squares, 900.0) });
        let w = wishes(&region);
        assert_eq!((w.look, w.shows, w.grid, w.cell_km), (look.clone(), Shows::Place { middle_deg: [60.0, 12.0], width_km: 900.0 }, Some(Cells::Squares), Some(50.0)));
        let mut world = MapPlan::new("All", Extent::World, look);
        world.projection = MapProjection { kind: ProjectionKind::Orthographic, middle_deg: [20.0, -40.0], turn_deg: 0.0 };
        let w = wishes(&world);
        assert_eq!((w.shows, w.kind, w.middle_deg), (Shows::World, ProjectionKind::Orthographic, Some([20.0, -40.0])));
    }
}
