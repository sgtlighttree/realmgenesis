//! The world's typhoons, worked out off the UI thread once somebody wants to see them, and again
//! when the climate changes. Nothing here is stored.

use crate::clouds::fingerprint;
use rg_pipeline::World;
use rg_pipeline::typhoons::Typhoons as Found;
use std::sync::mpsc::{Receiver, TryRecvError};
use std::sync::{Arc, Weak};

#[derive(Default)]
pub struct Typhoons {
    /// The switch in the menu "Show".
    pub on: bool,
    /// Something else that is shown tells about them.
    pub wanted: bool,
    /// The climate of the world last seen, as in `Clouds`.
    climate: Option<(Weak<World>, u64)>,
    /// None: it failed.
    found: Option<(u64, Option<Found>)>,
    job: Option<(u64, Receiver<Found>)>,
}

impl Typhoons {
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }

    pub fn found(&self) -> Option<&Found> {
        self.found.as_ref()?.1.as_ref()
    }

    /// Once per frame.
    pub fn poll(&mut self, world: Option<&Arc<World>>) {
        if let Some((of, rx)) = &self.job {
            let new = match rx.try_recv() {
                Ok(found) => Some(found),
                Err(TryRecvError::Empty) => return,
                Err(TryRecvError::Disconnected) => None,
            };
            self.found = Some((*of, new));
            self.job = None;
        }
        let Some(world) = world else {
            self.found = None;
            return;
        };
        if !self.on && !self.wanted {
            return;
        }
        if self.climate.as_ref().is_none_or(|(w, _)| w.as_ptr() != Arc::as_ptr(world)) {
            self.climate = Some((Arc::downgrade(world), fingerprint(world)));
        }
        let Some((_, of)) = self.climate else { return };
        if self.found.as_ref().is_some_and(|f| f.0 == of) {
            return;
        }
        let (tx, rx) = std::sync::mpsc::channel();
        let world = Arc::clone(world);
        let work = move || {
            rg_geo::lower_priority();
            let _ = tx.send(Found::of(&world));
        };
        #[cfg(not(target_arch = "wasm32"))]
        if std::thread::Builder::new().name("typhoons".into()).spawn(work).is_err() {
            self.found = Some((of, None));
            return;
        }
        #[cfg(target_arch = "wasm32")]
        work();
        self.job = Some((of, rx));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn worked_out_once_for_a_climate() {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = 32;
        let world = Arc::new(rg_pipeline::generate(&p));
        let mut t = Typhoons::default();
        t.poll(Some(&world));
        assert!(!t.busy() && t.found().is_none(), "nobody wants them yet");
        t.wanted = true;
        while t.found().is_none() {
            t.poll(Some(&world));
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        // The same climate again after its people were edited.
        t.poll(Some(&Arc::new(World::clone(&world))));
        assert!(!t.busy());
        let mut warmer = World::clone(&world);
        warmer.climate.temp_c[0][0] += 1.0;
        t.poll(Some(&Arc::new(warmer)));
        assert!(t.busy());
    }
}
