//! Clouds over the globe: worked out from the world's climate off the UI thread, and again when
//! the world, the month or the day changes. Nothing here is stored.

use rg_pipeline::clouds::{clouds, Weather};
use rg_pipeline::layers::When;
use rg_pipeline::World;
use rg_render::CloudImage;
use std::sync::mpsc::{Receiver, TryRecvError};
use std::sync::{Arc, Weak};

/// Samples along a face of the cube: 10 km apart on the Earth.
const RES: u32 = 1536;

/// What a sky was worked out from.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Of {
    climate: u64,
    weather: Weather,
}

#[derive(Default)]
pub struct Clouds {
    /// The switch in the menu "Show".
    pub on: bool,
    /// They drift with the wind.
    pub moving: bool,
    /// For pictures made by a script: held at one point of their drift.
    pub held: Option<f32>,
    /// Another number, other weather.
    pub day: u32,
    /// The climate of the world last seen, so that editing its people doesn't make new clouds.
    climate: Option<(Weak<World>, u64)>,
    shown: Option<Of>,
    job: Option<(Of, Receiver<CloudImage>)>,
    failed: Option<Of>,
}

impl Clouds {
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }

    /// Are there any to draw?
    pub fn ready(&self) -> bool {
        self.on && self.shown.is_some()
    }

    /// How far through the round of their drift they are (`RenderStyle::drift`).
    pub fn drift(&self, now_s: f64) -> Option<f32> {
        /// Five hours of wind in so many seconds.
        const ROUND_S: f64 = 14.0;
        self.held.or((self.on && self.moving).then_some((now_s / ROUND_S).fract() as f32))
    }

    pub fn weather(&self, when: When) -> Weather {
        Weather { when, day: self.day, amount: 1.0 }
    }

    /// Once per frame: starts what is missing. New clouds when they are done.
    pub fn poll(&mut self, world: Option<&Arc<World>>, when: When) -> Option<CloudImage> {
        let mut new = None;
        if let Some((of, rx)) = &self.job {
            match rx.try_recv() {
                Ok(image) => {
                    (self.shown, new) = (Some(*of), Some(image));
                    self.job = None;
                }
                Err(TryRecvError::Empty) => return None,
                Err(TryRecvError::Disconnected) => {
                    self.failed = Some(*of);
                    self.job = None;
                }
            }
        }
        let world = world.filter(|_| self.on)?;
        // A weak one doesn't keep the world, and changes to the world move it away from here.
        if self.climate.as_ref().is_none_or(|(w, _)| w.as_ptr() != Arc::as_ptr(world)) {
            self.climate = Some((Arc::downgrade(world), fingerprint(world)));
        }
        let of = Of { climate: self.climate.as_ref()?.1, weather: self.weather(when) };
        if self.shown != Some(of) && self.failed != Some(of) {
            let (tx, rx) = std::sync::mpsc::channel();
            let world = Arc::clone(world);
            let work = move || {
                rg_geo::lower_priority();
                let c = clouds(&world, of.weather, RES);
                let _ = tx.send(CloudImage { res: c.res, data: c.data, drift_res: c.drift_res, drift: c.drift });
            };
            #[cfg(not(target_arch = "wasm32"))]
            if std::thread::Builder::new().name("clouds".into()).spawn(work).is_err() {
                self.failed = Some(of);
                return new;
            }
            #[cfg(target_arch = "wasm32")]
            work();
            self.job = Some((of, rx));
        }
        new
    }
}

/// Changes with anything clouds are made from.
pub(crate) fn fingerprint(world: &World) -> u64 {
    let c = &world.climate;
    let months = [&c.temp_c, &c.precip_mm, &c.wind_u, &c.wind_v].into_iter().flat_map(|v| v.iter().flatten());
    let all = months.chain(&world.climate_heights.data);
    all.fold(world.params.tectonics.seed, |h, v| (h.rotate_left(5) ^ v.to_bits() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_clouds_only_for_a_new_climate_or_day() {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = 32;
        let world = Arc::new(rg_pipeline::generate(&p));
        let mut clouds = Clouds::default();
        assert!(clouds.poll(Some(&world), When::Year).is_none() && !clouds.busy(), "they are off at first");
        clouds.on = true;
        let wait = |clouds: &mut Clouds, world: &Arc<World>| {
            while clouds.poll(Some(world), When::Year).is_none() {
                assert!(clouds.busy());
                std::thread::sleep(std::time::Duration::from_millis(20));
            }
        };
        wait(&mut clouds, &world);
        // The same world again after its people were edited.
        let copy = Arc::new(World::clone(&world));
        assert!(clouds.poll(Some(&copy), When::Year).is_none() && !clouds.busy() && clouds.ready());
        clouds.day += 1;
        wait(&mut clouds, &copy);
        let mut wetter = World::clone(&world);
        wetter.climate.precip_mm[0][0] += 1.0;
        assert!(clouds.poll(Some(&Arc::new(wetter)), When::Year).is_none() && clouds.busy());
    }
}
