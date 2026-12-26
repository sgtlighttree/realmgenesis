//! Generating a world, and settling its people, on a background thread, so the UI keeps drawing
//! and shows live progress (s02). Native only: the web build has no threads and keeps the synchronous path in
//! `app.rs`. (This module compiles everywhere; on the web nothing calls `spawn`.)

use rg_pipeline::alive::{Alive, AliveEdits, AliveParams, can_populate, populate, populate_again, settle_again};
use rg_pipeline::{Progress, World, WorldParams};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

enum Msg<T> {
    Progress(Progress),
    Done(Box<T>),
    Cancelled,
    Failed(String),
}

pub enum Poll<T> {
    Working,
    Done(Box<T>),
    /// Stopped at a checkpoint after `cancel` (Esc).
    Cancelled,
    /// It hit a bug (panicked); what that said.
    Failed(String),
}

/// Work on a thread that makes a `T` and reports the pipeline's stages.
pub struct Job<T> {
    rx: Receiver<Msg<T>>,
    /// App clock when the job started (seconds).
    pub started_s: f64,
    /// The latest progress report; `None` until the thread reports in.
    pub latest: Option<Progress>,
    /// Set by `cancel`; the thread checks it at every stage and erosion step.
    stop: Arc<AtomicBool>,
}

/// Generating a world, people included.
pub type GenJob = Job<World>;
/// Settling a finished world again with other settings.
pub type PeopleJob = Job<Alive>;

/// Run `work`; if it panics, what that said. The panic is printed to the terminal all the same.
fn caught<T>(work: impl FnOnce() -> T) -> Result<T, String> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)).map_err(|e| {
        let text = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()));
        text.unwrap_or_else(|| "no reason given".into())
    })
}

impl GenJob {
    /// `old`: the people of the shown world and the edits they follow. If the new world is the same
    /// one with a change, what is still there keeps its name.
    pub fn generate(params: WorldParams, old: Option<(Alive, AliveEdits)>, now_s: f64) -> Result<Self, String> {
        Self::spawn("world-gen", now_s, move |report| {
            let mut world = rg_pipeline::generate_with_progress(&params, report)?;
            if can_populate(&world) {
                // A bug here mustn't cost the finished world: it comes without people then.
                let people = || match &old {
                    Some((old, edits)) => populate_again(&world, old, edits, report),
                    None => populate(&world, report),
                };
                match caught(people) {
                    Ok(people) => world.alive = Some(people?),
                    Err(why) => log::error!("settling the people failed: {why}"),
                }
            }
            Some(world)
        })
    }
}

impl PeopleJob {
    pub fn settle(world: Arc<World>, params: AliveParams, now_s: f64) -> Result<Self, String> {
        Self::spawn("people", now_s, move |report| settle_again(&world, &params, report))
    }
}

/// Nobody waits for the result any more: let the thread stop early.
impl<T> Drop for Job<T> {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

impl<T: Send + 'static> Job<T> {
    /// Run `work` on a thread. It gets a function to report progress with, which returns false
    /// when it should stop, and gives back `None` when it did.
    pub fn spawn(name: &str, now_s: f64, work: impl FnOnce(&dyn Fn(Progress) -> bool) -> Option<T> + Send + 'static) -> Result<Self, String> {
        let (tx, rx) = channel();
        let stop = Arc::new(AtomicBool::new(false));
        let stop_flag = Arc::clone(&stop);
        std::thread::Builder::new()
            .name(name.into())
            .spawn(move || {
                crate::qos::lower_priority();
                let report = |p| {
                    let _ = tx.send(Msg::Progress(p));
                    !stop_flag.load(Ordering::Relaxed)
                };
                let msg = match caught(|| work(&report)) {
                    Ok(Some(made)) => Msg::Done(Box::new(made)),
                    Ok(None) => Msg::Cancelled,
                    Err(why) => Msg::Failed(why),
                };
                let _ = tx.send(msg);
            })
            .map_err(|e| e.to_string())?;
        Ok(Self { rx, started_s: now_s, latest: None, stop })
    }

    /// Ask the thread to stop at its next checkpoint (stage or erosion step). The UI shows
    /// "cancelling" until it reports back.
    pub fn cancel(&self) {
        self.stop.store(true, Ordering::Relaxed);
    }

    pub fn cancelling(&self) -> bool {
        self.stop.load(Ordering::Relaxed)
    }

    /// Take every message waiting. Returns the stage changes seen (for the console) and
    /// the job's state.
    pub fn poll(&mut self) -> (Vec<Progress>, Poll<T>) {
        let mut stage_changes = Vec::new();
        loop {
            match self.rx.try_recv() {
                Ok(Msg::Progress(p)) => {
                    if self.latest.map(|l| l.stage) != Some(p.stage) {
                        stage_changes.push(p);
                    }
                    self.latest = Some(p);
                }
                Ok(Msg::Done(made)) => return (stage_changes, Poll::Done(made)),
                Ok(Msg::Cancelled) => return (stage_changes, Poll::Cancelled),
                Ok(Msg::Failed(why)) => return (stage_changes, Poll::Failed(why)),
                Err(TryRecvError::Empty) => return (stage_changes, Poll::Working),
                Err(TryRecvError::Disconnected) => return (stage_changes, Poll::Failed("its thread ended".into())),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_job_that_panics_says_why() {
        let mut job: Job<u32> = Job::spawn("test", 0.0, |_| panic!("no {}", "luck")).unwrap();
        loop {
            match job.poll().1 {
                Poll::Working => std::thread::yield_now(),
                Poll::Failed(why) => return assert_eq!(why, "no luck"),
                _ => panic!("it can't have worked"),
            }
        }
    }
}
