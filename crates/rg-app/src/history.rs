//! Edit history (s06, Matt: "edits need to be reversible and non-destructive"): undo/redo of
//! the edits of the land (coasts, imports, placement, the land test, mountains, climate), one entry per gesture.
//!
//! An entry is a snapshot of the whole `Conditioning` and `ByHand`. That's cheap: the rasters sit behind
//! `Arc`s, so a snapshot shares them. What can grow is the set of *distinct* rasters (each
//! crop or channel change decodes a new one, ~250 MB for an 11200×5600 PNG), so the history
//! is capped by those bytes as well as by count.

use rg_pipeline::LandShape;
use rg_pipeline::TectonicsParams;
use rg_pipeline::WorldParams;
use rg_pipeline::by_hand::ByHand;
use rg_pipeline::climate_by_hand::ClimateEdits;
use rg_pipeline::mask::{Conditioning, RasterMask};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

const MAX_ENTRIES: usize = 80;
const MAX_RASTER_BYTES: usize = 1 << 30; // 1 GiB of distinct rasters held only by history

/// One undo step: the edits plus the UI's name for the imported file.
#[derive(Clone)]
pub struct Snapshot {
    pub cond: Conditioning,
    /// Mountains, plateaus and lowlands.
    pub by_hand: ByHand,
    pub climate: ClimateEdits,
    /// Of the land in close-ups.
    pub shape: LandShape,
    pub file_name: String,
}

impl Snapshot {
    pub fn of(p: &WorldParams, file_name: &str) -> Self {
        let t = &p.tectonics;
        Self { cond: t.conditioning.clone(), by_hand: t.by_hand.clone(), climate: p.climate_by_hand.clone(), shape: p.shape, file_name: file_name.to_string() }
    }
}

/// The next number for an edit, counting coast and people edits together (`people_edits.rs`).
pub fn next_edit() -> u64 {
    static LAST: AtomicU64 = AtomicU64::new(0);
    LAST.fetch_add(1, Ordering::Relaxed) + 1
}

#[derive(Default)]
pub struct EditHistory {
    /// The number of each edit, and the state on its other side.
    undo: Vec<(u64, Snapshot)>,
    redo: Vec<(u64, Snapshot)>,
    /// A change is in progress under a held pointer (a slider or patch drag): later changes
    /// in the same gesture don't add entries.
    gesture_open: bool,
    /// Set when history itself changed the edits this frame (undo, redo, a checkpoint), so
    /// the end-of-frame tracker doesn't record that as a new edit.
    skip_track: bool,
    /// The edits the shown world was generated from, to tell when it's out of date.
    pub generated: Option<TectonicsParams>,
    /// The mountains, the climate and the shape of the land as they were at the end of the last frame,
    /// for [`Self::checkpoint`]: it is called by the tools for coasts, which don't change them.
    by_hand: ByHand,
    climate: ClimateEdits,
    shape: LandShape,
}

/// The same coasts and mountains by hand.
pub fn same_drawing(a: &TectonicsParams, b: &TectonicsParams) -> bool {
    same_edits(&a.conditioning, &b.conditioning) && a.by_hand == b.by_hand
}

/// Same edits, compared cheaply: rasters by pointer, never by content (a full compare of a
/// big mask every frame would cost milliseconds).
pub fn same_edits(a: &Conditioning, b: &Conditioning) -> bool {
    a.strict == b.strict
        && a.outside_procedural == b.outside_procedural
        && a.guard_km == b.guard_km
        && a.islands == b.islands
        && a.islands_guard_km == b.islands_guard_km
        && a.strokes == b.strokes
        && a.masks.len() == b.masks.len()
        && a.masks.iter().zip(&b.masks).all(|(a, b)| same_mask(a, b))
}

fn same_mask(a: &Arc<RasterMask>, b: &Arc<RasterMask>) -> bool {
    Arc::ptr_eq(a, b)
        || (Arc::ptr_eq(&a.data, &b.data)
            && a.place == b.place
            && a.adjust == b.adjust
            && a.decode == b.decode
            && a.enabled == b.enabled
            && a.name == b.name
            && a.elevation == b.elevation)
}

impl EditHistory {
    /// Record `cur` as an undo point now (before an import, or entering "Move patch").
    /// Returns the entry's index, for [`Self::cancel_to`].
    pub fn checkpoint(&mut self, cur: &Conditioning, file_name: &str) -> usize {
        self.undo.push((next_edit(), Snapshot { cond: cur.clone(), by_hand: self.by_hand.clone(), climate: self.climate.clone(), shape: self.shape, file_name: file_name.to_string() }));
        self.redo.clear();
        self.skip_track = true;
        self.gesture_open = false;
        self.trim();
        self.undo.len() - 1
    }

    /// For another world. That its edits differ from those of the last one is nothing to undo.
    pub fn begin() -> Self {
        Self { skip_track: true, ..Default::default() }
    }

    /// End-of-frame tracking: if the edits changed this frame, the state before the change
    /// becomes an undo entry (once per gesture).
    pub fn track(&mut self, before: &Snapshot, after: &WorldParams, pointer_down: bool) {
        let (climate, shape, after) = (&after.climate_by_hand, after.shape, &after.tectonics);
        self.shape = shape;
        if self.climate != *climate {
            self.climate = climate.clone();
        }
        if self.by_hand != after.by_hand {
            self.by_hand = after.by_hand.clone();
        }
        if std::mem::take(&mut self.skip_track) {
            self.gesture_open = false;
            return;
        }
        if !same_edits(&before.cond, &after.conditioning) || before.by_hand != after.by_hand || before.climate != *climate || before.shape != shape {
            if !self.gesture_open {
                self.undo.push((next_edit(), before.clone()));
                self.redo.clear();
                self.trim();
            }
            self.gesture_open = pointer_down;
        } else if !pointer_down {
            self.gesture_open = false;
        }
    }

    pub fn undo_at(&self) -> Option<u64> {
        self.undo.last().map(|e| e.0)
    }

    pub fn redo_at(&self) -> Option<u64> {
        self.redo.last().map(|e| e.0)
    }

    /// Something else was edited: what was undone here can't come back.
    pub fn end_redo(&mut self) {
        self.redo.clear();
    }

    pub fn undo(&mut self, cur: &mut Snapshot) -> bool {
        let Some((at, prev)) = self.undo.pop() else { return false };
        self.redo.push((at, std::mem::replace(cur, prev)));
        self.skip_track = true;
        true
    }

    pub fn redo(&mut self, cur: &mut Snapshot) -> bool {
        let Some((at, next)) = self.redo.pop() else { return false };
        self.undo.push((at, std::mem::replace(cur, next)));
        self.skip_track = true;
        true
    }

    /// Esc in "Move patch": go back to the checkpoint at `mark`, dropping the steps since
    /// (a cancel, not an undo, so they don't go to redo).
    pub fn cancel_to(&mut self, mark: usize, cur: &mut Snapshot) {
        if mark >= self.undo.len() {
            return;
        }
        self.undo.truncate(mark + 1);
        *cur = self.undo.pop().unwrap().1;
        self.skip_track = true;
    }

    /// Drop the oldest entries past the count cap, or while the rasters only history holds
    /// exceed the byte cap.
    fn trim(&mut self) {
        while self.undo.len() > MAX_ENTRIES {
            self.undo.remove(0);
        }
        while self.undo.len() > 1 && self.raster_bytes() > MAX_RASTER_BYTES {
            self.undo.remove(0);
        }
    }

    fn raster_bytes(&self) -> usize {
        let mut seen: Vec<*const Vec<f32>> = Vec::new();
        let mut bytes = 0;
        for m in self.undo.iter().chain(&self.redo).flat_map(|(_, s)| s.cond.masks.iter()) {
            let p = Arc::as_ptr(&m.data);
            if !seen.contains(&p) {
                seen.push(p);
                bytes += m.data.len() * 4;
            }
        }
        bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_pipeline::mask::{Stroke, StrokeOp};

    fn snap(c: &Conditioning) -> Snapshot {
        Snapshot::of(&params(c), "")
    }

    fn params(c: &Conditioning) -> WorldParams {
        WorldParams { tectonics: TectonicsParams { conditioning: c.clone(), ..Default::default() }, ..Default::default() }
    }

    fn stroke() -> Stroke {
        Stroke::new(vec![glam::DVec3::X], 100.0, StrokeOp::Sea)
    }

    #[test]
    fn one_entry_per_gesture_and_undo_redo() {
        let mut h = EditHistory::default();
        let mut c = Conditioning::default();
        // A click (pointer up) that adds a stroke: one entry.
        let before = snap(&c);
        c.strokes.push(stroke());
        h.track(&before, &params(&c), false);
        // A drag over three frames that changes the guard each frame: one entry.
        for k in 0..3 {
            let before = snap(&c);
            c.guard_km = 900.0 + k as f64;
            h.track(&before, &params(&c), true);
        }
        h.track(&snap(&c), &params(&c), false); // release
        assert_eq!(h.undo.len(), 2);
        let mut cur = snap(&c);
        assert!(h.undo(&mut cur));
        assert_eq!(cur.cond.guard_km, 800.0);
        assert_eq!(cur.cond.strokes.len(), 1);
        h.track(&snap(&cur.cond), &params(&cur.cond), false); // the undo frame isn't a new edit
        assert!(h.undo(&mut cur));
        assert!(cur.cond.strokes.is_empty());
        assert!(h.redo(&mut cur) && h.redo(&mut cur));
        assert_eq!(cur.cond.guard_km, 902.0);
        assert!(h.redo_at().is_none());
    }

    #[test]
    fn mountains_are_undone_too_and_outlive_a_cancelled_import() {
        use rg_pipeline::by_hand::{Age, Relief, ReliefKind, Shape};
        let mut h = EditHistory::default();
        let before = WorldParams::default();
        let mut after = before.clone();
        let range = Relief { kind: ReliefKind::Range, path: vec![glam::DVec3::X], width_km: 300.0, height_m: 4000.0, age: Age::Young };
        after.tectonics.by_hand.add(Shape::Relief(range), 1).unwrap();
        h.track(&Snapshot::of(&before, ""), &after, false);
        let mark = h.checkpoint(&after.tectonics.conditioning, "");
        let mut cur = Snapshot::of(&after, "");
        h.cancel_to(mark, &mut cur);
        assert_eq!(cur.by_hand.edits.len(), 1);
        assert!(h.undo(&mut cur) && cur.by_hand.is_empty());
        assert!(h.redo(&mut cur) && cur.by_hand == after.tectonics.by_hand);
    }

    #[test]
    fn climate_strokes_are_undone_too() {
        use rg_pipeline::climate_by_hand::Change;
        let mut h = EditHistory::default();
        let before = WorldParams::default();
        let mut after = before.clone();
        after.climate_by_hand.add(vec![glam::DVec3::X], 900.0, Change::Paint { warmer_c: 5.0, rain: 1.0, season: Default::default() }, 1).unwrap();
        h.track(&Snapshot::of(&before, ""), &after, false);
        let mut cur = Snapshot::of(&after, "");
        assert!(h.undo(&mut cur) && cur.climate.is_empty());
        assert!(h.redo(&mut cur) && cur.climate == after.climate_by_hand);
    }

    #[test]
    fn the_shape_of_the_land_is_undone_too() {
        let mut h = EditHistory::default();
        let mut p = WorldParams::default();
        // A slider that is dragged over two frames.
        for slopes in [20, 60] {
            let before = Snapshot::of(&p, "");
            p.shape.slopes = slopes;
            h.track(&before, &p, true);
        }
        h.track(&Snapshot::of(&p, ""), &p, false);
        let mark = h.checkpoint(&p.tectonics.conditioning, "");
        let mut cur = Snapshot::of(&p, "");
        h.cancel_to(mark, &mut cur);
        assert_eq!(cur.shape.slopes, 60, "a cancelled import keeps it");
        assert!(h.undo(&mut cur) && cur.shape.is_natural() && h.undo_at().is_none());
        assert!(h.redo(&mut cur) && cur.shape == p.shape);
    }

    #[test]
    fn cancel_returns_to_the_checkpoint() {
        let mut h = EditHistory::default();
        let c0 = Conditioning::default();
        let mark = h.checkpoint(&c0, "");
        let mut cur = snap(&c0);
        cur.cond.guard_km = 1234.0;
        h.track(&snap(&c0), &params(&cur.cond), false);
        h.cancel_to(mark, &mut cur);
        assert_eq!(cur.cond.guard_km, 800.0);
        assert!(h.undo_at().is_none());
    }
}
