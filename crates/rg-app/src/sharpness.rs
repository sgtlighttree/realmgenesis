//! How many pixels the planet is drawn with. While the view moves they may be fewer, so that it
//! moves smoothly on slow graphics cards; when it rests it is drawn in full.

/// Milliseconds per frame that still look smooth.
const SMOOTH_MS: f32 = 15.0;
/// Of the pixels along a side. Few steps, for every change makes new textures.
const STEPS: [f32; 5] = [1.0, 0.85, 0.7, 0.6, 0.5];
/// It rests when nothing has moved for so long, s.
pub const REST_S: f64 = 0.2;

pub struct Sharpness {
    /// Pixels drawn for each of the screen's, along a side.
    pub share: f32,
    /// Fewer while the view moves, if the card is too slow.
    pub softer_moving: bool,
    moved_at: f64,
    /// Of `share`, in this movement.
    moving: f32,
}

impl Default for Sharpness {
    fn default() -> Self {
        Self { share: 1.0, softer_moving: true, moved_at: f64::MIN, moving: 1.0 }
    }
}

impl Sharpness {
    pub fn moved(&mut self, now: f64) {
        self.moved_at = now;
    }

    pub fn moving(&self, now: f64) -> bool {
        now - self.moved_at < REST_S
    }

    /// The share for this frame. `took`: milliseconds of a frame a moment ago, and its share.
    pub fn now(&mut self, now: f64, took: Option<(f32, f32)>) -> f32 {
        if !self.softer_moving || !self.moving(now) {
            self.moving = 1.0;
            return self.share;
        }
        if let Some((ms, drawn)) = took.filter(|(ms, _)| *ms > 0.0) {
            // The time goes by the number of pixels.
            let fits = drawn * (SMOOTH_MS / ms).sqrt() / self.share;
            let step = STEPS.into_iter().find(|s| *s <= fits).unwrap_or(STEPS[STEPS.len() - 1]);
            // Only ever down while it moves, or it would jump back and forth.
            self.moving = self.moving.min(step);
        }
        self.share * self.moving
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn softer_only_while_moving_and_only_if_slow() {
        let mut s = Sharpness::default();
        assert_eq!(s.now(10.0, Some((100.0, 1.0))), 1.0, "at rest");
        s.moved(10.0);
        assert_eq!(s.now(10.0, Some((9.0, 1.0))), 1.0, "fast enough");
        assert_eq!(s.now(10.0, Some((30.0, 1.0))), 0.7);
        assert_eq!(s.now(10.0, Some((30.0, 1.0))), 0.7, "times come late: this frame was still a sharp one");
        assert_eq!(s.now(10.0, Some((8.0, 0.7))), 0.7, "stays so while it moves");
        assert_eq!(s.now(10.0, None), 0.7, "a card that doesn't tell");
        assert_eq!(s.now(10.0 + 2.0 * REST_S, Some((8.0, 0.7))), 1.0, "at rest again");
        s.moved(20.0);
        assert_eq!(s.now(20.0, Some((900.0, 1.0))), 0.5, "never less than half");
    }
}
