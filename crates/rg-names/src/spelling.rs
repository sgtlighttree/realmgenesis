//! From sounds to letters: a display spelling, a plain ASCII one, and a "say it like this" hint.

use crate::phoneme::{Class, P};
use crate::word::{Limits, Stress, syllables};

/// How long vowels are written.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LongMark {
    Macron,
    Acute,
    Circumflex,
    Double,
}

/// The spelling habits of one language. The defaults spell every sound in plain English letters.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Spelling {
    /// Sounds written differently from the default: (sound, display letters, ASCII letters).
    pub glyphs: Vec<(P, &'static str, &'static str)>,
    pub long: LongMark,
    /// `k` is written `c`, except before front vowels where a reader would say `s`.
    pub c_for_k: bool,
    /// `kw` is written `qu`, and `ks` is written `x`.
    pub qu: bool,
    pub x: bool,
}

impl Default for Spelling {
    fn default() -> Self {
        Spelling { glyphs: Vec::new(), long: LongMark::Double, c_for_k: false, qu: false, x: false }
    }
}

impl Spelling {
    /// Spells a word in lower case: (display, ASCII).
    pub fn write(&self, word: &[P]) -> (String, String) {
        let (mut display, mut ascii) = (String::new(), String::new());
        let mut i = 0;
        while i < word.len() {
            let p = word[i];
            let next = word.get(i + 1).copied();
            let (d, a, used) = if self.qu && p == P::K && next == Some(P::W) {
                ("qu", "qu", 2)
            } else if self.x && p == P::K && next == Some(P::S) && i > 0 {
                ("x", "x", 2)
            } else if p == P::Ng && matches!(next, Some(P::K | P::G | P::Q)) {
                ("n", "n", 1) // "ng" + "g" would read as "ngg"
            } else if p == P::K && self.c_for_k && !next.is_some_and(|n| n.is_front() || n == P::H || n == P::K) {
                ("c", "c", 1)
            } else {
                let (d, a) = self.glyph(p);
                (d, a, 1)
            };
            display.push_str(d);
            ascii.push_str(a);
            i += used;
        }
        (display, ascii)
    }

    fn glyph(&self, p: P) -> (&'static str, &'static str) {
        if let Some(g) = self.glyphs.iter().find(|g| g.0 == p) {
            return (g.1, g.2);
        }
        let short = p.shortened().key();
        match (p, self.long) {
            (P::Oe, _) => ("ö", "o"),
            (P::Ue, _) => ("ü", "u"),
            (P::Ae, _) => ("ä", "a"),
            (P::Aa, LongMark::Macron) => ("ā", short),
            (P::Ee, LongMark::Macron) => ("ē", short),
            (P::Ii, LongMark::Macron) => ("ī", short),
            (P::Oo, LongMark::Macron) => ("ō", short),
            (P::Uu, LongMark::Macron) => ("ū", short),
            (P::Aa, LongMark::Acute) => ("á", short),
            (P::Ee, LongMark::Acute) => ("é", short),
            (P::Ii, LongMark::Acute) => ("í", short),
            (P::Oo, LongMark::Acute) => ("ó", short),
            (P::Uu, LongMark::Acute) => ("ú", short),
            (P::Aa, LongMark::Circumflex) => ("â", short),
            (P::Ee, LongMark::Circumflex) => ("ê", short),
            (P::Ii, LongMark::Circumflex) => ("î", short),
            (P::Oo, LongMark::Circumflex) => ("ô", short),
            (P::Uu, LongMark::Circumflex) => ("û", short),
            _ => (p.key(), p.key()),
        }
    }
}

/// First letter of each word in upper case. A leading apostrophe stays and the letter after
/// it is raised.
pub fn capitalise(word: &str) -> String {
    let mut done = false;
    word.chars()
        .flat_map(|c| {
            if !done && c.is_alphabetic() {
                done = true;
                c.to_uppercase().collect::<Vec<_>>()
            } else {
                vec![c]
            }
        })
        .collect()
}

/// A rough guide for English readers: "veh-LAHN-dree-ah". The stressed syllable is in capitals.
pub fn say(word: &[P], stress: Stress, lim: &Limits) -> String {
    let parts = syllables(word, lim);
    let stressed = stress.place(&parts);
    let texts: Vec<String> = parts
        .iter()
        .enumerate()
        .map(|(i, part)| {
            let text = say_syllable(part);
            if i == stressed { text.to_uppercase() } else { text }
        })
        .collect();
    texts.join("-")
}

fn say_syllable(part: &[P]) -> String {
    let mut out = String::new();
    let mut i = 0;
    while i < part.len() {
        let pair = (part[i], part.get(i + 1).copied());
        let (text, used) = match pair {
            (P::A, Some(P::I)) => ("eye", 2),
            (P::A, Some(P::U)) => ("ow", 2),
            (P::E | P::Ae, Some(P::I)) => ("ay", 2),
            (P::O, Some(P::I)) => ("oy", 2),
            (P::I, Some(P::E)) => ("yeh", 2),
            (P::U, Some(P::O)) => ("woh", 2),
            (P::A | P::Aa, _) => ("ah", 1),
            (P::E | P::Ae, _) => ("eh", 1),
            (P::Ee, _) => ("ay", 1),
            (P::I | P::Ii, _) => ("ee", 1),
            (P::O | P::Oo, _) => ("oh", 1),
            (P::U | P::Uu, _) => ("oo", 1),
            (P::Oe, _) => ("ur", 1),
            (P::Ue, _) => ("ew", 1),
            (P::Q, _) => ("k", 1),
            (p, _) => (p.key(), 1),
        };
        out.push_str(text);
        i += used;
    }
    debug_assert!(part.iter().any(|p| p.class() == Class::Vowel));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::phoneme::{all, parse};

    #[test]
    fn ascii_is_ascii_for_every_sound() {
        for long in [LongMark::Macron, LongMark::Acute, LongMark::Circumflex, LongMark::Double] {
            let s = Spelling { long, ..Default::default() };
            for p in all() {
                assert!(s.write(&[p]).1.is_ascii(), "{p:?}");
            }
        }
    }

    #[test]
    fn context_rules() {
        let s = Spelling { c_for_k: true, qu: true, x: true, long: LongMark::Acute, ..Default::default() };
        assert_eq!(s.write(&parse("kalkenaks")).0, "calkenax");
        assert_eq!(s.write(&parse("kwing.gaan")), ("quingán".into(), "quingan".into()));
        assert_eq!(capitalise("'öra"), "'Öra");
    }
}
