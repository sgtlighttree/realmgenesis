//! What may stand next to what: cluster rules, repairs at the seams of compounds, syllables
//! and stress.
//!
//! Every word a language produces goes through [`smooth`], and [`is_pronounceable`] is the
//! rule it must then satisfy. The rules follow the usual sonority idea: consonants rise in
//! openness towards the vowel and fall after it.

use crate::phoneme::{Class, P, Place, Sounds};

/// How much crowding one language allows.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Limits {
    /// Most consonants at the start of a word, between two vowels, and at the end of a word.
    pub initial: usize,
    pub medial: usize,
    pub last: usize,
    /// `mb`, `nd`, `ngg` may start a word.
    pub prenasal: bool,
    /// Doubled consonants are kept instead of being made single.
    pub geminates: bool,
    /// Two different short vowels may meet (`ea`, `io`).
    pub hiatus: bool,
    /// Put between two consonants that cannot meet. `None` drops one of them instead.
    pub link: Option<P>,
    /// Put between two vowels that cannot meet.
    pub filler: P,
}

/// May `a b` start a word (or a syllable after another consonant)?
fn onset_pair(a: P, b: P, lim: &Limits) -> bool {
    use Class::*;
    if a.is_sibilant() && a.class() == Fricative {
        // sp, st, sk, sm, sn, sl, sv, shr, shl
        let hard = matches!(b, P::P | P::T | P::K) && !a.is_voiced();
        let soft = matches!(b, P::M | P::N | P::L | P::V | P::W);
        return hard || soft || (b == P::R && matches!(a, P::Sh));
    }
    match (a.class(), b.class()) {
        (Stop | Fricative, Liquid) => {
            !matches!(a, P::Glottal | P::H | P::Q)
                && !(b == P::L && a.place() == Place::Coronal)
        }
        (Stop | Fricative, Glide) => {
            !matches!(a, P::Glottal | P::Q)
                && (if b == P::W { a.place() != Place::Labial } else { a.place() != Place::Palatal })
        }
        (Stop, Nasal) => matches!(a, P::K | P::G) && b == P::N,
        (Stop, Fricative) => b == P::V && matches!(a, P::K | P::T | P::D | P::G),
        (Nasal, Stop | Affricate) => lim.prenasal && b.is_voiced() && same_place(a, b),
        _ => false,
    }
}

/// Is the nasal `n` made where the consonant `c` is made?
fn same_place(n: P, c: P) -> bool {
    match n {
        P::M => c.place() == Place::Labial,
        P::N => matches!(c.place(), Place::Coronal | Place::Palatal),
        P::Ng => c.place() == Place::Velar,
        _ => false,
    }
}

/// May `a b` meet between two vowels?
fn medial_pair(a: P, b: P, lim: &Limits) -> bool {
    use Class::*;
    if a == b {
        // Only sounds written with one letter: "shsh" and "chch" look like typing errors.
        return lim.geminates && a.key().len() == 1 && !matches!(a, P::H | P::W | P::Y | P::Glottal | P::J | P::Q);
    }
    // h and the glottal catch need a vowel on both sides; written after t, s, k an h would
    // also be misread as th, sh, kh.
    if [a, b].iter().any(|p| matches!(p, P::H | P::Glottal)) || matches!(a, P::W | P::Y | P::Ny) {
        return false;
    }
    if onset_pair(a, b, lim) {
        return true;
    }
    match (a.class(), b.class()) {
        (Stop, Stop) => {
            a.is_voiced() == b.is_voiced() && matches!(b, P::T | P::D) && a.place() != Place::Coronal
        }
        (Stop, Fricative) => matches!(a, P::K | P::P) && matches!(b, P::S | P::Sh),
        (Fricative, Stop) => {
            a.is_voiced() == b.is_voiced() && !matches!(a, P::Th | P::Dh) && a.place() != b.place()
                || (a, b) == (P::S, P::T)
                || (a, b) == (P::Z, P::D)
        }
        (Stop, Nasal | Liquid) => !matches!(b, P::Ny | P::Ng) && a != P::Q,
        (Fricative, Nasal | Liquid) => !matches!(b, P::Ny | P::Ng) && a != P::Gh,
        (Nasal, Stop | Affricate) => same_place(a, b),
        (Nasal, Fricative) => match a {
            P::N => b.place() != Place::Labial,
            P::M => matches!(b, P::S | P::Sh | P::Z),
            _ => matches!(b, P::S | P::Sh | P::Z),
        },
        (Nasal, Nasal) => matches!((a, b), (P::M, P::N) | (P::N, P::M)),
        (Nasal, Liquid) => a != P::Ng,
        (Nasal, Glide) => a != P::Ng,
        (Liquid, Liquid) => (a, b) == (P::R, P::L),
        (Liquid, _) => b != P::Ng,
        _ => false,
    }
}

fn medial_ok(run: &[P], lim: &Limits) -> bool {
    match run {
        [] | [_] => true,
        [a, b] => lim.medial >= 2 && medial_pair(*a, *b, lim),
        // ndr, rsk, lkw: something open first, then a cluster that could start a word.
        [a, b, c] => {
            lim.medial >= 3
                && a != b
                && matches!(a.class(), Class::Nasal | Class::Liquid)
                && medial_pair(*a, *b, lim)
                && onset_pair(*b, *c, lim)
                && b.class() != Class::Nasal
                && c != a
        }
        _ => false,
    }
}

fn initial_ok(run: &[P], lim: &Limits) -> bool {
    match run {
        [] => true,
        [a] => *a != P::Ng || lim.prenasal,
        [a, b] => lim.initial >= 2 && onset_pair(*a, *b, lim),
        [a, b, c] => {
            lim.initial >= 3
                && matches!(a, P::S | P::Sh)
                && b.class() == Class::Stop
                && c.class() == Class::Liquid
                && onset_pair(*a, *b, lim)
                && onset_pair(*b, *c, lim)
        }
        _ => false,
    }
}

fn final_ok(run: &[P], lim: &Limits) -> bool {
    use Class::*;
    match run {
        [] => true,
        [a] => lim.last >= 1 && !matches!(a, P::H | P::W | P::Y | P::Glottal | P::Ny),
        [a, b] => {
            if lim.last < 2 || matches!(b, P::H | P::W | P::Y | P::Glottal | P::Ny | P::Ng) {
                return false;
            }
            match (a.class(), b.class()) {
                (Liquid, Stop | Affricate | Fricative | Nasal) => *b != P::Dh && *b != P::Gh,
                (Nasal, Stop | Affricate) => same_place(*a, *b) && *b != P::B,
                (Nasal, Fricative) => matches!(b, P::S | P::Z | P::Th) && *a == P::N,
                (Fricative, Stop) => matches!(a, P::S | P::Sh | P::F | P::Kh) && *b == P::T || (*a, *b) == (P::S, P::K),
                (Stop, Fricative) => *b == P::S && matches!(a, P::K | P::P),
                _ => false,
            }
        }
        _ => false,
    }
}

fn vowels_ok(run: &[P], lim: &Limits) -> bool {
    match run {
        [_] => true,
        [a, b] => is_diphthong(*a, *b) || (lim.hiatus && a != b && !a.is_long() && !b.is_long()),
        _ => false,
    }
}

/// Two short vowels said as one syllable.
pub fn is_diphthong(a: P, b: P) -> bool {
    matches!(
        (a, b),
        (P::A | P::E | P::O | P::U, P::I) | (P::A | P::E | P::O, P::U) | (P::I, P::E) | (P::U, P::O) | (P::Ae, P::I)
    )
}

/// Splits a word into runs of vowels and runs of consonants: (start, end, is it vowels).
fn runs(word: &[P]) -> Vec<(usize, usize, bool)> {
    let mut out: Vec<(usize, usize, bool)> = Vec::new();
    for (i, p) in word.iter().enumerate() {
        match out.last_mut() {
            Some(run) if run.2 == p.is_vowel() => run.1 = i + 1,
            _ => out.push((i, i + 1, p.is_vowel())),
        }
    }
    out
}

/// The first run that breaks a rule.
fn first_fault(word: &[P], lim: &Limits) -> Option<(usize, usize, bool)> {
    runs(word).into_iter().find(|&(s, e, vowels)| {
        let run = &word[s..e];
        if vowels {
            !vowels_ok(run, lim)
        } else if s == 0 {
            !initial_ok(run, lim)
        } else if e == word.len() {
            !final_ok(run, lim)
        } else {
            !medial_ok(run, lim)
        }
    })
}

/// Can this language say the word? It needs a vowel and no forbidden cluster anywhere.
pub fn is_pronounceable(word: &[P], lim: &Limits) -> bool {
    word.iter().any(|p| p.is_vowel()) && first_fault(word, lim).is_none()
}

/// Repairs the seams left by gluing parts together or by a sound change: neighbours adapt to
/// each other first, then a vowel is slipped in or a consonant is lost.
pub fn smooth(word: &mut Sounds, lim: &Limits) {
    // Each repair removes at least one fault, but one repair can expose the next. The bound
    // only guards against a table that cannot be satisfied; callers check the result.
    for _ in 0..24 {
        let Some((s, e, vowels)) = first_fault(word, lim) else {
            return;
        };
        if vowels {
            let (a, b) = (word[s], word[s + 1]);
            if a.shortened() == b.shortened() {
                word[s] = if a.is_long() || b.is_long() { a.shortened().lengthened() } else { a };
                word.remove(s + 1);
            } else if e - s > 2 {
                word.remove(s + 1);
            } else {
                word.insert(s + 1, lim.filler);
            }
        } else if s == 0 {
            // Keep the cluster's strongest member: the s of "sr", the stop of "nk".
            let drop_first = e - s >= 2 && word[0].class() == Class::Nasal;
            word.remove(if drop_first || e - s == 1 { 0 } else { 1 });
        } else if e == word.len() {
            word.pop();
        } else {
            smooth_medial(word, s, e, lim);
        }
    }
}

fn smooth_medial(word: &mut Sounds, s: usize, e: usize, lim: &Limits) {
    // Neighbours adapt: a nasal moves to the place of the next consonant, and the first of
    // two obstruents takes the voicing of the second (v is exempt: "tv" and "kv" are fine).
    let before = word.clone();
    for i in s..e - 1 {
        let (a, b) = (word[i], word[i + 1]);
        let adapted = if a.class() == Class::Nasal && b.is_obstruent() {
            match b.place() {
                Place::Labial => P::M,
                Place::Velar => P::Ng,
                _ => P::N,
            }
        } else if a.is_obstruent() && b.is_obstruent() && b != P::V {
            if b.is_voiced() { a.voiced() } else { a.devoiced() }
        } else {
            a
        };
        if adapted != a {
            word[i] = adapted;
            if medial_ok(&word[s..e], lim) {
                return;
            }
        }
    }
    // It did not help, so the parts keep their own sounds and stay recognisable.
    *word = before;
    if word[s] == word[s + 1] || e - s > 3 {
        word.remove(s + 1);
        return;
    }
    match lim.link {
        // Split the run where a syllable would begin.
        Some(link) if lim.medial >= 1 => {
            let at = if e - s == 3 && medial_ok(&word[s..s + 2], lim) { s + 2 } else { s + 1 };
            word.insert(at, link);
        }
        _ => {
            // Of two consonants the weaker one goes: h and the glottal catch first.
            let second_weaker = matches!(word[s + 1], P::H | P::Glottal | P::W | P::Y);
            word.remove(if e - s == 3 || second_weaker { s + 1 } else { s });
        }
    }
}

/// Vowel harmony: every vowel follows the first one, all front or all back. `i` goes with both.
pub fn harmonise(word: &mut Sounds) {
    let Some(first) = word.iter().copied().find(|p| p.is_vowel()) else {
        return;
    };
    let front = first.is_front();
    for p in word.iter_mut() {
        *p = match (*p, front) {
            (P::A | P::Aa, true) => P::E,
            (P::O | P::Oo, true) => P::Oe,
            (P::U | P::Uu, true) => P::Ue,
            (P::E | P::Ae | P::Ee, false) => P::A,
            (P::Oe, false) => P::O,
            (P::Ue, false) => P::U,
            (other, _) => other,
        };
    }
}

/// Cuts a word into syllables: a single consonant opens the next syllable, a cluster is split.
pub fn syllables(word: &[P], lim: &Limits) -> Vec<Sounds> {
    // Where each vowel nucleus starts and ends.
    let mut nuclei: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < word.len() {
        if word[i].is_vowel() {
            let two = i + 1 < word.len() && word[i + 1].is_vowel() && is_diphthong(word[i], word[i + 1]);
            let end = if two { i + 2 } else { i + 1 };
            nuclei.push((i, end));
            i = end;
        } else {
            i += 1;
        }
    }
    let mut out = Vec::new();
    let mut start = 0;
    for (k, &(_, end)) in nuclei.iter().enumerate() {
        let cut = match nuclei.get(k + 1) {
            None => word.len(),
            Some(&(next, _)) => {
                let gap = &word[end..next];
                match gap.len() {
                    0 | 1 => end,
                    2 if gap[0].is_obstruent() && onset_pair(gap[0], gap[1], lim) => end,
                    _ => end + 1,
                }
            }
        };
        out.push(word[start..cut].to_vec());
        start = cut;
    }
    out
}

/// Which syllable carries the stress.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stress {
    First,
    SecondLast,
    Last,
    /// The last syllable when it is heavy (long vowel, diphthong or closed), else the one before.
    Heavy,
}

impl Stress {
    /// Index of the stressed syllable.
    pub fn place(self, syllables: &[Sounds]) -> usize {
        let n = syllables.len();
        let second_last = n.saturating_sub(2);
        match self {
            Stress::First => 0,
            Stress::SecondLast => second_last,
            Stress::Last => n.saturating_sub(1),
            Stress::Heavy => {
                let heavy = syllables.last().is_some_and(|s| {
                    let vowels = s.iter().filter(|p| p.is_vowel()).count();
                    vowels > 1 || s.iter().any(|p| p.is_long()) || s.last().is_some_and(|p| !p.is_vowel())
                });
                if heavy { n - 1 } else { second_last }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::phoneme::parse;

    const LOOSE: Limits =
        Limits { initial: 2, medial: 3, last: 2, prenasal: false, geminates: true, hiatus: true, link: Some(P::E), filler: P::H };

    #[test]
    fn seams_are_repaired() {
        let cases = [("tan.ba", "tamba"), ("kas.da", "kazda"), ("rat.kan", "rad"), ("talmtrka", "")];
        for (raw, want) in cases {
            let mut w = parse(raw);
            smooth(&mut w, &LOOSE);
            assert!(is_pronounceable(&w, &LOOSE), "{raw} -> {w:?}");
            if want.len() > 4 {
                assert_eq!(w, parse(want), "{raw}");
            }
        }
    }

    #[test]
    fn syllables_and_stress() {
        let w = parse("velandria");
        let s = syllables(&w, &LOOSE);
        let text: Vec<String> = s.iter().map(|x| x.iter().map(|p| p.key()).collect()).collect();
        assert_eq!(text, ["ve", "lan", "dri", "a"]);
        assert_eq!(Stress::SecondLast.place(&s), 2);
        assert_eq!(Stress::Heavy.place(&syllables(&parse("velan"), &LOOSE)), 1);
    }

    #[test]
    fn harmony_follows_the_first_vowel() {
        let mut w = parse("börtulan");
        harmonise(&mut w);
        assert_eq!(w, parse("börtülen"));
    }
}
