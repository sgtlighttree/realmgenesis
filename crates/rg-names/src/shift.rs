//! Sound changes: how a language turns into a related one.
//!
//! A change hits every word that has the sound in the right place, so two related languages
//! differ in a regular way and a reader can learn to see through it: where one coast has
//! "Karat", the next has "Kharad", and "Tomak" there is "Thomag" here.

use crate::phoneme::{Class, P, Sounds};
use crate::word::{Limits, syllables};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum Shift {
    VoiceInside,
    LoosenInside,
    BreatheStart,
    SoftenK,
    HushS,
    SToH,
    DropH,
    DropLastVowel,
    DevoiceEnd,
    RaiseVowels,
    BreakLong,
    MergeDiphthongs,
    ZToR,
    LToU,
    FrontBeforeI,
    DropMiddleVowel,
    HardenTh,
    WToV,
    DropPrenasal,
    Unround,
    PropS,
    LToR,
    RoundA,
    FrontU,
    LoosenEnd,
    DropRBeforeConsonant,
    SplitEnd,
}

impl Shift {
    #[rustfmt::skip]
    pub const ALL: [Shift; 27] = [
        Shift::VoiceInside, Shift::LoosenInside, Shift::BreatheStart, Shift::SoftenK, Shift::HushS, Shift::SToH,
        Shift::DropH, Shift::DropLastVowel, Shift::DevoiceEnd, Shift::RaiseVowels, Shift::BreakLong,
        Shift::MergeDiphthongs, Shift::ZToR, Shift::LToU, Shift::FrontBeforeI, Shift::DropMiddleVowel,
        Shift::HardenTh, Shift::WToV, Shift::DropPrenasal, Shift::Unround, Shift::PropS, Shift::LToR,
        Shift::RoundA, Shift::FrontU, Shift::LoosenEnd, Shift::DropRBeforeConsonant, Shift::SplitEnd,
    ];

    /// The rule in words, for a tooltip or the design doc.
    pub fn rule(self) -> &'static str {
        match self {
            Shift::VoiceInside => "p, t, k became b, d, g between vowels",
            Shift::LoosenInside => "b, d, g became v, dh, gh between vowels",
            Shift::BreatheStart => "p, t, k became f, th, kh at the start of words",
            Shift::SoftenK => "k, g became ch, j before e and i",
            Shift::HushS => "s, z became sh, zh before i",
            Shift::SToH => "s became h at the start of words",
            Shift::DropH => "h was lost",
            Shift::DropLastVowel => "short vowels at the end of longer words were lost",
            Shift::DevoiceEnd => "b, d, g, v, z became p, t, k, f, s at the end of words",
            Shift::RaiseVowels => "e, o became i, u after the first syllable",
            Shift::BreakLong => "long vowels broke into ei, au and ou",
            Shift::MergeDiphthongs => "ai, au, ei became long e, o, i",
            Shift::ZToR => "s, z became r between vowels",
            Shift::LToU => "l became u after a, e, o when no vowel followed",
            Shift::FrontBeforeI => "a, o, u became e, ö, ü when the next syllable had i",
            Shift::DropMiddleVowel => "the second vowel of long words was lost",
            Shift::HardenTh => "th, dh became t, d",
            Shift::WToV => "w became v",
            Shift::DropPrenasal => "mb, nd, ng became b, d, g at the start of words",
            Shift::Unround => "ö, ü became e, i",
            Shift::PropS => "words starting with s and a consonant took an e in front",
            Shift::LToR => "l became r between vowels",
            Shift::RoundA => "a became o in the first syllable",
            Shift::FrontU => "u became ü",
            Shift::LoosenEnd => "k, g became kh, and p, b became f, at the end of words",
            Shift::DropRBeforeConsonant => "r was lost before consonants, and the vowel before it grew long",
            Shift::SplitEnd => "clusters at the end of words took a vowel in the middle",
        }
    }

    /// Some losses leave clusters the parent language did not allow.
    pub fn widen(self, lim: &mut Limits) {
        match self {
            Shift::DropLastVowel => lim.last = lim.last.max(1),
            Shift::DropMiddleVowel => lim.medial = lim.medial.max(2),
            _ => {}
        }
    }

    pub fn apply(self, word: &mut Sounds, lim: &Limits) {
        let n = word.len();
        let old = word.clone();
        let vowel = |i: usize| old.get(i).is_some_and(|p| p.is_vowel());
        let between = |i: usize| i > 0 && vowel(i - 1) && vowel(i + 1);
        let front = |i: usize| old.get(i).is_some_and(|p| p.is_front());
        let is_i = |i: usize| matches!(old.get(i), Some(P::I | P::Ii));
        // Replaces each sound for which `f` has an answer.
        let mut each = |f: &dyn Fn(usize, P) -> Option<P>| {
            for (i, p) in word.iter_mut().enumerate() {
                if let Some(new) = f(i, *p) {
                    *p = new;
                }
            }
        };
        match self {
            Shift::VoiceInside => each(&|i, p| (matches!(p, P::P | P::T | P::K) && between(i)).then(|| p.voiced())),
            Shift::LoosenInside => each(&|i, p| match p {
                P::B if between(i) => Some(P::V),
                P::D if between(i) => Some(P::Dh),
                P::G if between(i) => Some(P::Gh),
                _ => None,
            }),
            Shift::BreatheStart => each(&|i, p| match p {
                P::P if i == 0 && vowel(1) => Some(P::F),
                P::T if i == 0 && vowel(1) => Some(P::Th),
                P::K if i == 0 && vowel(1) => Some(P::Kh),
                _ => None,
            }),
            Shift::SoftenK => each(&|i, p| match p {
                P::K if front(i + 1) => Some(P::Ch),
                P::G if front(i + 1) => Some(P::J),
                _ => None,
            }),
            Shift::HushS => each(&|i, p| match p {
                P::S if is_i(i + 1) => Some(P::Sh),
                P::Z if is_i(i + 1) => Some(P::Zh),
                _ => None,
            }),
            Shift::SToH => each(&|i, p| (p == P::S && i == 0 && vowel(1)).then_some(P::H)),
            Shift::DropH => word.retain(|p| *p != P::H),
            Shift::DropLastVowel => {
                if n >= 4 && vowel(n - 1) && !vowel(n - 2) && !old[n - 1].is_long() && old[..n - 2].iter().filter(|p| p.is_vowel()).count() >= 2 {
                    word.pop();
                }
            }
            Shift::DevoiceEnd => each(&|i, p| (i + 1 == n && p.is_obstruent()).then(|| p.devoiced())),
            Shift::RaiseVowels => {
                let first = old.iter().position(|p| p.is_vowel()).unwrap_or(0);
                each(&|i, p| match p {
                    P::E if i > first + 1 => Some(P::I),
                    P::O if i > first + 1 => Some(P::U),
                    _ => None,
                });
            }
            Shift::BreakLong => {
                *word = old
                    .iter()
                    .flat_map(|p| match p {
                        P::Aa => vec![P::A, P::U],
                        P::Ee | P::Ii => vec![P::E, P::I],
                        P::Oo | P::Uu => vec![P::O, P::U],
                        other => vec![*other],
                    })
                    .collect();
            }
            Shift::MergeDiphthongs => {
                for i in (0..n.saturating_sub(1)).rev() {
                    let merged = match (word[i], word[i + 1]) {
                        (P::A, P::I) => P::Ee,
                        (P::A, P::U) => P::Oo,
                        (P::E, P::I) => P::Ii,
                        _ => continue,
                    };
                    word[i] = merged;
                    word.remove(i + 1);
                }
            }
            Shift::ZToR => each(&|i, p| (matches!(p, P::S | P::Z) && between(i)).then_some(P::R)),
            Shift::LToU => each(&|i, p| {
                let open = i > 0 && matches!(old[i - 1], P::A | P::E | P::O) && (i < 2 || !vowel(i - 2));
                (p == P::L && open && !vowel(i + 1) && old.get(i + 1) != Some(&P::L)).then_some(P::U)
            }),
            Shift::FrontBeforeI => {
                each(&|i, p| {
                    let next = (i + 1..n).find(|&j| vowel(j))?;
                    if next == i + 1 || !is_i(next) {
                        return None;
                    }
                    match p {
                        P::A => Some(P::E),
                        P::O => Some(P::Oe),
                        P::U => Some(P::Ue),
                        _ => None,
                    }
                });
            }
            Shift::DropMiddleVowel => {
                let parts = syllables(&old, lim);
                if parts.len() >= 3 && parts[1].last().is_some_and(|p| p.is_vowel() && !p.is_long()) && parts[1].len() == 2 {
                    word.remove(parts[0].len() + 1);
                }
            }
            Shift::HardenTh => each(&|_, p| match p {
                P::Th => Some(P::T),
                P::Dh => Some(P::D),
                _ => None,
            }),
            Shift::WToV => each(&|_, p| (p == P::W).then_some(P::V)),
            Shift::DropPrenasal => {
                if n > 2 && old[0].class() == Class::Nasal && old[1].is_obstruent() {
                    word.remove(0);
                }
            }
            Shift::Unround => each(&|_, p| match p {
                P::Oe => Some(P::E),
                P::Ue => Some(P::I),
                _ => None,
            }),
            Shift::PropS => {
                if n > 2 && matches!(old[0], P::S | P::Sh) && !vowel(1) {
                    word.insert(0, P::E);
                }
            }
            Shift::LToR => each(&|i, p| (p == P::L && between(i)).then_some(P::R)),
            Shift::RoundA => {
                let first = old.iter().position(|p| p.is_vowel());
                each(&|i, p| match p {
                    P::A if Some(i) == first => Some(P::O),
                    P::Aa if Some(i) == first => Some(P::Oo),
                    _ => None,
                });
            }
            Shift::FrontU => each(&|i, p| (p == P::U && !vowel(i + 1) && (i == 0 || !vowel(i - 1))).then_some(P::Ue)),
            Shift::LoosenEnd => each(&|i, p| match p {
                P::K | P::G if i + 1 == n && i > 0 && vowel(i - 1) => Some(P::Kh),
                P::P | P::B if i + 1 == n && i > 0 && vowel(i - 1) => Some(P::F),
                _ => None,
            }),
            Shift::DropRBeforeConsonant => {
                for i in (1..n.saturating_sub(1)).rev() {
                    // Only after a lone vowel: "air" + consonant would leave three vowel sounds.
                    let lone = vowel(i - 1) && (i < 2 || !vowel(i - 2));
                    if old[i] == P::R && lone && !vowel(i + 1) {
                        word[i - 1] = old[i - 1].lengthened();
                        word.remove(i);
                    }
                }
            }
            Shift::SplitEnd => {
                if n >= 3 && !vowel(n - 1) && !vowel(n - 2) && vowel(n - 3) {
                    word.insert(n - 1, old[n - 3].shortened());
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::phoneme::parse;
    use crate::presets::Preset;

    #[test]
    fn rules_do_what_they_say() {
        let lim = Preset::Brook.grammar().limits;
        let cases = [
            (Shift::VoiceInside, "takapan", "tagaban"),
            (Shift::BreatheStart, "tarat", "tharat"),
            (Shift::SoftenK, "kiga", "chiga"),
            (Shift::DropLastVowel, "marano", "maran"),
            (Shift::DropLastVowel, "mara", "mara"),
            (Shift::BreakLong, "taalii", "taulei"),
            (Shift::MergeDiphthongs, "taulei", "toolii"),
            (Shift::LToU, "kaltel", "kauteu"),
            (Shift::FrontBeforeI, "morulin", "morülin"),
            (Shift::DropMiddleVowel, "tarano", "tarno"),
            (Shift::DropPrenasal, "m.bara", "bara"),
            (Shift::PropS, "stara", "estara"),
            (Shift::DropRBeforeConsonant, "karturk", "kaatuuk"),
            (Shift::SplitEnd, "burk", "buruk"),
            (Shift::LoosenEnd, "dak", "dakh"),
        ];
        for (shift, before, after) in cases {
            let mut w = parse(before);
            shift.apply(&mut w, &lim);
            assert_eq!(w, parse(after), "{shift:?}");
        }
    }
}
