//! A language: a sound grammar plus a small dictionary, all drawn from one seed.

use std::collections::BTreeMap;

use crate::feature::{Kind, Setting, propose};
use crate::filter::is_acceptable;
use crate::grammar::{Grammar, stutters};
use crate::meaning::{Affix, Meaning};
use crate::phoneme::{P, Sounds};
use crate::presets::Preset;
use crate::rng::Rng;
use crate::shift::Shift;
use crate::spelling::capitalise;
use crate::word::is_pronounceable;

/// Streams keep the parts of a language independent: a longer dictionary would not change the
/// endings.
const STREAM_ACCENT: u64 = 1;
const STREAM_LEXICON: u64 = 2;
const STREAM_AFFIX: u64 = 3;
const STREAM_AUTONYM: u64 = 4;
const STREAM_HISTORY: u64 = 5;

/// How long ago two related languages parted.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Distance {
    /// Neighbours who understand each other.
    Dialect,
    /// The family likeness is plain to see.
    Sister,
    /// One has to know the rules to see it.
    Cousin,
}

#[derive(Clone, Debug)]
pub struct Language {
    pub seed: u64,
    pub grammar: Grammar,
    /// The sound changes since the family's first language, oldest first.
    pub changes: Vec<Shift>,
    lexicon: BTreeMap<Meaning, Sounds>,
    affixes: BTreeMap<Affix, Vec<Sounds>>,
    /// The root of what the speakers call themselves.
    pub autonym: Sounds,
}

impl Language {
    /// A language with the flavour of `preset`. Two seeds give two different languages of the
    /// same flavour.
    pub fn new(seed: u64, preset: Preset) -> Language {
        let grammar = preset.grammar().personalised(&mut Rng::from_key(&[seed, STREAM_ACCENT]));
        Language::from_grammar(seed, grammar)
    }

    pub(crate) fn from_grammar(seed: u64, grammar: Grammar) -> Language {
        let mut lexicon: BTreeMap<Meaning, Sounds> = BTreeMap::new();
        for &meaning in Meaning::ALL {
            let mut rng = Rng::from_key(&[seed, STREAM_LEXICON, meaning as u64]);
            // Two meanings never share a word in a fresh language.
            let word = loop {
                let count = *rng.pick(&grammar.short_syllables);
                let w = grammar.root(&mut rng, count);
                if !lexicon.values().any(|v| *v == w) && is_acceptable(&grammar.spelling.write(&w).1) {
                    break w;
                }
            };
            lexicon.insert(meaning, word);
        }
        let mut affixes: BTreeMap<Affix, Vec<Sounds>> = BTreeMap::new();
        for (affix, count) in Affix::ALL {
            let mut rng = Rng::from_key(&[seed, STREAM_AFFIX, affix as u64]);
            let mut forms: Vec<Sounds> = Vec::new();
            // A small inventory may not have enough different endings, hence the bounded loop.
            for _ in 0..count * 20 {
                let e = grammar.ending(&mut rng);
                let fit = !stutters(&e) && is_acceptable(&grammar.spelling.write(&e).1);
                if forms.len() < count && !forms.contains(&e) && fit {
                    forms.push(e);
                }
            }
            affixes.insert(affix, forms);
        }
        let mut new = Language { seed, grammar, changes: Vec::new(), lexicon, affixes, autonym: Sounds::new() };
        new.choose_autonym();
        new
    }

    /// A related language. It inherits every word, runs them all through a few new sound
    /// changes, and swaps some of the dictionary for words of its own.
    pub fn daughter(&self, seed: u64, distance: Distance) -> Language {
        let mut rng = Rng::from_key(&[seed, STREAM_HISTORY]);
        let (shift_count, replaced) = match distance {
            Distance::Dialect => (2, 6),
            Distance::Sister => (4, 14),
            Distance::Cousin => (7, 28),
        };
        let mut new = self.clone();
        new.seed = seed;
        let mut left: Vec<Shift> = Shift::ALL.into_iter().filter(|s| !self.changes.contains(s)).collect();
        let mut picked = 0;
        while picked < shift_count && !left.is_empty() {
            let shift = left.remove(rng.below(left.len() as u32) as usize);
            let mut next = new.clone();
            shift.widen(&mut next.grammar.limits);
            next.changes.push(shift);
            let (limits, spelling) = (next.grammar.limits, next.grammar.spelling.clone());
            for word in next.lexicon.values_mut().chain(next.affixes.values_mut().flatten()).chain([&mut next.autonym]) {
                let mut changed = word.clone();
                shift.apply(&mut changed, &limits);
                next.grammar.repair(&mut changed);
                // A word may not wear away to nothing or turn into a tongue-twister.
                let sayable = is_pronounceable(&changed, &limits) && (!stutters(&changed) || stutters(word));
                // Nor into a word that the filter would then refuse in every name made with it: a
                // language without a word for the sea could never name one.
                if changed.len() >= word.len().min(2) && sayable && is_acceptable(&spelling.write(&changed).1) {
                    *word = changed;
                }
            }
            // Skip changes this language has hardly any use for (no w: "w became v").
            let touched = next.lexicon.iter().filter(|(m, w)| new.lexicon[m] != **w).count();
            if touched * 100 >= new.lexicon.len() * 6 {
                new = next;
                picked += 1;
            }
        }
        for &meaning in Meaning::ALL {
            let mut rng = Rng::from_key(&[seed, STREAM_LEXICON, meaning as u64]);
            if rng.chance(replaced) {
                let count = *rng.pick(&new.grammar.short_syllables);
                let word = loop {
                    let w = new.root(&mut rng, count);
                    if is_acceptable(&new.spell(&w).1) {
                        break w;
                    }
                };
                new.lexicon.insert(meaning, word);
            }
        }
        // Most branches of a family have their own name for themselves.
        if rng.chance(60) || !new.autonym_is_fit() || new.people().1 == self.people().1 {
            new.choose_autonym();
        }
        new
    }

    /// What the speakers call themselves: (display, ASCII).
    pub fn people(&self) -> (String, String) {
        let mut own = self.autonym.clone();
        own.extend(&self.affix(Affix::Folk)[0]);
        self.grammar.repair(&mut own);
        let (display, ascii) = self.spell(&own);
        (capitalise(&display), capitalise(&ascii))
    }

    /// The people's name must pass as the name of a feature, because glosses quote it.
    fn autonym_is_fit(&self) -> bool {
        let first = propose(self, &mut Rng::from_key(&[]), Kind::People, 0, 0, &Setting::default());
        first.is_some_and(|n| is_acceptable(&n.ascii))
    }

    fn choose_autonym(&mut self) {
        let mut rng = Rng::from_key(&[self.seed, STREAM_AUTONYM]);
        for attempt in 1.. {
            self.autonym = self.root(&mut rng, 2);
            if self.autonym_is_fit() {
                return;
            }
            // Nothing goes with this ending ("-roron" stutters by itself), so try another.
            if attempt % 100 == 0 {
                let ending = self.grammar.ending(&mut rng);
                self.affixes.get_mut(&Affix::Folk).expect("every language has every ending")[0] = ending;
            }
        }
    }

    /// (display, ASCII), lower case.
    pub fn spell(&self, word: &[P]) -> (String, String) {
        self.grammar.spelling.write(word)
    }

    /// A new root in this language: made the way the family's first language made them, then
    /// aged by every sound change since.
    pub fn root(&self, rng: &mut Rng, syllables: u32) -> Sounds {
        loop {
            let mut word = self.grammar.root(rng, syllables);
            for shift in &self.changes {
                shift.apply(&mut word, &self.grammar.limits);
                self.grammar.repair(&mut word);
            }
            if word.len() >= 2 && is_pronounceable(&word, &self.grammar.limits) {
                return word;
            }
        }
    }

    /// The language's word for a meaning.
    pub fn word(&self, meaning: Meaning) -> &[P] {
        &self.lexicon[&meaning]
    }

    /// The variants of an ending.
    pub fn affix(&self, affix: Affix) -> &[Sounds] {
        &self.affixes[&affix]
    }

    /// The dictionary as it is written: (meaning, display spelling).
    pub fn dictionary(&self) -> Vec<(Meaning, String)> {
        self.lexicon.iter().map(|(m, w)| (*m, self.grammar.spelling.write(w).0)).collect()
    }
}
