//! A language: a sound grammar plus a small dictionary, all drawn from one seed.

use std::collections::BTreeMap;

use crate::grammar::Grammar;
use crate::meaning::{Affix, Meaning};
use crate::phoneme::Sounds;
use crate::presets::Preset;
use crate::rng::Rng;

/// Streams keep the parts of a language independent: a longer dictionary would not change the
/// endings.
const STREAM_ACCENT: u64 = 1;
const STREAM_LEXICON: u64 = 2;
const STREAM_AFFIX: u64 = 3;
const STREAM_AUTONYM: u64 = 4;

#[derive(Clone, Debug)]
pub struct Language {
    pub seed: u64,
    pub grammar: Grammar,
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
                if !lexicon.values().any(|v| *v == w) {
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
                if forms.len() < count && !forms.contains(&e) {
                    forms.push(e);
                }
            }
            affixes.insert(affix, forms);
        }
        let autonym = grammar.root(&mut Rng::from_key(&[seed, STREAM_AUTONYM]), 2);
        Language { seed, grammar, lexicon, affixes, autonym }
    }

    /// The language's word for a meaning.
    pub fn word(&self, meaning: Meaning) -> &[crate::phoneme::P] {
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
