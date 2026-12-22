//! The sound grammar of a language: which sounds it has, how they build syllables, and how
//! words are put together. The hand-tuned grammars live in `presets.rs`.

use crate::phoneme::{Class, P, Sounds, parse};
use crate::rng::Rng;
use crate::spelling::Spelling;
use crate::word::{Limits, Stress, harmonise, is_pronounceable, smooth};

/// Sound groups with integer weights.
pub type Table = Vec<(Sounds, u32)>;

/// Reads `"l:9 br:2 -:4"`: sounds, then a weight. `-` is the empty group.
pub fn table(text: &str) -> Table {
    text.split_whitespace()
        .map(|entry| {
            let (sounds, weight) = entry.rsplit_once(':').expect("table entry needs ':weight'");
            (parse(sounds), weight.parse().expect("weight is a whole number"))
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct Grammar {
    /// Consonants that may start a word, start a later syllable, close a syllable inside a
    /// word, and end a word. `nuclei` holds the vowels and diphthongs.
    pub initials: Table,
    pub onsets: Table,
    pub nuclei: Table,
    pub codas: Table,
    pub finals: Table,
    /// How many syllables an ordinary root has, and how many the short everyday words have
    /// that place names are built with (town, river, hill, new, old).
    pub root_syllables: Vec<(u32, u32)>,
    pub short_syllables: Vec<(u32, u32)>,
    /// Endings start with a vowel this often (percent).
    pub vowel_endings: u32,
    pub limits: Limits,
    pub harmony: bool,
    pub stress: Stress,
    /// "hill white" instead of "white hill".
    pub head_first: bool,
    /// Percent of compound names for natural features that are written as two words.
    pub spaced: u32,
    pub spelling: Spelling,
}

impl Grammar {
    /// Gives a language its own accent within a preset: weights shift, and some of the rarer
    /// sounds go missing altogether.
    pub fn personalised(mut self, rng: &mut Rng) -> Grammar {
        // Decided per sound, so a missing sound is missing everywhere.
        let mut sounds: Vec<P> = Vec::new();
        for t in [&self.initials, &self.onsets, &self.codas, &self.finals] {
            for (group, weight) in t {
                if *weight <= 3 && group.len() == 1 && !sounds.contains(&group[0]) {
                    sounds.push(group[0]);
                }
            }
        }
        sounds.retain(|_| rng.chance(30));
        for t in [&mut self.initials, &mut self.onsets, &mut self.codas, &mut self.finals] {
            if t.iter().filter(|(g, _)| !g.iter().any(|p| sounds.contains(p))).count() >= 4 {
                t.retain(|(g, _)| !g.iter().any(|p| sounds.contains(p)));
            }
        }
        for t in [&mut self.initials, &mut self.onsets, &mut self.nuclei, &mut self.codas, &mut self.finals] {
            for (_, weight) in t.iter_mut() {
                *weight = (*weight * (4 + rng.below(9))).div_ceil(4); // x1 to x3
            }
        }
        self
    }

    /// A new root of `count` syllables. It always obeys the grammar's own cluster rules.
    pub fn root(&self, rng: &mut Rng, count: u32) -> Sounds {
        loop {
            let mut word: Sounds = Vec::new();
            for k in 0..count {
                let last = k + 1 == count;
                let after_vowel = word.last().is_some_and(|p| p.is_vowel());
                let onset = loop {
                    let o = rng.pick(if k == 0 { &self.initials } else { &self.onsets });
                    if k == 0 || !o.is_empty() || (after_vowel && self.limits.hiatus) || !after_vowel {
                        break o;
                    }
                };
                word.extend(onset);
                word.extend(rng.pick(&self.nuclei));
                word.extend(rng.pick(if last { &self.finals } else { &self.codas }));
            }
            if self.harmony {
                harmonise(&mut word);
            }
            smooth(&mut word, &self.limits);
            let vowels = word.iter().filter(|p| p.is_vowel()).count();
            if word.len() >= 2 && vowels >= count as usize && is_pronounceable(&word, &self.limits) && !stutters(&word) {
                return word;
            }
        }
    }

    /// A short ending such as `-an`, `-esh` or `-ko`.
    pub fn ending(&self, rng: &mut Rng) -> Sounds {
        loop {
            let mut e: Sounds = Vec::new();
            if !rng.chance(self.vowel_endings) {
                e.extend(rng.pick(&self.onsets));
            }
            e.push(rng.pick(&self.nuclei)[0].shortened());
            e.extend(rng.pick(&self.finals));
            let closed = self.finals.iter().any(|f| !f.0.is_empty());
            // A bare vowel is too little to recognise where the language has closed syllables.
            if e.len() >= 2 && e.len() <= 4 || (!closed && self.vowel_endings > 0 && e.len() == 1) {
                return e;
            }
        }
    }
}

/// "lalal", "sisas": the same consonant three times, or the same syllable twice in a row.
pub fn stutters(word: &[P]) -> bool {
    let consonants: Vec<P> = word.iter().copied().filter(|p| !p.is_vowel()).collect();
    let thrice = consonants.iter().any(|c| consonants.iter().filter(|d| *d == c).count() >= 3);
    let twice = word.windows(4).any(|w| w[..2] == w[2..] && w[0].class() != Class::Vowel);
    thrice || twice
}
