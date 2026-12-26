//! The names of one world: which culture speaks what, and who already has which name.
//!
//! Three wishes pull against each other: a name should depend only on its own feature, adding a
//! feature should never rename another, and no two features should share a name. All three at
//! once are impossible (there are more possible features than names), so the book keeps the
//! first two whenever it can and gives way in a fixed manner when two features want one name:
//!
//! - [`NameBook::name_all`] treats its requests as a set. Their order has no effect.
//! - Within one call, the lower feature id keeps the name and the other takes its next choice.
//! - A name already in the book is never taken away.
//!
//! The book is meant to be saved with the world ([`NameBook::names`], [`NameBook::restore`]).

use std::collections::BTreeMap;

use crate::feature::{Kind, Name, Setting, propose};
use crate::filter::is_acceptable;
use crate::language::{Distance, Language};
use crate::presets::Preset;
use crate::rng::Rng;

const STREAM_LANGUAGE: u64 = 0x4C41_4E47;
const STREAM_NAME: u64 = 0x4E41_4D45;

/// Identifies a feature. Derive the id from something that stays put, such as the feature's
/// position; a list index renames everything behind an inserted entry.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Key {
    pub culture: u32,
    pub kind: Kind,
    pub id: u64,
}

impl Key {
    /// Who goes first when two features want one name.
    fn rank(&self) -> (u64, Kind, u32) {
        (self.id, self.kind, self.culture)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Request {
    pub key: Key,
    pub setting: Setting,
}

#[derive(Clone, Debug)]
pub struct NameBook {
    seed: u64,
    cultures: BTreeMap<u32, Language>,
    /// Sorted by `Key::rank`.
    names: BTreeMap<(u64, Kind, u32), Name>,
    /// How many features use a name, by lower-case ASCII spelling, so "Tarén" and "Taren" count
    /// as the same. Above 1 only when the user gave two features one name by hand.
    taken: BTreeMap<String, u32>,
}

fn folded(ascii: &str) -> String {
    ascii.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>().to_lowercase()
}

impl NameBook {
    pub fn new(world_seed: u64) -> NameBook {
        NameBook { seed: world_seed, cultures: BTreeMap::new(), names: BTreeMap::new(), taken: BTreeMap::new() }
    }

    fn language_seed(&self, culture: u32) -> u64 {
        Rng::from_key(&[self.seed, STREAM_LANGUAGE, culture as u64]).next_u64()
    }

    /// Gives a culture a language of its own.
    pub fn add_culture(&mut self, culture: u32, preset: Preset) -> &Language {
        let language = Language::new(self.language_seed(culture), preset);
        self.cultures.entry(culture).or_insert(language)
    }

    /// Gives a culture a language descended from its neighbour's. Panics when the parent has
    /// no language yet. Follow the same tree every time: the parent is part of the input.
    pub fn add_related_culture(&mut self, culture: u32, parent: u32, distance: Distance) -> &Language {
        let parent = self.language(parent).expect("the parent culture has a language");
        let language = parent.daughter(self.language_seed(culture), distance);
        self.cultures.entry(culture).or_insert(language)
    }

    pub fn language(&self, culture: u32) -> Option<&Language> {
        self.cultures.get(&culture)
    }

    /// Names a set of features and returns the names in the order of the requests.
    /// The result does not depend on that order. Panics when a culture was never added.
    pub fn name_all(&mut self, requests: &[Request]) -> Vec<Name> {
        let mut order: Vec<&Request> = requests.iter().collect();
        order.sort_by_key(|r| r.key.rank());
        for r in order {
            if !self.names.contains_key(&r.key.rank()) {
                let name = self.first_free(r);
                self.restore(r.key, name);
            }
        }
        requests.iter().map(|r| self.names[&r.key.rank()].clone()).collect()
    }

    /// Names one feature.
    pub fn name(&mut self, key: Key, setting: Setting) -> Name {
        self.name_all(&[Request { key, setting }]).remove(0)
    }

    /// The best choice nobody else has.
    fn first_free(&self, r: &Request) -> Name {
        let mut fallback = None;
        for attempt in 0..400 {
            if let Some(name) = self.choice(r, attempt) {
                if !self.taken.contains_key(&folded(&name.ascii)) {
                    return name;
                }
                fallback.get_or_insert(name);
            }
        }
        let Some(base) = fallback else {
            // This language can't make a name of this kind: an old root without a meaning then.
            let r = Request { key: Key { kind: Kind::Religion, ..r.key }, ..*r };
            let free = |name: &Name| !self.taken.contains_key(&folded(&name.ascii));
            return (0..).find_map(|attempt| self.choice(&r, attempt).filter(free)).expect("every language has roots");
        };
        // Only a world with an absurd number of names gets here: count up "Taren II", "Taren III".
        (2..)
            .map(|n| {
                let numeral = roman(n);
                Name { text: format!("{} {numeral}", base.text), ascii: format!("{} {numeral}", base.ascii), ..base.clone() }
            })
            .find(|name| !self.taken.contains_key(&folded(&name.ascii)))
            .expect("the numbers do not run out")
    }

    /// The `attempt`-th choice of a feature, whether or not it is taken. `None` when that
    /// proposal is too long, unsayable or filtered.
    pub fn choice(&self, r: &Request, attempt: u32) -> Option<Name> {
        let key = r.key;
        let language = self.cultures.get(&key.culture).unwrap_or_else(|| panic!("culture {} has no language", key.culture));
        let mut rng = Rng::from_key(&[self.seed, STREAM_NAME, key.culture as u64, key.kind as u64, key.id, attempt as u64]);
        propose(language, &mut rng, key.kind, key.id, attempt, &r.setting).filter(|n| is_acceptable(&n.ascii))
    }

    /// The feature's next choice after the name `now` that nobody has; from the start when `now`
    /// isn't one of its choices.
    pub fn next_choice(&self, r: &Request, now: &str) -> Option<Name> {
        let (mut first, mut passed) = (None, false);
        for name in (0..400).filter_map(|attempt| self.choice(r, attempt)) {
            if name.text == now {
                passed = true;
            } else if !self.taken.contains_key(&folded(&name.ascii)) {
                if passed {
                    return Some(name);
                }
                first.get_or_insert(name);
            }
        }
        first
    }

    /// Every name in the book, for saving.
    pub fn names(&self) -> impl Iterator<Item = (Key, &Name)> {
        self.names.iter().map(|(&(id, kind, culture), name)| (Key { culture, kind, id }, name))
    }

    /// Puts a saved or hand-written name in the book. It replaces the feature's current name
    /// and is not checked: the user may call a town anything.
    pub fn restore(&mut self, key: Key, name: Name) {
        *self.taken.entry(folded(&name.ascii)).or_insert(0) += 1;
        if let Some(old) = self.names.insert(key.rank(), name) {
            let old = folded(&old.ascii);
            let users = self.taken.get_mut(&old).expect("every name in the book is counted");
            *users -= 1;
            if *users == 0 {
                self.taken.remove(&old);
            }
        }
    }
}

fn roman(mut n: u32) -> String {
    #[rustfmt::skip]
    const DIGITS: [(u32, &str); 13] = [
        (1000, "M"), (900, "CM"), (500, "D"), (400, "CD"), (100, "C"), (90, "XC"), (50, "L"),
        (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I"),
    ];
    let mut out = String::new();
    for (value, digit) in DIGITS {
        while n >= value {
            out.push_str(digit);
            n -= value;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn roman_numerals() {
        assert_eq!(super::roman(2), "II");
        assert_eq!(super::roman(1949), "MCMXLIX");
    }
}
