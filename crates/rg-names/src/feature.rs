//! From a language to the name of one feature: which parts are joined, and what they mean.

use crate::filter::is_acceptable;
use crate::language::Language;
use crate::meaning::{Affix, Meaning, Role};
use crate::phoneme::{P, Sounds};
use crate::rng::Rng;
use crate::spelling::{capitalise, say};
use crate::word::{is_pronounceable, syllables};

/// What is being named.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Kind {
    Settlement,
    River,
    Mountain,
    Sea,
    Region,
    State,
    /// Id 0 is the people who speak the language; other ids are their branches and tribes.
    People,
    Person,
    // New kinds go at the end: the number is part of what a name is made from.
    Lake,
    /// A volcano, a pass, falls, a ruin: anything else that stands somewhere.
    Landmark,
    Religion,
    Fjord,
}

impl Kind {
    pub const ALL: [Kind; 12] = [
        Kind::Settlement,
        Kind::River,
        Kind::Mountain,
        Kind::Sea,
        Kind::Region,
        Kind::State,
        Kind::People,
        Kind::Person,
        Kind::Lake,
        Kind::Landmark,
        Kind::Religion,
        Kind::Fjord,
    ];

    /// Shortest and longest display name, in letters (spaces and apostrophes included).
    pub fn length(self) -> (usize, usize) {
        match self {
            Kind::Settlement | Kind::River => (3, 12),
            Kind::Mountain | Kind::Sea | Kind::Lake | Kind::Region | Kind::State | Kind::Landmark | Kind::Religion | Kind::Fjord => (4, 14),
            Kind::People => (4, 12),
            Kind::Person => (6, 20),
        }
    }
}

/// What the place is like, so that a harbour town is not called "high peak". It is part of the
/// input: the same feature with a different setting may get a different name, so pass facts that
/// do not change.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub struct Setting {
    pub coast: bool,
    pub river: bool,
    pub hills: bool,
    pub forest: bool,
    pub cold: bool,
    pub dry: bool,
}

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Name {
    /// The spelling for the map: "Caláren".
    pub text: String,
    /// The same in plain ASCII letters: "Calaren".
    pub ascii: String,
    /// How to say it, for English readers: "kah-LAH-rehn".
    pub say: String,
    /// What it means, where it means something: "white hill".
    pub gloss: Option<String>,
}

/// A name before spelling: the sounds of each written word.
struct Draft {
    words: Vec<Sounds>,
    gloss: Option<String>,
}

use Meaning::*;

/// Words that can describe a place, with weights.
#[rustfmt::skip]
const QUALITIES: [(Meaning, u32); 14] = [
    (New, 7), (Old, 6), (Great, 4), (Little, 3), (White, 6), (Black, 6), (Red, 5), (Green, 5),
    (Golden, 2), (Cold, 3), (Deep, 3), (High, 4), (Bright, 3), (Long, 4),
];
#[rustfmt::skip]
const THINGS: [(Meaning, u32); 19] = [
    (King, 5), (God, 3), (Wolf, 4), (Bear, 3), (Eagle, 3), (Horse, 4), (Fish, 3), (Bull, 3),
    (Snake, 2), (Raven, 3), (Oak, 4), (Pine, 3), (Reed, 3), (Salt, 3), (Iron, 3), (Stone, 4),
    (Sun, 2), (Wind, 2), (Water, 2),
];
const DIRECTIONS: [(Meaning, u32); 4] = [(North, 1), (South, 1), (East, 1), (West, 1)];
/// Names people hope will come true.
#[rustfmt::skip]
const PERSONAL: [(Meaning, u32); 20] = [
    (Brave, 5), (Wise, 5), (Swift, 4), (Kind, 4), (Bright, 4), (Golden, 2), (Wolf, 3), (Bear, 3),
    (Eagle, 3), (Raven, 2), (Horse, 2), (Sun, 3), (Moon, 3), (Star, 4), (Storm, 2), (Spear, 3),
    (Shield, 3), (Iron, 2), (Oak, 2), (Fire, 3),
];

/// The gloss of two meanings joined: "white hill", "wolf's hill", "salt road".
fn join_gloss(modifier: Meaning, head: Meaning) -> String {
    let mark = if modifier.role() == Role::Being { "'s" } else { "" };
    format!("{}{} {}", modifier.english(), mark, head.english())
}

fn boost(items: &mut [(Meaning, u32)], wanted: &[Meaning], factor: u32) {
    for (m, weight) in items.iter_mut() {
        if wanted.contains(m) {
            *weight *= factor;
        }
    }
}

/// A describing word that suits the setting and does not repeat the head.
fn modifier(rng: &mut Rng, setting: &Setting, head: Meaning) -> Meaning {
    let mut items: Vec<(Meaning, u32)> = QUALITIES.iter().chain(&THINGS).chain(&DIRECTIONS).copied().collect();
    if setting.cold {
        boost(&mut items, &[Cold, White, Wolf, Bear, Pine, North], 3);
    }
    if setting.dry {
        boost(&mut items, &[Red, Golden, Sun, Salt, Snake], 4);
        items.retain(|i| !matches!(i.0, Green | Fish | Reed | Oak | Pine));
    }
    if setting.forest {
        boost(&mut items, &[Green, Oak, Pine, Bear, Raven], 3);
    }
    if setting.coast {
        boost(&mut items, &[Salt, Fish, Wind, Storm], 3);
    }
    items.retain(|i| match i.0 {
        Stone | Water => !matches!(head, Peak | Mountain | Hill | River | Sea | Lake),
        High => !matches!(head, River | Sea | Haven | Ford | Valley),
        Deep => matches!(head, River | Sea | Ford | Valley | Haven | Forest | Water),
        Fish | Reed => !matches!(head, Peak | Mountain | Hill | Tower),
        // "New mountain" and "little sea" are jokes, not names.
        New | Little => !matches!(head, Peak | Mountain | River | Sea | Water),
        _ => true,
    });
    *rng.pick(&items)
}

fn settlement_head(rng: &mut Rng, setting: &Setting) -> Meaning {
    let mut heads = vec![(Town, 8), (Fort, 6), (Market, 3), (Gate, 3), (Tower, 3), (Hall, 4), (Field, 4), (Road, 1), (Spring, 2)];
    if setting.coast {
        heads.extend([(Haven, 14), (Coast, 4), (Island, 2)]);
    }
    if setting.river {
        heads.extend([(Ford, 9), (Bridge, 7), (Water, 3)]);
    }
    if setting.hills {
        heads.extend([(Hill, 9), (Stone, 5), (Valley, 5)]);
    }
    if setting.forest {
        heads.extend([(Forest, 7)]);
    }
    *rng.pick(&heads)
}

fn region_head(rng: &mut Rng, setting: &Setting) -> Meaning {
    let mut heads = vec![(Land, 9), (Field, 4), (Valley, 3)];
    if setting.coast {
        heads.push((Coast, 8));
    }
    if setting.hills {
        heads.push((Hill, 7));
    }
    if setting.forest {
        heads.push((Forest, 9));
    }
    if setting.dry {
        heads.push((Waste, 9));
    } else {
        heads.push((Marsh, 2));
    }
    *rng.pick(&heads)
}

/// Joins two parts in the language's own order, as one word or as two.
fn compound(lang: &Language, modifier: &[P], head: &[P], spaced: bool) -> Vec<Sounds> {
    let (first, second) = if lang.grammar.head_first { (head, modifier) } else { (modifier, head) };
    if spaced {
        vec![first.to_vec(), second.to_vec()]
    } else {
        vec![[first, second].concat()]
    }
}

fn affix<'a>(lang: &'a Language, rng: &mut Rng, which: Affix) -> &'a Sounds {
    let forms = lang.affix(which);
    &forms[rng.below(forms.len() as u32) as usize]
}

/// A root nobody remembers the meaning of. Most old names are like this.
fn opaque(lang: &Language, rng: &mut Rng) -> Sounds {
    let count = *rng.pick(&lang.grammar.root_syllables);
    lang.root(rng, count)
}

fn plain(word: Sounds) -> Draft {
    Draft { words: vec![word], gloss: None }
}

/// "Tarel's ford": an old root in front of a word with a meaning.
fn named_after(lang: &Language, rng: &mut Rng, head: Meaning, possessive: bool, spaced: bool) -> Draft {
    // The gloss shows the root on its own, so it has to pass for a name on its own.
    let owner = loop {
        let root = opaque(lang, rng);
        if root.len() >= 3 && is_acceptable(&lang.spell(&root).1) {
            break root;
        }
    };
    let shown = capitalise(&lang.spell(&owner).0);
    let gloss = if possessive { format!("{shown}'s {}", head.english()) } else { format!("{} {shown}", head.english()) };
    Draft { words: compound(lang, &owner, lang.word(head), spaced), gloss: Some(gloss) }
}

fn meaningful(lang: &Language, modifier: Meaning, head: Meaning, spaced: bool) -> Draft {
    Draft {
        words: compound(lang, lang.word(modifier), lang.word(head), spaced),
        gloss: Some(join_gloss(modifier, head)),
    }
}

/// How a kind builds its names; the weights below say how often.
#[derive(Clone, Copy)]
enum Pattern {
    /// Two words of the dictionary: "white hill".
    Meaningful,
    /// An old root and a word of the dictionary: "Tarel's ford".
    Named,
    /// An old root, usually with a place ending. No gloss.
    Opaque,
    /// A dictionary word with a place ending: "oak place".
    PlaceOf,
    /// The land of the people who speak the language.
    Homeland,
}

/// The `attempt`-th proposal for a feature. Attempt 0 is what it is called unless that name is
/// taken, too long or filtered. `None` when the proposal breaks a rule of its own.
pub fn propose(lang: &Language, rng: &mut Rng, kind: Kind, id: u64, attempt: u32, setting: &Setting) -> Option<Name> {
    use Pattern::*;
    let spaced = rng.chance(lang.grammar.spaced);
    // Two dictionary words give a few hundred names, old roots many thousands. So a feature
    // that lost its first choices moves on to old roots.
    let late = attempt >= 3;
    let common = |w: u32| if late { 0 } else { w };
    let draft = match kind {
        Kind::Settlement => {
            let head = settlement_head(rng, setting);
            match rng.pick(&[(Meaningful, common(34)), (Named, 26), (Opaque, 32), (PlaceOf, common(8))]) {
                Meaningful => meaningful(lang, modifier(rng, setting, head), head, false),
                Named => named_after(lang, rng, head, true, false),
                PlaceOf => {
                    let what = modifier(rng, setting, Field);
                    let ending = affix(lang, rng, Affix::Place);
                    Draft { words: vec![[lang.word(what), ending].concat()], gloss: Some(format!("{} place", what.english())) }
                }
                _ => {
                    let mut root = opaque(lang, rng);
                    if rng.chance(70) {
                        root.extend(affix(lang, rng, Affix::Place));
                    }
                    plain(root)
                }
            }
        }
        Kind::River => match rng.pick(&[(Meaningful, common(35)), (Named, 20), (Opaque, 45)]) {
            Meaningful => {
                let head = *rng.pick(&[(River, 3), (Water, 1)]);
                meaningful(lang, modifier(rng, setting, head), head, spaced)
            }
            Named => named_after(lang, rng, River, false, spaced),
            _ => plain(opaque(lang, rng)),
        },
        Kind::Mountain => {
            let head = *rng.pick(&[(Mountain, 5), (Peak, 5), (Stone, 2)]);
            match rng.pick(&[(Meaningful, common(50)), (Named, 25), (Opaque, 25)]) {
                Meaningful => meaningful(lang, modifier(rng, setting, head), head, spaced),
                Named => named_after(lang, rng, head, false, spaced),
                _ => plain(opaque(lang, rng)),
            }
        }
        Kind::Landmark => {
            let head = *rng.pick(&[(Stone, 3), (Hill, 2)]);
            match rng.pick(&[(Meaningful, common(25)), (Named, 20), (Opaque, 55)]) {
                Meaningful => meaningful(lang, modifier(rng, setting, head), head, false),
                Named => named_after(lang, rng, head, true, false),
                _ => plain(opaque(lang, rng)),
            }
        }
        Kind::Sea => match rng.pick(&[(Meaningful, common(55)), (Named, 45)]) {
            Meaningful => {
                let what = *rng.pick(&[
                    (Cold, 3), (Deep, 4), (White, 3), (Black, 4), (Green, 4), (Great, 4), (Bright, 3), (Storm, 4),
                    (Salt, 2), (Wind, 2), (Star, 2), (Sun, 2), (North, 3), (South, 3), (East, 3), (West, 3),
                ]);
                meaningful(lang, what, Sea, spaced)
            }
            _ => named_after(lang, rng, Sea, false, spaced),
        },
        Kind::Lake => match rng.pick(&[(Meaningful, common(45)), (Named, 25), (Opaque, 30)]) {
            Meaningful => {
                let head = *rng.pick(&[(Lake, 4), (Water, 1)]);
                meaningful(lang, modifier(rng, setting, head), head, spaced)
            }
            Named => named_after(lang, rng, Lake, false, spaced),
            _ => plain(opaque(lang, rng)),
        },
        Kind::Fjord => match rng.pick(&[(Meaningful, common(40)), (Named, 25), (Opaque, 35)]) {
            Meaningful => {
                let head = *rng.pick(&[(Water, 3), (Valley, 2), (Haven, 1)]);
                meaningful(lang, modifier(rng, setting, head), head, spaced)
            }
            Named => named_after(lang, rng, Water, false, spaced),
            _ => plain(opaque(lang, rng)),
        },
        Kind::Region | Kind::State => {
            let state = kind == Kind::State;
            let head = if state { *rng.pick(&[(Realm, 6), (Land, 4)]) } else { region_head(rng, setting) };
            let table = if state {
                [(Homeland, common(20)), (Meaningful, common(15)), (Opaque, 45), (Named, 20)]
            } else {
                [(Homeland, common(6)), (Meaningful, common(40)), (Opaque, 34), (Named, 20)]
            };
            let ending = affix(lang, rng, Affix::Land);
            match rng.pick(&table) {
                Homeland => Draft {
                    words: vec![[lang.autonym.as_slice(), ending].concat()],
                    gloss: Some(format!("land of the {}", lang.people().0)),
                },
                Meaningful => meaningful(lang, modifier(rng, setting, head), head, spaced),
                Named => named_after(lang, rng, head, true, spaced),
                _ => {
                    let mut root = opaque(lang, rng);
                    root.extend(ending);
                    plain(root)
                }
            }
        }
        Kind::People => {
            let ending = affix(lang, rng, Affix::Folk);
            if id == 0 && attempt == 0 {
                let mut own = lang.autonym.clone();
                own.extend(&lang.affix(Affix::Folk)[0]);
                plain(own)
            } else if rng.chance(common(50)) {
                let from = *rng.pick(&[
                    (River, 4), (Lake, 2), (Sea, 3), (Mountain, 4), (Hill, 4), (Forest, 4), (Valley, 3), (Marsh, 2),
                    (Horse, 3), (Wolf, 3), (Bull, 2), (Eagle, 2), (Reed, 2), (Stone, 2), (Sun, 2), (North, 2),
                    (South, 2), (East, 2), (West, 2),
                ]);
                Draft { words: vec![[lang.word(from), ending].concat()], gloss: Some(format!("people of the {}", from.english())) }
            } else {
                let mut root = opaque(lang, rng);
                root.extend(ending);
                plain(root)
            }
        }
        // Of a founder or a holy place nobody can explain any more.
        Kind::Religion => plain(opaque(lang, rng)),
        Kind::Person => person(lang, rng, setting),
    };
    finish(lang, draft, kind.length())
}

/// A given name and a family name.
fn person(lang: &Language, rng: &mut Rng, setting: &Setting) -> Draft {
    let (given, given_gloss) = if rng.chance(45) {
        let first = *rng.pick(&PERSONAL);
        let mut word = lang.word(first).to_vec();
        if rng.chance(35) {
            let second = loop {
                let s = *rng.pick(&PERSONAL);
                if s != first && s.role() != Role::Quality {
                    break s;
                }
            };
            word.extend(lang.word(second));
            (word, Some(format!("{} {}", first.english(), second.english())))
        } else {
            word.extend(affix(lang, rng, Affix::Given));
            (word, Some(first.english().to_string()))
        }
    } else {
        let mut root = lang.root(rng, 1);
        root.extend(affix(lang, rng, Affix::Given));
        (root, None)
    };
    let (family, family_gloss) = if rng.chance(40) {
        let head = settlement_head(rng, setting);
        let mut word = lang.word(head).to_vec();
        word.extend(affix(lang, rng, Affix::Family));
        (word, Some(format!("of the {}", head.english())))
    } else {
        let mut root = opaque(lang, rng);
        root.extend(affix(lang, rng, Affix::Family));
        (root, None)
    };
    let gloss = match (given_gloss, family_gloss) {
        (Some(a), Some(b)) => Some(format!("{a}, {b}")),
        (a, b) => a.or(b),
    };
    Draft { words: vec![given, family], gloss }
}

/// Repairs, checks and spells a draft.
fn finish(lang: &Language, draft: Draft, (shortest, longest): (usize, usize)) -> Option<Name> {
    let g = &lang.grammar;
    let (mut text, mut ascii, mut spoken) = (Vec::new(), Vec::new(), Vec::new());
    for mut word in draft.words {
        g.repair(&mut word);
        // More than four syllables is a mouthful on a map label.
        if !is_pronounceable(&word, &g.limits) || syllables(&word, &g.limits).len() > 4 || crate::grammar::stutters(&word) {
            return None;
        }
        let (d, a) = lang.spell(&word);
        text.push(capitalise(&d));
        ascii.push(capitalise(&a));
        spoken.push(say(&word, g.stress, &g.limits));
    }
    let name = Name { text: text.join(" "), ascii: ascii.join(" "), say: spoken.join(" "), gloss: draft.gloss };
    let letters = name.text.chars().count();
    (shortest..=longest).contains(&letters).then_some(name)
}
