use std::collections::BTreeSet;

use rg_names::filter::is_acceptable;
use rg_names::rng::Rng;
use rg_names::word::is_pronounceable;
use rg_names::{Distance, Key, Kind, Language, Meaning, NameBook, Preset, Request, Setting};

/// Seven cultures, one per preset, plus three descended from their neighbours.
fn world(seed: u64) -> NameBook {
    let mut book = NameBook::new(seed);
    for (i, preset) in Preset::ALL.into_iter().enumerate() {
        book.add_culture(i as u32, preset);
    }
    book.add_related_culture(7, 0, Distance::Dialect);
    book.add_related_culture(8, 1, Distance::Sister);
    book.add_related_culture(9, 8, Distance::Cousin);
    book
}

fn requests(per_kind: u64) -> Vec<Request> {
    let mut out = Vec::new();
    for culture in 0..10 {
        for kind in Kind::ALL {
            // A world has far more towns than seas.
            let count = if kind == Kind::Settlement { per_kind * 10 } else { per_kind };
            for id in 0..count {
                // Ids as a caller would make them: well spread, not 0, 1, 2.
                let id = Rng::from_key(&[id, culture as u64]).next_u64();
                let setting = Setting { coast: id.is_multiple_of(3), river: id % 3 == 1, hills: id.is_multiple_of(5), ..Default::default() };
                out.push(Request { key: Key { culture, kind, id }, setting });
            }
        }
    }
    out
}

fn shuffled<T>(mut items: Vec<T>, seed: u64) -> Vec<T> {
    let mut rng = Rng::from_key(&[seed]);
    for i in (1..items.len()).rev() {
        items.swap(i, rng.below(i as u32 + 1) as usize);
    }
    items
}

#[test]
fn a_language_depends_only_on_its_seed() {
    for preset in Preset::ALL {
        let a = Language::new(7, preset).dictionary();
        assert_eq!(a, Language::new(7, preset).dictionary());
        assert_ne!(a, Language::new(8, preset).dictionary());
        assert_eq!(a.len(), Meaning::ALL.len());
    }
}

#[test]
fn every_dictionary_word_can_be_said() {
    for preset in Preset::ALL {
        for seed in 0..20 {
            let parent = Language::new(seed, preset);
            for lang in [parent.daughter(seed + 100, Distance::Cousin), parent] {
                for &m in Meaning::ALL {
                    assert!(is_pronounceable(lang.word(m), &lang.grammar.limits), "{preset:?} {seed} {m:?} {:?}", lang.word(m));
                }
            }
        }
    }
}

#[test]
fn the_order_of_a_batch_has_no_effect() {
    let all = requests(20);
    let (mut a, mut b) = (world(3), world(3));
    a.name_all(&all);
    b.name_all(&shuffled(all, 99));
    assert!(a.names().eq(b.names()));
    assert!(!a.names().eq({
        let mut c = world(4);
        c.name_all(&requests(20));
        c
    }
    .names()));
}

#[test]
fn names_are_unique_and_obey_the_rules() {
    for seed in 0..4 {
        let mut book = world(seed);
        let all = requests(30);
        let names = book.name_all(&all);
        assert_eq!(names.len(), all.len());
        let mut seen = BTreeSet::new();
        for (r, n) in all.iter().zip(&names) {
            assert!(seen.insert(n.ascii.to_lowercase()), "{n:?} twice");
            let (min, max) = r.key.kind.length();
            assert!((min..=max).contains(&n.text.chars().count()), "{n:?}");
            assert!(n.ascii.is_ascii() && is_acceptable(&n.ascii), "{n:?}");
        }
    }
}

/// Adding features to a finished map: old names stay, whatever the new features want.
#[test]
fn additions_never_rename_what_is_in_the_book() {
    let (old, new): (Vec<_>, Vec<_>) = shuffled(requests(20), 5).into_iter().enumerate().partition(|(i, _)| i.is_multiple_of(2));
    let old: Vec<Request> = old.into_iter().map(|x| x.1).collect();
    let mut book = world(11);
    let before = book.name_all(&old);
    for (_, r) in new {
        book.name(r.key, r.setting);
    }
    assert_eq!(book.name_all(&old), before);
}

/// Making the whole world again with one more town: the names differ only where the newcomer
/// wanted a name that was taken, which is rare.
#[test]
fn regenerating_with_one_more_town_barely_matters() {
    let all = requests(20);
    let mut base = world(12);
    let before = base.name_all(&all);
    let mut renamed = 0;
    for extra in 0..40u64 {
        let key = Key { culture: (extra % 10) as u32, kind: Kind::Settlement, id: extra };
        let mut with = all.clone();
        with.push(Request { key, setting: Setting::default() });
        let after = world(12).name_all(&with);
        renamed += before.iter().zip(&after).filter(|(a, b)| a != b).count();
    }
    println!("{renamed} renamed in 40 worlds of {} names", all.len());
    assert!(renamed <= 8, "{renamed} renamed in 40 worlds of {} names", all.len());
}

/// Most features get the first name that is fit to print, so names hardly depend on neighbours.
#[test]
fn few_features_lose_their_first_choice() {
    // A crowded culture; most have fewer of everything.
    let load = [(Kind::Settlement, 200), (Kind::River, 40), (Kind::Mountain, 20), (Kind::Sea, 3), (Kind::Lake, 5),
        (Kind::Region, 6), (Kind::State, 3), (Kind::People, 4), (Kind::Person, 40), (Kind::Landmark, 12), (Kind::Religion, 2), (Kind::Fjord, 20)];
    let mut all = Vec::new();
    for r in requests(200) {
        let count = load.iter().find(|l| l.0 == r.key.kind).expect("every kind has a load").1;
        let have = all.iter().filter(|o: &&Request| (o.key.kind, o.key.culture) == (r.key.kind, r.key.culture)).count();
        if have < count {
            all.push(r);
        }
    }
    let (mut kept, mut total) = (0, 0);
    for seed in 0..5 {
        let mut book = world(seed);
        let names = book.name_all(&all);
        let first = |r: &Request| (0..400).find_map(|a| book.choice(r, a)).expect("a choice");
        kept += all.iter().zip(&names).filter(|(r, n)| first(r) == **n).count();
        total += all.len();
    }
    println!("{kept} of {total} features have their first choice");
    assert!(kept * 100 >= total * 90, "{kept} of {total}");
}

/// Checks the letters rather than the sounds, so it does not trust the crate's own rules.
#[test]
fn spellings_look_pronounceable() {
    let mut book = world(2);
    for n in book.name_all(&requests(40)) {
        for word in n.ascii.to_lowercase().split(' ') {
            let mut letters = word.to_string();
            // Two-letter spellings of one sound count as one consonant.
            for pair in ["ngg", "sh", "th", "dh", "ch", "kh", "gh", "zh", "ts", "dz", "ng", "ny"] {
                letters = letters.replace(pair, "t");
            }
            for vowel in ["a", "e", "i", "o"] {
                letters = letters.replace(&format!("qu{vowel}"), &format!("t{vowel}"));
            }
            let (mut vowels, mut consonants) = (0, 0);
            for (i, c) in letters.chars().enumerate() {
                if "aeiou".contains(c) {
                    (vowels, consonants) = (vowels + 1, 0);
                } else if c != '\'' {
                    (vowels, consonants) = (0, consonants + 1);
                } else {
                    vowels = 0;
                }
                assert!(vowels <= 3 && consonants <= 3, "{n:?}");
                assert!(i != 2 || consonants <= 2 || letters.starts_with('s'), "{n:?} starts badly");
            }
            assert!(consonants <= 2, "{n:?} ends badly");
            assert!(letters.contains(['a', 'e', 'i', 'o', 'u']), "{n:?} has no vowel");
        }
    }
}

fn edit_distance(a: &str, b: &str) -> usize {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for i in 1..=a.len() {
        let mut diagonal = row[0];
        row[0] = i;
        for j in 1..=b.len() {
            let cost = diagonal + usize::from(a[i - 1] != b[j - 1]);
            diagonal = row[j];
            row[j] = cost.min(row[j] + 1).min(row[j - 1] + 1);
        }
    }
    row[b.len()]
}

/// Share of letters that differ between two dictionaries, in percent.
fn difference(a: &Language, b: &Language) -> usize {
    let (mut edits, mut letters) = (0, 0);
    for &m in Meaning::ALL {
        let (x, y) = (a.spell(a.word(m)).1, b.spell(b.word(m)).1);
        edits += edit_distance(&x, &y);
        letters += x.len().max(y.len());
    }
    edits * 100 / letters
}

#[test]
fn related_languages_sound_related() {
    for preset in Preset::ALL {
        let (mut near, mut mid, mut far, mut stranger) = (0, 0, 0, 0);
        for seed in 0..10 {
            let parent = Language::new(seed, preset);
            near += difference(&parent, &parent.daughter(seed + 50, Distance::Dialect));
            mid += difference(&parent, &parent.daughter(seed + 50, Distance::Sister));
            far += difference(&parent, &parent.daughter(seed + 50, Distance::Cousin));
            stranger += difference(&parent, &Language::new(seed + 1000, preset));
        }
        println!("{preset:?}: letters changed: dialect {}%, sister {}%, cousin {}%, unrelated {}%", near / 10, mid / 10, far / 10, stranger / 10);
        assert!(near < mid && mid < far && far < stranger, "{preset:?} {near} {mid} {far} {stranger}");
        assert!(near > 0, "{preset:?}: a dialect differs");
    }
}

#[test]
fn a_hand_written_name_stays_and_is_not_given_twice() {
    let mut book = world(6);
    let key = |id| Key { culture: 1, kind: Kind::Settlement, id };
    let wanted = book.name(key(1), Setting::default());
    let mut book = world(6);
    book.restore(key(2), wanted.clone());
    assert_ne!(book.name(key(1), Setting::default()), wanted);
    assert_eq!(book.name(key(2), Setting::default()), wanted);
}

#[test]
fn people_zero_is_the_people_the_glosses_quote() {
    for seed in 0..20 {
        let mut book = world(seed);
        for culture in 0..10 {
            let name = book.name(Key { culture, kind: Kind::People, id: 0 }, Setting::default());
            assert_eq!(name.text, book.language(culture).expect("added").people().0);
        }
    }
}

/// Can a single name be matched to its preset by its letters alone? A letter-pair model learns
/// from five worlds and is tested on three others, whose languages it has never seen.
#[test]
fn presets_can_be_told_apart() {
    let kinds = [Kind::Settlement, Kind::River, Kind::Mountain, Kind::Region, Kind::People];
    let names = |seed: u64, culture: u32| -> Vec<String> {
        let mut book = world(seed);
        let all: Vec<Request> = kinds
            .iter()
            .flat_map(|&kind| (0..40).map(move |id| Request { key: Key { culture, kind, id }, setting: Setting::default() }))
            .collect();
        book.name_all(&all).into_iter().map(|n| format!("^{}$", n.text.to_lowercase())).collect()
    };
    let pairs = |n: &str| -> Vec<(char, char)> { n.chars().zip(n.chars().skip(1)).collect() };
    let mut models = Vec::new();
    for culture in 0..7 {
        let mut counts = std::collections::BTreeMap::new();
        let mut total = 0.0;
        for n in (100..105).flat_map(|seed| names(seed, culture)) {
            for p in pairs(&n) {
                *counts.entry(p).or_insert(0.0) += 1.0;
                total += 1.0;
            }
        }
        models.push((counts, total));
    }
    let (mut right, mut all) = (0, 0);
    for culture in 0..7usize {
        for n in (200..203).flat_map(|seed| names(seed, culture as u32)) {
            let score = |(counts, total): &(std::collections::BTreeMap<(char, char), f64>, f64)| -> f64 {
                #[allow(clippy::disallowed_methods)] // only a score for this test
                pairs(&n).iter().map(|p| ((counts.get(p).unwrap_or(&0.0) + 0.5) / total).ln()).sum()
            };
            let best = (0..7).max_by(|&a, &b| score(&models[a]).total_cmp(&score(&models[b]))).expect("seven models");
            right += usize::from(best == culture);
            all += 1;
        }
    }
    println!("{right} of {all} single names matched to their preset (chance: 1 in 7)");
    assert!(right * 100 >= all * 75, "{right} of {all}");
}

/// Some seeds give awkward endings. Building a language must still come to an end.
#[test]
fn every_seed_gives_a_family() {
    for seed in 0..300 {
        for preset in Preset::ALL {
            let parent = Language::new(seed, preset);
            for distance in [Distance::Dialect, Distance::Sister, Distance::Cousin] {
                let child = parent.daughter(seed + 5000, distance);
                assert_ne!(child.people().1, parent.people().1);
                child.daughter(seed + 9000, distance);
            }
        }
    }
}

/// Every daughter adds sound changes, and roots are made again until one survives them all.
#[test]
fn a_long_line_of_descent_still_has_words() {
    for (i, &preset) in Preset::ALL.iter().enumerate() {
        let mut book = NameBook::new(40 + i as u64);
        book.add_culture(0, preset);
        for child in 1..=8 {
            book.add_related_culture(child, child - 1, Distance::Cousin);
        }
        let requests: Vec<Request> = (0..200).map(|id| Request { key: Key { culture: 8, kind: Kind::Settlement, id }, setting: Setting::default() }).collect();
        assert!(book.name_all(&requests).iter().all(|n| n.text.chars().count() >= 3), "{}", preset.name());
    }
}

#[test]
fn every_language_can_name_every_kind() {
    // Languages whose word for the sea used to be one that no name may contain, or that makes names
    // too long: 400 proposals failed, and with them the whole world's people.
    for (seed, preset, distance) in [
        (160, 3, Distance::Sister),
        (184, 3, Distance::Sister),
        (229, 3, Distance::Sister),
        (295, 3, Distance::Sister),
        (296, 1, Distance::Cousin),
    ] {
        let mut book = NameBook::new(seed);
        book.add_culture(0, Preset::ALL[preset]);
        book.add_related_culture(1, 0, distance);
        let requests: Vec<Request> =
            Kind::ALL.iter().flat_map(|&kind| (0..5).map(move |id| Request { key: Key { culture: 1, kind, id }, setting: Setting::default() })).collect();
        let names = book.name_all(&requests);
        assert!(names.iter().all(|n| is_acceptable(&n.ascii)), "{seed}");
    }
}
