use rg_names::word::is_pronounceable;
use rg_names::{Language, Meaning, Preset};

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
        let limits = preset.grammar().limits;
        for seed in 0..20 {
            let lang = Language::new(seed, preset);
            for &m in Meaning::ALL {
                assert!(is_pronounceable(lang.word(m), &limits), "{preset:?} {seed} {m:?} {:?}", lang.word(m));
            }
        }
    }
}
