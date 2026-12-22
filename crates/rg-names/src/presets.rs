//! Hand-tuned sound grammars. Each one is described by how it sounds, not by who might speak it:
//! none is meant to imitate a real language.

use crate::grammar::{Grammar, table};
use crate::phoneme::P;
use crate::rng::Rng;
use crate::spelling::{LongMark, Spelling};
use crate::word::{Limits, Stress};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Preset {
    Brook,
    Flint,
    Shoal,
    Reed,
    Frost,
    Loom,
    Drum,
}

impl Preset {
    pub const ALL: [Preset; 7] =
        [Preset::Brook, Preset::Flint, Preset::Shoal, Preset::Reed, Preset::Frost, Preset::Loom, Preset::Drum];

    pub fn name(self) -> &'static str {
        match self {
            Preset::Brook => "Brook",
            Preset::Flint => "Flint",
            Preset::Shoal => "Shoal",
            Preset::Reed => "Reed",
            Preset::Frost => "Frost",
            Preset::Loom => "Loom",
            Preset::Drum => "Drum",
        }
    }

    /// What it sounds like, for a tooltip.
    pub fn sound(self) -> &'static str {
        match self {
            Preset::Brook => "flowing: l, r, v and long vowels, few stops, words end softly",
            Preset::Flint => "hard: k, g, kh and z, dark a-o-u vowels, words end shut",
            Preset::Shoal => "light: very few consonants, every syllable open, vowels side by side",
            Preset::Reed => "whispered: s, sh and th, bright i and e, thin endings",
            Preset::Frost => "clipped: one-syllable roots, crowded starts, rounded ö and ü",
            Preset::Loom => "even: all vowels in a word match, stress falls at the end",
            Preset::Drum => "rolling: mb, nd and ng, open syllables, a and u",
        }
    }

    pub fn grammar(self) -> Grammar {
        match self {
            Preset::Brook => Grammar {
                initials: table("l:8 m:7 v:6 r:5 n:6 s:4 f:3 th:2 k:3 t:3 d:2 -:10 g:1 h:2 br:1 fl:1"),
                onsets: table("l:8 r:6 n:7 m:7 v:7 d:5 th:4 s:4 t:3 k:2 ll:2 nn:1 dr:1 nd:1"),
                nuclei: table("a:10 e:9 i:8 o:5 u:3 aa:2 ee:2 ii:1 ia:2 ie:1 ea:1 ai:1"),
                codas: table("-:14 n:4 l:2 r:3 s:2"),
                finals: table("-:11 n:5 l:3 r:2 s:3 th:2"),
                root_syllables: vec![(2, 7), (3, 2), (1, 1)],
                short_syllables: vec![(1, 6), (2, 4)],
                vowel_endings: 80,
                limits: Limits {
                    initial: 2,
                    medial: 2,
                    last: 1,
                    prenasal: false,
                    geminates: true,
                    hiatus: true,
                    link: Some(P::E),
                    filler: P::R,
                },
                harmony: false,
                stress: Stress::SecondLast,
                head_first: true,
                spaced: 25,
                spelling: Spelling { long: LongMark::Acute, c_for_k: true, ..Default::default() },
            },
            Preset::Flint => Grammar {
                initials: table("k:7 g:7 d:6 t:4 b:4 kh:4 z:3 r:4 gr:4 dr:4 kr:4 br:3 sh:2 m:3 n:2 v:2 -:2"),
                onsets: table("k:5 g:6 d:6 t:3 b:4 kh:3 z:5 r:6 m:3 n:3 v:2 l:3 dr:1 gr:1"),
                nuclei: table("a:10 o:8 u:7 i:2 e:2 uu:1 aa:1"),
                codas: table("r:8 z:3 k:3 g:2 kh:2 l:3 n:3 m:2 -:8"),
                finals: table("k:6 r:5 g:4 kh:4 z:3 rk:2 rn:2 n:3 d:3 lg:1 rd:1 m:2 zd:1 sh:1"),
                root_syllables: vec![(1, 4), (2, 6)],
                short_syllables: vec![(1, 1)],
                vowel_endings: 75,
                limits: Limits {
                    initial: 2,
                    medial: 3,
                    last: 2,
                    prenasal: false,
                    geminates: false,
                    hiatus: false,
                    link: Some(P::A),
                    filler: P::G,
                },
                harmony: false,
                stress: Stress::First,
                head_first: false,
                spaced: 10,
                spelling: Spelling { long: LongMark::Circumflex, ..Default::default() },
            },
            Preset::Shoal => Grammar {
                initials: table("t:6 k:6 m:7 n:6 w:3 h:4 s:4 r:4 p:3 f:2 -:7"),
                onsets: table("t:6 k:6 m:6 n:7 w:3 h:4 s:3 r:6 p:2 f:2 ':2 -:4"),
                nuclei: table("a:12 o:7 i:7 u:6 e:6 ai:2 au:1 oi:1 aa:1"),
                codas: table("-:1"),
                finals: table("-:1"),
                root_syllables: vec![(2, 6), (3, 3)],
                short_syllables: vec![(1, 2), (2, 6)],
                vowel_endings: 15,
                limits: Limits {
                    initial: 1,
                    medial: 1,
                    last: 0,
                    prenasal: false,
                    geminates: false,
                    hiatus: true,
                    link: Some(P::A),
                    filler: P::Glottal,
                },
                harmony: false,
                stress: Stress::SecondLast,
                head_first: true,
                spaced: 45,
                spelling: Spelling { long: LongMark::Macron, ..Default::default() },
            },
            Preset::Reed => Grammar {
                initials: table("s:9 sh:7 th:6 h:4 z:2 f:3 ch:3 y:3 l:3 n:3 m:2 -:6 sl:1"),
                onsets: table("s:7 sh:6 th:6 z:3 l:6 n:5 r:3 y:2 ss:2 m:2 f:2 ch:2 v:2"),
                nuclei: table("i:9 e:9 a:7 ii:1 ei:2 u:3 ai:1 o:1"),
                codas: table("-:11 s:3 sh:2 l:3 n:3 r:1"),
                finals: table("s:4 sh:4 th:4 n:3 l:2 -:5"),
                root_syllables: vec![(1, 2), (2, 7), (3, 1)],
                short_syllables: vec![(1, 7), (2, 2)],
                vowel_endings: 85,
                limits: Limits {
                    initial: 2,
                    medial: 2,
                    last: 1,
                    prenasal: false,
                    geminates: true,
                    hiatus: false,
                    link: Some(P::I),
                    filler: P::H,
                },
                harmony: false,
                stress: Stress::Heavy,
                head_first: false,
                spaced: 15,
                spelling: Spelling { long: LongMark::Circumflex, ..Default::default() },
            },
            Preset::Frost => Grammar {
                initials: table("sk:4 st:4 h:6 v:5 k:4 b:5 br:2 fr:2 gr:2 kv:2 sv:2 sn:2 g:4 d:3 t:3 f:4 l:4 r:4 n:3 m:3 -:4"),
                onsets: table("d:4 k:3 l:5 r:6 n:4 g:3 v:3 s:2 m:2 st:1 b:2 t:2"),
                nuclei: table("a:7 e:6 i:5 o:5 u:4 ö:4 ü:3 ä:2 ei:2"),
                codas: table("r:5 l:5 n:4 k:2 t:2 s:1 -:4"),
                finals: table("d:3 k:3 t:3 r:3 n:3 l:3 g:2 m:2 nd:2 ld:2 rn:2 st:2 lm:1 rk:1 lk:1"),
                root_syllables: vec![(1, 7), (2, 4)],
                short_syllables: vec![(1, 1)],
                vowel_endings: 90,
                limits: Limits {
                    initial: 2,
                    medial: 3,
                    last: 2,
                    prenasal: false,
                    geminates: true,
                    hiatus: false,
                    link: Some(P::E),
                    filler: P::R,
                },
                harmony: false,
                stress: Stress::First,
                head_first: false,
                spaced: 0,
                spelling: Spelling::default(),
            },
            Preset::Loom => Grammar {
                initials: table("k:6 t:6 b:5 s:5 y:5 ch:3 d:3 m:2 j:2 q:2 -:9"),
                onsets: table("l:6 r:6 t:4 k:3 n:4 m:4 s:3 g:3 y:4 d:3 b:3 ch:2 z:2"),
                nuclei: table("a:10 e:8 i:6 o:4 u:5 ö:3 ü:4"),
                codas: table("r:4 l:4 n:4 k:1 sh:2 z:1 m:1 -:9"),
                finals: table("n:5 r:5 k:4 z:2 sh:2 l:3 t:2 m:2 -:6"),
                root_syllables: vec![(1, 2), (2, 7), (3, 1)],
                short_syllables: vec![(1, 5), (2, 4)],
                vowel_endings: 45,
                limits: Limits {
                    initial: 1,
                    medial: 2,
                    last: 1,
                    prenasal: false,
                    geminates: false,
                    hiatus: false,
                    link: Some(P::I),
                    filler: P::Y,
                },
                harmony: true,
                stress: Stress::Last,
                head_first: false,
                spaced: 30,
                spelling: Spelling::default(),
            },
            Preset::Drum => Grammar {
                initials: table("m.b:4 n.d:4 ng.g:3 b:4 d:3 k:5 t:3 z:3 m:4 n:2 l:4 kw:2 -:3 s:2 ny:2 j:2 w:2"),
                onsets: table("m.b:6 n.d:6 ng.g:4 n.z:2 b:4 d:3 k:4 z:2 m:4 n:2 l:6 r:2 w:2 ny:1 t:3 j:1"),
                nuclei: table("a:12 u:8 i:6 o:6 e:4"),
                codas: table("-:1"),
                finals: table("-:1"),
                root_syllables: vec![(2, 7), (3, 2)],
                short_syllables: vec![(1, 4), (2, 5)],
                vowel_endings: 0,
                limits: Limits {
                    initial: 2,
                    medial: 2,
                    last: 0,
                    prenasal: true,
                    geminates: false,
                    hiatus: false,
                    link: Some(P::U),
                    filler: P::W,
                },
                harmony: false,
                stress: Stress::SecondLast,
                head_first: true,
                spaced: 20,
                spelling: Spelling::default(),
            },
        }
    }

    /// A preset picked from a seed, for callers that do not care which.
    pub fn from_seed(seed: u64) -> Preset {
        let mut rng = Rng::from_key(&[seed, 0x9E5E7]);
        Preset::ALL[rng.below(Preset::ALL.len() as u32) as usize]
    }
}
