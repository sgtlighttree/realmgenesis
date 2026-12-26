//! The sounds languages are built from, and the plain-text notation the tables use.

/// One sound. Long vowels are their own entries; a doubled consonant is the same sound twice.
#[rustfmt::skip]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum P {
    // Stops
    P, B, T, D, K, G, Q, Glottal,
    // Affricates
    Ts, Dz, Ch, J,
    // Fricatives
    F, V, Th, Dh, S, Z, Sh, Zh, Kh, Gh, H,
    // Nasals
    M, N, Ny, Ng,
    // Liquids and glides
    L, R, W, Y,
    // Short vowels
    A, E, I, O, U, Oe, Ue, Ae,
    // Long vowels
    Aa, Ee, Ii, Oo, Uu,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Class {
    Stop,
    Affricate,
    Fricative,
    Nasal,
    Liquid,
    Glide,
    Vowel,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Place {
    Labial,
    Coronal,
    Palatal,
    Velar,
    Glottal,
}

/// A word (or a part of one) as sounds.
pub type Sounds = Vec<P>;

/// Every sound with its notation key. Two-letter keys come first: the parser takes the first
/// match, so it reads `sh` as one sound. Write `s.h` for the two sounds in a row.
#[rustfmt::skip]
const KEYS: [(&str, P); 44] = [
    ("ts", P::Ts), ("dz", P::Dz), ("ch", P::Ch), ("th", P::Th), ("dh", P::Dh), ("sh", P::Sh),
    ("zh", P::Zh), ("kh", P::Kh), ("gh", P::Gh), ("ny", P::Ny), ("ng", P::Ng), ("aa", P::Aa),
    ("ee", P::Ee), ("ii", P::Ii), ("oo", P::Oo), ("uu", P::Uu), ("p", P::P), ("b", P::B),
    ("t", P::T), ("d", P::D), ("k", P::K), ("g", P::G), ("q", P::Q), ("'", P::Glottal),
    ("j", P::J), ("f", P::F), ("v", P::V), ("s", P::S), ("z", P::Z), ("h", P::H), ("m", P::M),
    ("n", P::N), ("l", P::L), ("r", P::R), ("w", P::W), ("y", P::Y), ("a", P::A), ("e", P::E),
    ("i", P::I), ("o", P::O), ("u", P::U), ("ö", P::Oe), ("ü", P::Ue), ("ä", P::Ae),
];

/// Every sound, in table order.
pub fn all() -> impl Iterator<Item = P> {
    KEYS.iter().map(|k| k.1)
}

/// Reads the notation: `"sk"`, `"ng.g"`, `"ai"`. `"-"` is nothing (an empty onset or coda).
/// Panics on an unknown symbol, because the tables are part of the program.
pub fn parse(text: &str) -> Sounds {
    let mut out = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        if let Some(r) = rest.strip_prefix(['.', '-']) {
            rest = r;
            continue;
        }
        let (key, sound) = KEYS
            .iter()
            .find(|(key, _)| rest.starts_with(key))
            .unwrap_or_else(|| panic!("unknown sound at '{rest}' in '{text}'"));
        out.push(*sound);
        rest = &rest[key.len()..];
    }
    out
}

impl P {
    pub fn key(self) -> &'static str {
        KEYS.iter().find(|k| k.1 == self).expect("every sound has a key").0
    }

    #[rustfmt::skip]
    pub fn class(self) -> Class {
        use self::P::*;
        match self {
            P | B | T | D | K | G | Q | Glottal => Class::Stop,
            Ts | Dz | Ch | J => Class::Affricate,
            F | V | Th | Dh | S | Z | Sh | Zh | Kh | Gh | H => Class::Fricative,
            M | N | Ny | Ng => Class::Nasal,
            L | R => Class::Liquid,
            W | Y => Class::Glide,
            A | E | I | O | U | Oe | Ue | Ae | Aa | Ee | Ii | Oo | Uu => Class::Vowel,
        }
    }

    pub fn place(self) -> Place {
        use self::P::*;
        match self {
            P | B | F | V | M | W => Place::Labial,
            Ch | J | Sh | Zh | Ny | Y => Place::Palatal,
            K | G | Q | Kh | Gh | Ng => Place::Velar,
            Glottal | H => Place::Glottal,
            _ => Place::Coronal,
        }
    }

    pub fn is_vowel(self) -> bool {
        self.class() == Class::Vowel
    }

    pub fn is_long(self) -> bool {
        self.shortened() != self
    }

    /// Vowels made at the front of the mouth. They soften a `k` before them.
    pub fn is_front(self) -> bool {
        matches!(self, P::E | P::I | P::Ee | P::Ii | P::Oe | P::Ue | P::Ae)
    }

    pub fn is_rounded(self) -> bool {
        matches!(self, P::O | P::U | P::Oo | P::Uu | P::Oe | P::Ue)
    }

    /// Stops, affricates and fricatives: the sounds that come in voiced and voiceless pairs.
    pub fn is_obstruent(self) -> bool {
        matches!(self.class(), Class::Stop | Class::Affricate | Class::Fricative)
    }

    pub fn is_sibilant(self) -> bool {
        matches!(self, P::S | P::Z | P::Sh | P::Zh | P::Ts | P::Dz | P::Ch | P::J)
    }

    pub fn is_voiced(self) -> bool {
        !self.is_obstruent() || self.devoiced() != self
    }

    #[rustfmt::skip]
    pub fn voiced(self) -> P {
        use self::P::*;
        match self {
            P => B, T => D, K => G, Ts => Dz, Ch => J, F => V, Th => Dh, S => Z, Sh => Zh, Kh => Gh,
            other => other,
        }
    }

    #[rustfmt::skip]
    pub fn devoiced(self) -> P {
        use self::P::*;
        match self {
            B => P, D => T, G => K, Dz => Ts, J => Ch, V => F, Dh => Th, Z => S, Zh => Sh, Gh => Kh,
            other => other,
        }
    }

    pub fn shortened(self) -> P {
        match self {
            P::Aa => P::A,
            P::Ee => P::E,
            P::Ii => P::I,
            P::Oo => P::O,
            P::Uu => P::U,
            other => other,
        }
    }

    pub fn lengthened(self) -> P {
        match self {
            P::A => P::Aa,
            P::E => P::Ee,
            P::I => P::Ii,
            P::O => P::Oo,
            P::U => P::Uu,
            other => other,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn notation_round_trips_and_reads_digraphs_as_one_sound() {
        for p in all() {
            assert_eq!(parse(p.key()), vec![p]);
        }
        assert_eq!(parse("ng.g"), vec![P::Ng, P::G]);
        assert_eq!(parse("skr"), vec![P::S, P::K, P::R]);
        assert_eq!(parse("-"), vec![]);
    }

    #[test]
    fn voicing_pairs_are_inverse() {
        for p in all().filter(|p| p.voiced() != *p) {
            assert_eq!(p.voiced().devoiced(), p);
            assert!(p.voiced().is_voiced() && !p.is_voiced());
        }
    }
}
