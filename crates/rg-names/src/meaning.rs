//! The meanings a language has words for. Place names are built from these, so a reader who
//! sees three towns ending the same way can guess what the ending means.

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Role {
    /// "white", "old", "north": goes in front of a noun in the gloss.
    Quality,
    /// A thing or a place.
    Thing,
    /// Someone or something alive that can own a place: glossed "wolf's hill".
    Being,
}

macro_rules! meanings {
    // One line per meaning keeps the enum, the English word and the role from drifting apart.
    ($($name:ident $english:literal $role:ident,)*) => {
        #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
        pub enum Meaning { $($name,)* }

        impl Meaning {
            pub const ALL: &[Meaning] = &[$(Meaning::$name,)*];

            pub fn english(self) -> &'static str {
                match self { $(Meaning::$name => $english,)* }
            }

            pub fn role(self) -> Role {
                match self { $(Meaning::$name => Role::$role,)* }
            }
        }
    };
}

meanings! {
    River "river" Thing, Water "water" Thing, Lake "lake" Thing, Sea "sea" Thing,
    Coast "coast" Thing, Haven "haven" Thing, Island "island" Thing, Ford "ford" Thing,
    Bridge "bridge" Thing, Mountain "mountain" Thing, Peak "peak" Thing, Hill "hill" Thing,
    Valley "valley" Thing, Stone "stone" Thing, Forest "forest" Thing, Field "field" Thing,
    Marsh "marsh" Thing, Waste "waste" Thing, Spring "spring" Thing,
    Fort "fort" Thing, Town "town" Thing, Market "market" Thing, Gate "gate" Thing,
    Tower "tower" Thing, Hall "hall" Thing, Road "road" Thing, Realm "realm" Thing,
    Land "land" Thing,
    King "king" Being, God "god" Being, Wolf "wolf" Being, Bear "bear" Being,
    Eagle "eagle" Being, Horse "horse" Being, Fish "fish" Thing, Bull "bull" Being,
    Snake "snake" Being, Raven "raven" Being,
    Oak "oak" Thing, Pine "pine" Thing, Reed "reed" Thing, Salt "salt" Thing, Iron "iron" Thing,
    Sun "sun" Thing, Moon "moon" Thing, Star "star" Thing, Storm "storm" Thing, Wind "wind" Thing,
    Spear "spear" Thing, Shield "shield" Thing, Fire "fire" Thing,
    New "new" Quality, Old "old" Quality, Great "great" Quality, Little "little" Quality,
    White "white" Quality, Black "black" Quality, Red "red" Quality, Green "green" Quality,
    Golden "golden" Quality, Cold "cold" Quality, Deep "deep" Quality, High "high" Quality,
    Bright "bright" Quality, Long "long" Quality,
    North "north" Quality, South "south" Quality, East "east" Quality, West "west" Quality,
    Brave "brave" Quality, Wise "wise" Quality, Swift "swift" Quality, Kind "kind" Quality,
}

/// Short endings without a meaning of their own that a reader could look up.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum Affix {
    /// Ends place names: "the place at".
    Place,
    /// Ends the names of peoples: "those of".
    Folk,
    /// Ends the names of lands.
    Land,
    /// Ends given names.
    Given,
    /// Ends family names and bynames.
    Family,
}

impl Affix {
    /// Each affix with the number of variants a language has of it.
    pub const ALL: [(Affix, usize); 5] =
        [(Affix::Place, 4), (Affix::Folk, 2), (Affix::Land, 2), (Affix::Given, 7), (Affix::Family, 3)];
}
