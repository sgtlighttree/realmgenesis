//! Coats of arms (docs/design/alive-world-powers.md §4): as data, as a sentence and as a
//! picture. Knows nothing of worlds: it is told which things fit a place.

mod blazon;
mod charges;
mod design;
mod draw;
mod raster;
mod svg;

pub use blazon::blazon;
pub use design::{Facts, design};
pub use draw::{Shape, shapes, shield_line};
pub use raster::raster;
pub use svg::svg;

use serde::{Deserialize, Serialize};

pub type Rgb = [u8; 3];

/// The two metals, the five colours, and one fur (which counts as a metal).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Tincture {
    Or,
    Argent,
    Gules,
    Azure,
    Sable,
    Vert,
    Purpure,
    Ermine,
}

impl Tincture {
    pub const ALL: [Tincture; 8] = {
        use Tincture::*;
        [Or, Argent, Gules, Azure, Sable, Vert, Purpure, Ermine]
    };

    pub fn is_metal(self) -> bool {
        matches!(self, Tincture::Or | Tincture::Argent | Tincture::Ermine)
    }

    /// Metal on colour or colour on metal: can be told apart from far away.
    pub fn shows_on(self, under: Tincture) -> bool {
        self.is_metal() != under.is_metal()
    }

    /// As in a blazon.
    pub fn word(self) -> &'static str {
        match self {
            Tincture::Or => "or",
            Tincture::Argent => "argent",
            Tincture::Gules => "gules",
            Tincture::Azure => "azure",
            Tincture::Sable => "sable",
            Tincture::Vert => "vert",
            Tincture::Purpure => "purpure",
            Tincture::Ermine => "ermine",
        }
    }

    /// For those who don't read blazon.
    pub fn plain_word(self) -> &'static str {
        match self {
            Tincture::Or => "gold",
            Tincture::Argent => "silver",
            Tincture::Gules => "red",
            Tincture::Azure => "blue",
            Tincture::Sable => "black",
            Tincture::Vert => "green",
            Tincture::Purpure => "purple",
            Tincture::Ermine => "ermine fur",
        }
    }

    pub fn colour(self) -> Rgb {
        match self {
            Tincture::Or => [238, 186, 58],
            Tincture::Argent | Tincture::Ermine => [238, 238, 232],
            Tincture::Gules => [186, 38, 44],
            Tincture::Azure => [36, 84, 158],
            Tincture::Sable => [38, 38, 42],
            Tincture::Vert => [38, 116, 70],
            Tincture::Purpure => [116, 56, 128],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Partition {
    Pale,
    Fess,
    Bend,
    Saltire,
    Chevron,
    Quarterly,
    Paly,
    Barry,
    Bendy,
    Chequy,
    Lozengy,
}

impl Partition {
    pub const ALL: [Partition; 11] = {
        use Partition::*;
        [Pale, Fess, Bend, Saltire, Chevron, Quarterly, Paly, Barry, Bendy, Chequy, Lozengy]
    };

    /// Many small pieces: nothing would be readable on it.
    pub fn is_busy(self) -> bool {
        matches!(self, Partition::Paly | Partition::Barry | Partition::Bendy | Partition::Chequy | Partition::Lozengy)
    }

    pub fn word(self) -> &'static str {
        match self {
            Partition::Pale => "per pale",
            Partition::Fess => "per fess",
            Partition::Bend => "per bend",
            Partition::Saltire => "per saltire",
            Partition::Chevron => "per chevron",
            Partition::Quarterly => "quarterly",
            Partition::Paly => "paly of six",
            Partition::Barry => "barry of six",
            Partition::Bendy => "bendy of six",
            Partition::Chequy => "chequy",
            Partition::Lozengy => "lozengy",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Field {
    Plain(Tincture),
    Parted(Partition, Tincture, Tincture),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Ordinary {
    Pale,
    Fess,
    Bend,
    Chevron,
    Cross,
    Saltire,
}

impl Ordinary {
    pub const ALL: [Ordinary; 6] = [Ordinary::Pale, Ordinary::Fess, Ordinary::Bend, Ordinary::Chevron, Ordinary::Cross, Ordinary::Saltire];

    pub fn word(self) -> &'static str {
        match self {
            Ordinary::Pale => "pale",
            Ordinary::Fess => "fess",
            Ordinary::Bend => "bend",
            Ordinary::Chevron => "chevron",
            Ordinary::Cross => "cross",
            Ordinary::Saltire => "saltire",
        }
    }

    /// Can its edges be wavy or embattled?
    pub fn has_edges(self) -> bool {
        matches!(self, Ordinary::Pale | Ordinary::Fess | Ordinary::Bend)
    }

    /// How many charges stand around it.
    pub fn beside(self) -> u8 {
        match self {
            Ordinary::Pale | Ordinary::Bend => 2,
            Ordinary::Fess | Ordinary::Chevron => 3,
            Ordinary::Cross | Ordinary::Saltire => 4,
        }
    }

    /// How many fit on it.
    pub fn upon(self) -> u8 {
        if matches!(self, Ordinary::Cross | Ordinary::Saltire) { 1 } else { 3 }
    }
}

/// The edges of an ordinary. Only pale, fess and bend have others than plain ones.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Edge {
    #[default]
    Plain,
    /// Water.
    Wavy,
    /// Walls.
    Embattled,
}

impl Edge {
    pub const ALL: [Edge; 3] = [Edge::Plain, Edge::Wavy, Edge::Embattled];

    pub fn word(self) -> &'static str {
        match self {
            Edge::Plain => "plain",
            Edge::Wavy => "wavy",
            Edge::Embattled => "embattled",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Charge {
    Anchor,
    Annulet,
    Arrow,
    Axe,
    Bell,
    Billet,
    Book,
    Bow,
    Bridge,
    Castle,
    Crescent,
    Crown,
    Cup,
    Fish,
    Flame,
    FleurDeLis,
    Grapes,
    Hammer,
    Horn,
    Horseshoe,
    Key,
    Leaf,
    Lozenge,
    Mountain,
    Pick,
    PineTree,
    Rose,
    Roundel,
    Sheaf,
    Shell,
    Ship,
    Sickle,
    Star,
    Sun,
    Sword,
    Tower,
    Tree,
    Trefoil,
    Wheel,
}

/// One or several of the same.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Charges {
    pub charge: Charge,
    /// 1 to 6. Beside or upon an ordinary its own number counts instead.
    pub count: u8,
    pub tincture: Tincture,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Band {
    pub ordinary: Ordinary,
    pub edge: Edge,
    pub tincture: Tincture,
    /// On it.
    pub upon: Option<(Charge, Tincture)>,
}

/// The strip along the top.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Chief {
    pub tincture: Tincture,
    /// Three of them.
    pub upon: Option<(Charge, Tincture)>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Shield {
    #[default]
    Heater,
    Round,
    Oval,
    Kite,
    Banner,
}

impl Shield {
    pub const ALL: [Shield; 5] = [Shield::Heater, Shield::Round, Shield::Oval, Shield::Kite, Shield::Banner];

    pub fn word(self) -> &'static str {
        match self {
            Shield::Heater => "Heater",
            Shield::Round => "Round",
            Shield::Oval => "Oval",
            Shield::Kite => "Kite",
            Shield::Banner => "Banner",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Arms {
    pub shield: Shield,
    pub field: Field,
    pub band: Option<Band>,
    /// On the field: beside the band if there is one.
    pub charges: Option<Charges>,
    pub chief: Option<Chief>,
    /// A frame along the edge.
    pub bordure: Option<Tincture>,
}

impl Arms {
    /// Does everything on it show? No metal on metal and no colour on colour; a field of a metal
    /// and a colour carries either.
    pub fn is_clear(&self) -> bool {
        let on_field = |t: Tincture| match self.field {
            Field::Plain(f) => t.shows_on(f),
            Field::Parted(_, f, g) => t.shows_on(f) || t.shows_on(g),
        };
        let upon = |under: Tincture, u: Option<(Charge, Tincture)>| u.is_none_or(|(_, t)| t.shows_on(under));
        self.band.is_none_or(|b| on_field(b.tincture) && upon(b.tincture, b.upon))
            && self.charges.is_none_or(|c| on_field(c.tincture))
            && self.chief.is_none_or(|c| on_field(c.tincture) && upon(c.tincture, c.upon))
            && self.bordure.is_none_or(on_field)
    }
}
