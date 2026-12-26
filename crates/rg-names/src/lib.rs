//! Names for everything on the map, made from invented languages.
//!
//! A [`Language`] is a sound grammar plus a small dictionary, drawn from a seed. The approach
//! (syllable templates, skewed sound inventories, a spelling table, shared morphemes) follows
//! the ideas of mewo2's MIT-licensed `naming-language`; the code and all tables here are our own.
//! No list of real names is used anywhere. Design: `docs/design/names.md`.

pub mod book;
pub mod feature;
pub mod filter;
pub mod grammar;
pub mod language;
pub mod meaning;
pub mod phoneme;
pub mod presets;
pub mod rng;
pub mod shift;
pub mod spelling;
pub mod word;

pub use book::{Key, NameBook, Request};
pub use feature::{Kind, Name, Setting};
pub use language::{Distance, Language};
pub use meaning::Meaning;
pub use presets::Preset;
