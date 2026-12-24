//! What the user changed by hand: names, and how a culture's language sounds (alive-world.md §6).
//!
//! An edit belongs to a world seed and to a place: ids are cells of the society grid. When the
//! terrain or the settings change, it goes to the nearest thing of its kind; with none close by
//! it waits, and takes effect again when its place comes back. Edits are never thrown away.

use super::{Alive, Named, Tongue, book_of, name_everything, setting, tongues_of};
use crate::World;
use rg_names::{Key, Kind, Name, NameBook, Preset, Request, Setting};
use rg_settle::SettlementId;
use serde::{Deserialize, Serialize};

/// How far an edit looks for its place, km.
const TOWN_REACH_KM: f64 = 60.0;
const HEARTH_REACH_KM: f64 = 300.0;
const LONGEST: usize = 40;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveEdits {
    pub names: Vec<HandName>,
    pub sounds: Vec<HandSound>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandName {
    /// The world it was given in.
    pub seed: u64,
    /// `Kind` as a word.
    pub kind: String,
    pub id: u64,
    pub text: String,
    pub ascii: String,
    /// Empty for a typed name.
    pub say: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gloss: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandSound {
    pub seed: u64,
    /// `CultureId`.
    pub culture: u32,
    /// `Preset::name()`.
    pub preset: String,
}

/// Which thing each edit is for now; `None` = it waits. `edits` and `things` are ids.
/// The same id first, then the closest pairs; so the order of the edits doesn't matter.
fn places(edits: &[u64], things: &[u64], reach_rad: f64) -> Vec<Option<u64>> {
    let mut out: Vec<Option<u64>> = edits.iter().map(|e| things.contains(e).then_some(*e)).collect();
    let at = |id: u64| SettlementId(id as u32).cell_centre();
    let mut pairs: Vec<(f64, usize, u64)> = Vec::new();
    for (i, &e) in edits.iter().enumerate().filter(|(i, _)| out[*i].is_none()) {
        let near = things.iter().map(|&t| (at(e).angle_between(at(t)), i, t));
        pairs.extend(near.filter(|p| p.0 <= reach_rad));
    }
    pairs.sort_by(|p, q| p.0.total_cmp(&q.0).then(edits[p.1].cmp(&edits[q.1])).then(p.2.cmp(&q.2)));
    for (_, i, t) in pairs {
        if out[i].is_none() && !out.contains(&Some(t)) {
            out[i] = Some(t);
        }
    }
    out
}

impl AliveEdits {
    /// (index of the edit, id of the thing it names) for one kind; `None` = waiting.
    fn names_of(&self, seed: u64, kind: Kind, names: &[Named], radius_m: f64) -> Vec<(usize, Option<u64>)> {
        let word = format!("{kind:?}");
        let mine: Vec<usize> = (0..self.names.len()).filter(|&i| self.names[i].seed == seed && self.names[i].kind == word).collect();
        if mine.is_empty() {
            return Vec::new();
        }
        let ids: Vec<u64> = mine.iter().map(|&i| self.names[i].id).collect();
        let things: Vec<u64> = names.iter().filter(|n| n.kind == kind).map(|n| n.id).collect();
        let reach = if kind == Kind::People { HEARTH_REACH_KM } else { TOWN_REACH_KM } * 1000.0 / radius_m;
        mine.into_iter().zip(places(&ids, &things, reach)).collect()
    }

    /// (index of the edit, culture it is for).
    pub(super) fn sounds_of(&self, seed: u64, cultures: &[rg_realms::Culture], radius_m: f64) -> Vec<(usize, u32)> {
        let mine: Vec<usize> = (0..self.sounds.len()).filter(|&i| self.sounds[i].seed == seed).collect();
        let ids: Vec<u64> = mine.iter().map(|&i| self.sounds[i].culture as u64).collect();
        let things: Vec<u64> = cultures.iter().map(|c| c.id.0 as u64).collect();
        let placed = places(&ids, &things, HEARTH_REACH_KM * 1000.0 / radius_m);
        mine.into_iter().zip(placed).filter_map(|(i, p)| Some((i, p? as u32))).collect()
    }

    /// Put the names given by hand over the generated ones.
    pub(super) fn apply(&self, seed: u64, names: &mut [Named], radius_m: f64) {
        for kind in Kind::ALL {
            for (i, id) in self.names_of(seed, kind, names, radius_m) {
                let Some(n) = names.iter_mut().find(|n| n.kind == kind && Some(n.id) == id) else { continue };
                let e = &self.names[i];
                n.name = Name { text: e.text.clone(), ascii: e.ascii.clone(), say: e.say.clone(), gloss: e.gloss.clone() };
            }
        }
    }

    /// The names of this world whose place is gone.
    pub fn waiting<'a>(&'a self, w: &'a World) -> Vec<&'a HandName> {
        let Some(a) = &w.alive else { return Vec::new() };
        let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
        let placed = Kind::ALL.into_iter().flat_map(|k| self.names_of(seed, k, &a.names, radius_m));
        placed.filter(|(_, id)| id.is_none()).map(|(i, _)| &self.names[i]).collect()
    }
}

/// A name as the user typed it. `None` when there is nothing in it.
pub fn typed(text: &str) -> Option<Name> {
    let text: String = text.split_whitespace().collect::<Vec<_>>().join(" ").chars().take(LONGEST).collect();
    let ascii: String = text.chars().map(plain).collect();
    (!text.is_empty()).then_some(Name { text, ascii, say: String::new(), gloss: None })
}

/// The letter without its marks ("é" → "e"); anything unknown becomes "?".
fn plain(c: char) -> char {
    if c.is_ascii() {
        return c;
    }
    let small = c.to_lowercase().next().unwrap_or(c);
    let found = [
        ('a', "àáâãäåāăąæ"),
        ('c', "çćĉċč"),
        ('d', "ďđð"),
        ('e', "èéêëēĕėęě"),
        ('g', "ĝğġģ"),
        ('h', "ĥħ"),
        ('i', "ìíîïĩīĭįı"),
        ('j', "ĵ"),
        ('k', "ķ"),
        ('l', "ĺļľŀł"),
        ('n', "ñńņňŋ"),
        ('o', "òóôõöøōŏőœ"),
        ('r', "ŕŗř"),
        ('s', "śŝşšșß"),
        ('t', "ţťŧțþ"),
        ('u', "ùúûüũūŭůűų"),
        ('w', "ŵ"),
        ('y', "ýÿŷ"),
        ('z', "źżž"),
        ('\'', "ʼʻ’‘"),
        ('-', "–—"),
    ]
    .iter()
    .find(|(_, marked)| marked.contains(small));
    match found {
        Some((p, _)) if c != small => p.to_ascii_uppercase(),
        Some((p, _)) => *p,
        None => '?',
    }
}

/// Is this name given by hand?
pub fn by_hand(w: &World, kind: Kind, id: u32) -> bool {
    index_of(w, kind, id).is_some()
}

/// The edit that names this thing now.
fn index_of(w: &World, kind: Kind, id: u32) -> Option<usize> {
    let p = &w.params;
    let placed = p.alive.edits.names_of(p.tectonics.seed, kind, &w.alive.as_ref()?.names, p.tectonics.radius_m);
    placed.into_iter().find(|(_, t)| *t == Some(id as u64)).map(|(i, _)| i)
}

/// Give a thing this name. Does nothing when the thing doesn't exist.
pub fn rename(w: &mut World, kind: Kind, id: u32, name: Name) {
    let old = index_of(w, kind, id);
    let seed = w.params.tectonics.seed;
    let Some(n) = w.alive.as_mut().and_then(|a| a.name_mut(kind, id)) else { return };
    n.name = name.clone();
    let edits = &mut w.params.alive.edits.names;
    if let Some(i) = old {
        edits.remove(i);
    }
    edits.push(HandName { seed, kind: format!("{kind:?}"), id: id as u64, text: name.text, ascii: name.ascii, say: name.say, gloss: name.gloss });
}

/// Back to a name from the generator.
pub fn unname(w: &mut World, kind: Kind, id: u32) {
    if let Some(i) = index_of(w, kind, id) {
        w.params.alive.edits.names.remove(i);
    }
    let Some(a) = &w.alive else { return };
    let Some(n) = a.named(kind, id) else { return };
    let mut book = filled_book(w.params.tectonics.seed, a, |m| !std::ptr::eq(m, n));
    let r = request(a, n);
    let name = book.name(r.key, r.setting);
    if let Some(n) = w.alive.as_mut().and_then(|a| a.name_mut(kind, id)) {
        n.name = name;
    }
}

/// The generator's next idea for this thing.
pub fn another_name(w: &World, kind: Kind, id: u32) -> Option<Name> {
    let a = w.alive.as_ref()?;
    let n = a.named(kind, id)?;
    filled_book(w.params.tectonics.seed, a, |m| !std::ptr::eq(m, n)).next_choice(&request(a, n), &n.name.text)
}

/// Let a culture's language sound like this (`None` = as generated). Languages that descend
/// from it change along. Everything named in them gets a new name, except by hand.
pub fn set_sound(w: &mut World, culture: u32, preset: Option<Preset>) {
    let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
    let edits = &mut w.params.alive.edits;
    let Some(a) = &mut w.alive else { return };
    let Some(at) = a.realms.cultures.iter().position(|c| c.id.0 == culture) else { return };
    if let Some((i, _)) = edits.sounds_of(seed, &a.realms.cultures, radius_m).into_iter().find(|s| s.1 == culture) {
        edits.sounds.remove(i);
    }
    a.tongues[at] = match preset {
        Some(p) => {
            edits.sounds.push(HandSound { seed, culture, preset: p.name().into() });
            Tongue::Own { preset: p.name().into() }
        }
        None => tongues_of(&a.realms.cultures, &[]).swap_remove(at),
    };
    // Parents come before their children, so one pass finds all descendants.
    let mut changed = vec![culture];
    for (c, t) in a.realms.cultures.iter().zip(&a.tongues) {
        if matches!(t, Tongue::Daughter { parent, .. } if changed.contains(parent)) {
            changed.push(c.id.0);
        }
    }
    let mut kept: Vec<(Kind, u64)> = Vec::new();
    for kind in Kind::ALL {
        kept.extend(edits.names_of(seed, kind, &a.names, radius_m).into_iter().filter_map(|(_, id)| Some((kind, id?))));
    }
    let stays = |n: &Named| !changed.contains(&n.culture) || kept.contains(&(n.kind, n.id));
    let mut book = filled_book(seed, a, stays);
    let which: Vec<usize> = (0..a.names.len()).filter(|&i| !stays(&a.names[i])).collect();
    let requests: Vec<Request> = which.iter().map(|&i| request(a, &a.names[i])).collect();
    for (i, name) in which.into_iter().zip(book.name_all(&requests)) {
        a.names[i].name = name;
    }
}

/// Make all names of a world again from its edits. Only for a world this build has made: a
/// loaded one may have names from another version of the generator.
pub fn names_again(w: &mut World) {
    let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
    let edits = &w.params.alive.edits;
    let Some(a) = &mut w.alive else { return };
    a.tongues = tongues_of(&a.realms.cultures, &edits.presets(seed, &a.realms.cultures, radius_m));
    a.names = name_everything(&mut book_of(seed, &a.realms.cultures, &a.tongues), &a.society, &a.realms);
    edits.apply(seed, &mut a.names, radius_m);
}

impl AliveEdits {
    /// Sounds set by hand: (culture, preset).
    pub(super) fn presets(&self, seed: u64, cultures: &[rg_realms::Culture], radius_m: f64) -> Vec<(u32, Preset)> {
        let sounds = self.sounds_of(seed, cultures, radius_m).into_iter();
        sounds.filter_map(|(i, c)| Some((c, preset(&self.sounds[i].preset)?))).collect()
    }
}

pub(super) fn preset(name: &str) -> Option<Preset> {
    Preset::ALL.into_iter().find(|p| p.name() == name)
}

/// The world's languages, and the names that `stays` keeps.
fn filled_book(seed: u64, a: &Alive, stays: impl Fn(&Named) -> bool) -> NameBook {
    let mut book = book_of(seed, &a.realms.cultures, &a.tongues);
    for n in a.names.iter().filter(|n| stays(n)) {
        book.restore(key(n), n.name.clone());
    }
    book
}

fn key(n: &Named) -> Key {
    // In a name book, `People` 0 is the culture itself.
    Key { culture: n.culture, kind: n.kind, id: if n.kind == Kind::People { 0 } else { n.id } }
}

fn request(a: &Alive, n: &Named) -> Request {
    let town = a.society.settlements.iter().find(|t| n.kind == Kind::Settlement && t.id.0 as u64 == n.id);
    Request { key: key(n), setting: town.map_or(Setting::default(), setting) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{populate, tests::small_world};

    #[test]
    fn typed_names_are_cleaned() {
        let n = typed("  Łódź   nad  Øre ").unwrap();
        assert_eq!((n.text.as_str(), n.ascii.as_str()), ("Łódź nad Øre", "Lodz nad Ore"));
        assert!(typed("  ").is_none());
    }

    #[test]
    fn edits_find_the_nearest_place_in_any_order() {
        // Neighbouring cells along a cube edge row; 40 km apart on Earth.
        let things = [100, 103, 400];
        assert_eq!(places(&[100, 104, 90_000], &things, 0.01), [Some(100), Some(103), None]);
        assert_eq!(places(&[90_000, 104, 100], &things, 0.01), [None, Some(103), Some(100)]);
        // Two for one place: the closer one gets it, the other waits.
        assert_eq!(places(&[105, 104], &[103], 0.02), [None, Some(103)]);
    }

    #[test]
    fn names_and_sounds_by_hand_stay() {
        let mut w = small_world();
        w.alive = populate(&w, &|_| true);
        let first = w.alive.clone().unwrap();
        let (town, state) = (first.society.settlements[0].id.0, first.realms.states[0].id.0);
        let text = |w: &World, k, id| w.alive.as_ref().unwrap().name(k, id).unwrap().text.clone();

        rename(&mut w, Kind::Settlement, town, typed("Nieuw Thisîn").unwrap());
        let idea = another_name(&w, Kind::State, state).unwrap();
        assert_ne!(idea.text, text(&w, Kind::State, state));
        rename(&mut w, Kind::State, state, idea.clone());
        assert!(by_hand(&w, Kind::Settlement, town) && by_hand(&w, Kind::State, state));

        // Another sound for the first culture: its names change, those by hand don't.
        let culture = first.realms.cultures[0].id.0;
        let Tongue::Own { preset: old } = &first.tongues[0] else { panic!("the first culture has a language of its own") };
        let new = Preset::ALL.into_iter().find(|p| p.name() != old).unwrap();
        set_sound(&mut w, culture, Some(new));
        assert_eq!(text(&w, Kind::Settlement, town), "Nieuw Thisîn");
        assert_eq!(text(&w, Kind::State, state), idea.text);
        assert_ne!(text(&w, Kind::People, culture), first.name(Kind::People, culture).unwrap().text);
        let now = w.alive.clone().unwrap();
        for (a, b) in first.names.iter().zip(&now.names) {
            assert!(a.kind == b.kind && a.id == b.id && a.culture == b.culture);
        }

        // All of it comes back when the people are made again, and from the file.
        let again = populate(&w, &|_| true).unwrap();
        assert!(again.tongues == now.tongues);
        assert_eq!(again.name(Kind::Settlement, town).unwrap().text, "Nieuw Thisîn");
        assert_eq!(again.name(Kind::State, state).unwrap().text, idea.text);
        // Where two things want one generated name, the order they were named in decides.
        let same = again.names.iter().zip(&now.names).filter(|(a, b)| a == b).count();
        assert!(same * 100 >= now.names.len() * 97, "{same} of {} names the same", now.names.len());
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.params.alive == w.params.alive && back.alive == w.alive);
        // In another world they wait.
        let mut other = w.clone();
        other.params.tectonics.seed += 1;
        names_again(&mut other);
        assert_ne!(text(&other, Kind::Settlement, town), "Nieuw Thisîn");

        // And back to what it was.
        set_sound(&mut w, culture, None);
        unname(&mut w, Kind::Settlement, town);
        unname(&mut w, Kind::State, state);
        assert!(w.params.alive.edits == AliveEdits::default());
        assert!(w.alive.as_ref().unwrap().tongues == first.tongues);
        names_again(&mut w);
        assert!(w.alive.as_ref().unwrap().names == first.names);
    }
}
