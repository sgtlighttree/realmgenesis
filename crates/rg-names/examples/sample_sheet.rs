//! Prints sample names.
//!
//! `sample_sheet` prints the sheet of the design doc (Markdown). `sample_sheet list 200` prints
//! that many names per preset in columns, for reading through; a third argument sets the seed.

use rg_names::{Distance, Key, Kind, Meaning, NameBook, Preset, Request, Setting};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let seed = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let mut book = NameBook::new(seed);
    for (i, preset) in Preset::ALL.into_iter().enumerate() {
        book.add_culture(i as u32, preset);
        println!("\n### {}: {}\n", preset.name(), preset.sound());
        if args.first().is_some_and(|a| a == "list") {
            list(&mut book, i as u32, args.get(1).and_then(|n| n.parse().ok()).unwrap_or(200));
        } else {
            sheet(&mut book, i as u32);
        }
    }
    if args.is_empty() {
        println!("\n### Everything a name carries\n\n| preset | text | ascii | say | gloss |\n|---|---|---|---|---|");
        for (i, preset) in Preset::ALL.into_iter().enumerate() {
            let r = request(i as u32, Kind::Settlement, 0);
            let n = book.name(r.key, r.setting);
            println!("| {} | {} | {} | {} | {} |", preset.name(), n.text, n.ascii, n.say, n.gloss.unwrap_or_default());
        }
        family(&mut book);
    }
}

/// One family: the same words and names in a language and three relatives.
fn family(book: &mut NameBook) {
    let parent = Preset::ALL.iter().position(|p| *p == Preset::Flint).expect("Flint exists") as u32;
    println!("\n### Relatives of the Flint language\n");
    let relatives = [("dialect", Distance::Dialect), ("sister", Distance::Sister), ("cousin", Distance::Cousin)];
    let mut columns = vec![("parent", parent)];
    for (i, (label, distance)) in relatives.into_iter().enumerate() {
        let id = 100 + i as u32;
        let language = book.add_related_culture(id, parent, distance);
        let rules: Vec<&str> = language.changes.iter().map(|c| c.rule()).collect();
        println!("- {label}: {}", rules.join("; "));
        columns.push((label, id));
    }
    println!("\n| meaning | {} |", columns.iter().map(|c| c.0).collect::<Vec<_>>().join(" | "));
    println!("|---|{}", "---|".repeat(columns.len()));
    use Meaning::*;
    for m in [River, Mountain, Hill, Forest, Fort, Town, Gate, King, Wolf, Horse, Old, New, White, Black, Great, North] {
        let words: Vec<String> = columns
            .iter()
            .map(|(_, id)| {
                let language = book.language(*id).expect("just added");
                language.spell(language.word(m)).0
            })
            .collect();
        println!("| {} | {} |", m.english(), words.join(" | "));
    }
}

fn kind_word(kind: Kind) -> &'static str {
    match kind {
        Kind::Settlement => "Settlements",
        Kind::River => "Rivers",
        Kind::Mountain => "Mountains",
        Kind::Sea => "Seas",
        Kind::Lake => "Lakes",
        Kind::Fjord => "Fjords",
        Kind::Landmark => "Landmarks",
        Kind::Region => "Regions",
        Kind::State => "States",
        Kind::People => "Peoples",
        Kind::Person => "Persons",
        Kind::Religion => "Religions",
    }
}

/// A different landscape for each id, so the sheet shows how the setting steers the names.
fn setting(id: u64) -> Setting {
    Setting { coast: id.is_multiple_of(3), river: id % 3 == 1, hills: id % 4 == 1, forest: id % 5 == 2, cold: id % 7 == 3, dry: id % 7 == 5 }
}

fn request(culture: u32, kind: Kind, id: u64) -> Request {
    Request { key: Key { culture, kind, id }, setting: setting(id) }
}

fn sheet(book: &mut NameBook, culture: u32) {
    for kind in Kind::ALL {
        let requests: Vec<Request> = (0..6).map(|id| request(culture, kind, id)).collect();
        let shown: Vec<String> = book
            .name_all(&requests)
            .iter()
            .map(|n| match &n.gloss {
                Some(g) => format!("**{}** ({g})", n.text),
                None => format!("**{}**", n.text),
            })
            .collect();
        println!("- {}: {}", kind_word(kind), shown.join(", "));
    }
}

fn list(book: &mut NameBook, culture: u32, count: u64) {
    for kind in Kind::ALL {
        let share = if kind == Kind::Settlement { count * 3 / 10 } else { count / 10 };
        let requests: Vec<Request> = (0..share).map(|id| request(culture, kind, id)).collect();
        let names: Vec<String> = book.name_all(&requests).into_iter().map(|n| n.text).collect();
        println!("{}: {}", kind_word(kind), names.join(", "));
    }
}
