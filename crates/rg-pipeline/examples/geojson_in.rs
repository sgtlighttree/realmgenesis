//! What a GeoJSON file holds, and what the world would take of it.
//! `cargo run --release -p rg-pipeline --example geojson_in -- <file.geojson>…`

use rg_pipeline::geojson_in::{Choice, Found, bring_in, read};

fn main() {
    let mut found = Found::default();
    for path in std::env::args().skip(1) {
        let begin = std::time::Instant::now();
        match std::fs::read(&path).map_err(|e| e.to_string()).and_then(|b| read(&b, &path)) {
            Ok(f) => found.add(f),
            Err(why) => println!("{path}: {why}"),
        }
        println!("{path}: read in {:.1} s", begin.elapsed().as_secs_f64());
    }
    println!("land {} ({} guessed), lakes {}, rivers {}, towns {}, states {}, landmarks {}, names {}", found.land.len(), found.guessed_land, found.lakes.len(), found.rivers.len(), found.towns.len(), found.states.len(), found.landmarks.len(), found.names.len());
    let begin = std::time::Instant::now();
    match bring_in(&found, Choice::all(&found), &mut Default::default(), None) {
        Ok(r) => {
            r.done.iter().for_each(|l| println!("+ {l}"));
            r.notes.iter().for_each(|l| println!("! {l}"));
            r.left_out.iter().for_each(|l| println!("- {l}"));
        }
        Err(why) => println!("{why}"),
    }
    println!("brought in within {:.1} s", begin.elapsed().as_secs_f64());
}
