//! Prints table rows for `src/filter.rs`: `block_hash whole|edge|anywhere word…`.
//! Words can also come in on standard input as lines of `reach word`.

use rg_names::filter::{hash, skeleton};

fn row(reach: &str, word: &str) {
    let reach = match reach {
        "whole" => "Whole",
        "edge" => "Edge",
        "anywhere" => "Anywhere",
        other => panic!("unknown reach '{other}': use whole, edge or anywhere"),
    };
    let s = skeleton(word);
    if !(3..=10).contains(&s.len()) {
        eprintln!("skipped: a fragment needs 3 to 10 letters after merging, this one has {}", s.len());
        return;
    }
    println!("    (0x{:016x}, Reach::{reach}),", hash(&s));
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Some((reach, words)) = args.split_first() {
        words.iter().for_each(|w| row(reach, w));
        return;
    }
    for line in std::io::stdin().lines().map_while(Result::ok) {
        if let Some((reach, word)) = line.split_once(' ') {
            row(reach, word.trim());
        }
    }
}
