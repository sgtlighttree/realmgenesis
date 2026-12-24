//! How the states of saved worlds stand with each other:
//! `cargo run --release -p rg-pipeline --example relations -- <world.rgworld>…`
//! `RG_LIST=1`: each pair with its reasons.

use rg_pipeline::alive::{Stance, relations_of, rg_names::Kind};
use rg_world::WorldFile;

fn main() {
    let mut all = [0usize; 6];
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).expect("can't read the world");
        let mut w = rg_pipeline::file::from_file(&WorldFile::read_from(&bytes[..]).expect("a world file")).expect("a world");
        let start = std::time::Instant::now();
        let relations = relations_of(&w);
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        let a = w.alive.as_mut().expect("people");
        a.relations = relations;
        let mut count = [0usize; 6];
        for r in &a.relations {
            count[r.stance as usize] += 1;
        }
        let states = &a.realms.states;
        let wars = |id| a.relations_of(id).iter().filter(|r| r.1.stance == Stance::War).count();
        let alone = states.iter().filter(|s| s.overlord.is_none() && a.relations_of(s.id).is_empty()).count();
        println!("{path}: {} states, {} pairs, {count:?} from war to allied; most wars {:?}, {alone} know nobody, {ms:.0} ms", states.len(), a.relations.len(), states.iter().map(|s| wars(s.id)).max());
        (0..6).for_each(|k| all[k] += count[k]);
        if std::env::var_os("RG_LIST").is_some() {
            let name = |id: u32| a.name(Kind::State, id).map_or("?", |n| &n.text);
            for r in &a.relations {
                let why: Vec<String> = r.reasons.iter().map(|x| a.reason_words(x)).collect();
                println!("  {:8} {} - {}: {}", r.stance.word(), name(r.states[0].0), name(r.states[1].0), why.join(", "));
            }
        }
    }
    let sum = all.iter().sum::<usize>().max(1);
    println!("all: {:?} %", all.map(|n| (1000 * n / sum) as f64 / 10.0));
}
