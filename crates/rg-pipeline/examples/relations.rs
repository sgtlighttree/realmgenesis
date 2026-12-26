//! How the states of saved worlds stand with each other, and their soldiers:
//! `cargo run --release -p rg-pipeline --example relations -- <world.rgworld>…`
//! `RG_LIST=1`: each pair with its reasons. `RG_ARMIES=1`: each state's garrisons and armies.

use rg_pipeline::alive::{Stance, rg_names::Kind, with_powers};
use rg_world::WorldFile;

fn main() {
    let mut all = [0usize; 6];
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).expect("can't read the world");
        let w = rg_pipeline::file::from_file(&WorldFile::read_from(&bytes[..]).expect("a world file")).expect("a world");
        let start = std::time::Instant::now();
        let a = with_powers(&w);
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        let mut count = [0usize; 6];
        for r in &a.relations {
            count[r.stance as usize] += 1;
        }
        let states = &a.realms.states;
        let wars = |id| a.relations_of(id).iter().filter(|r| r.1.stance == Stance::War).count();
        let alone = states.iter().filter(|s| s.overlord.is_none() && a.relations_of(s.id).is_empty()).count();
        println!("{path}: {} states, {} pairs, {count:?} from war to allied; most wars {:?}, {alone} know nobody, {ms:.0} ms", states.len(), a.relations.len(), states.iter().map(|s| wars(s.id)).max());
        let garrisons: usize = a.armies.iter().map(|x| x.garrisons.len()).sum();
        let soldiers: u32 = a.armies.iter().map(|x| x.soldiers()).sum();
        let field: Vec<u32> = a.armies.iter().flat_map(|x| x.field.iter().map(|f| f.men)).collect();
        let people: f64 = states.iter().map(|s| s.people).sum();
        println!("  {soldiers} soldiers ({:.1} per 1000), {garrisons} garrisons, {} armies, the largest {:?}", soldiers as f64 * 1000.0 / people, field.len(), field.iter().max());
        if std::env::var_os("RG_ARMIES").is_some() {
            let name = |kind, id: u32| a.name(kind, id).map_or("?", |n| &n.text);
            for x in &a.armies {
                let s = states.iter().find(|s| s.id == x.state).expect("its state");
                println!("  {}: {:.0} people, {} soldiers, {} in posts{}", name(Kind::State, s.id.0), s.people, x.soldiers(), x.posts, if s.great { ", great" } else { "" });
                for g in &x.garrisons {
                    println!("    {:5} {} {}", g.men, name(Kind::Settlement, g.town.0), a.garrison_words(g.reason));
                }
                for f in &x.field {
                    println!("    army of {} {} {:?}", f.men, a.army_words(f), f.place);
                }
            }
        }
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
