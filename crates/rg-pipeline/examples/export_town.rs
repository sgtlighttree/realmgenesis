//! A town of a saved world as a `.glb`, as the button on a town's card writes it.
//! `cargo run --release -p rg-pipeline --example export_town -- <world file> <folder> <town's rank, 0 is the largest>`
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let file = std::fs::File::open(&args[0]).expect("the world file opens");
    let w = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(std::io::BufReader::new(file)).expect("a world file")).expect("a world");
    let index: usize = args[2].parse().expect("a number");
    let begin = std::time::Instant::now();
    let report = |share: f64| {
        println!("{:3.0}% {:.1} s", share * 100.0, begin.elapsed().as_secs_f64());
        true
    };
    println!("{:?}", rg_pipeline::export_town::export_town(&w, index, args[1].as_ref(), &format!("town-{index}"), &report));
}
