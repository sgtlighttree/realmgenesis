//! `serve <world file>`: the same as `realmgenesis mcp`, without building the app.
fn main() {
    let file = std::env::args_os().nth(1).expect("serve <world file>");
    if let Err(why) = rg_mcp::serve(std::path::Path::new(&file)) {
        eprintln!("{why}");
        std::process::exit(1);
    }
}
