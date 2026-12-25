//! A world for agents: an MCP server on a world file (`docs/design/agent-api.md`). Stage 1: it
//! only reads.
//!
//! - [`index`]: what can be asked about a world, without MCP.
//! - [`picture`]: maps as PNG.
//! - [`server`]: the tools.

pub mod index;
pub mod picture;
pub mod server;

use std::path::Path;

/// Read a world file.
pub fn open(path: &Path) -> Result<rg_pipeline::World, String> {
    let file = std::fs::File::open(path).map_err(|e| format!("can't open {}: {e}", path.display()))?;
    let file = rg_world::WorldFile::read_from(std::io::BufReader::new(file)).map_err(|e| format!("{} isn't a world file: {e}", path.display()))?;
    rg_pipeline::file::from_file(&file)
}

/// Answer an MCP client on standard input and output until it hangs up.
pub fn serve(path: &Path) -> Result<(), String> {
    use rmcp::ServiceExt;
    let server = server::Server::new(open(path)?, path.to_path_buf())?;
    let runtime = tokio::runtime::Builder::new_current_thread().enable_all().build().map_err(|e| e.to_string())?;
    let done = runtime.block_on(async {
        let running = server.serve(rmcp::transport::stdio()).await.map_err(|e| e.to_string())?;
        running.waiting().await.map_err(|e| e.to_string())
    });
    // Reading standard input can't be interrupted: don't wait for it.
    runtime.shutdown_background();
    done.map(|_| ())
}
