# Swarm brief, second round (2026-12-25: on a par with other map creators)

Project: RealmGenesis v2, a Rust + wgpu fantasy planet generator. You are one of five agents in one 4-core container. The user (Matt) wants the seven steps in `ROADMAP.md` ("Next") built in parallel. Usage may be cut off at any moment, so **land small useful pieces early and often**, and keep notes in your design document as you go: a fresh agent must be able to continue from it.

The lead is rebuilding the app's UI at the same time (`crates/rg-app/src/ui`). **Write nothing in `crates/rg-app` until the lead tells you the new shell is in.** Build the core so that the app only has to call it, with a small example in `crates/rg-pipeline/examples` that writes pictures. Afterwards you will build your own panel, in your own file.

## Setup (first)
- You are in your own git worktree. `main` is the retired V1, an unrelated history. Run `git fetch origin claude/determined-bell-57z80n && git checkout -B swarm/<task> origin/claude/determined-bell-57z80n`, then check that `crates/` and `ROADMAP.md` are there.
- Read `CLAUDE.md` (code rules), `ROADMAP.md` "Next", `docs/ARCHITECTURE.md`, `docs/research/2026-12-25-other-map-creators.md`, and what your task names. HANDOFF.md is long: grep it.

## Rules
- **Own the files your task names.** Small additive hooks elsewhere (a `mod` line, one field with a default) are fine. Never edit HANDOFF.md, ROADMAP.md, CLAUDE.md or `docs/session-logs/`: put what they need into your report.
- **A world without hand-made changes must stay the same, bit for bit.** Before you start: `slot.sh cargo run --release -p rg-pipeline --example world_hash -- --same` (keep the output); the same after changes to a sim crate. Saved worlds may break if there is a good reason (Matt allows it; bump the version), but say so.
- Maths in the sim crates, `rg-pipeline` and `rg-mcp` goes through `rg_geo::DetMath` (`x.sin_det()`), so that every computer makes the same world; clippy refuses the others. No HashMap iteration, no clock, randomness only from the seed and the place. Core crates never depend on egui.
- What the author made by hand is **stored**, never worked out again (ARCHITECTURE §5), can be undone, and survives "Generate".
- Matt is new to Rust: plain, idiomatic code, comments that say why. Words on screen are plain too: no jargon, short, American spelling.
- Check versions with `cargo search` / docs.rs before adding a dependency; prefer none; check the licence (no GPL, nothing without a licence, also for fonts and symbols). Ideas from GPL programs are fine, code isn't.
- Claims about nature need a source you opened. Don't invent numbers or citations.
- **Look at your pictures** (Read tool on the PNG) and judge them like a demanding map-maker: ugly is a bug. No pictures of real people.
- **CPU is shared.** Every cargo command, example and test goes through `/tmp/claude-0/s/054784669855/scratchpad/slot.sh <command...>` (2 slots of 2 cores). Always `--release`, only the crates you need (`-p`), Bash timeout 600000. Don't hold a slot for more than ~5 minutes at a time. **Disk is tight (about 20 GB for everybody):** keep your target folder under 3.5 GB (`cargo clean --release -p …` or delete `examples` in it) and your scratch files under 300 MB.
- No further agents, no pull requests, no comments on GitHub, no pushes except through `land.sh`. Don't touch other worktrees and don't stop processes you didn't start. Never put the user's name, email or project details into requests to outside services.

## Landing
- Small topical commits, each message ending with
  Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01HZM28B65nJnZTsZDRc8oEN
- Then `/tmp/claude-0/s/054784669855/scratchpad/land.sh` in your worktree: it rebases onto the shared branch and pushes. Documents any time; code only when it compiles, its crate's tests pass, and `slot.sh cargo clippy -p <crate> --all-targets --release -- -D warnings` is clean.
- Scratch files: `/tmp/claude-0/s/054784669855/scratchpad/<task>/`.

## Report (last message, ≤ 350 words)
What landed (commits, files), what the app has to call and with what, paths of the 2-4 best pictures, what you checked and how, what you did not check, and questions only Matt can answer.
