# Swarm brief (read fully before starting)

Project: RealmGenesis v2, a Rust + wgpu fantasy planet generator. You are one of ~15 agents working in parallel in one 4-core container. The user (Matt) wants roadmap items built or specced in parallel; usage quota may cut everyone off at any moment, so **land small useful pieces early and often**.

## Setup (do this first)
- You are in your own git worktree. It may have been created from the wrong history: `main` is the retired V1 (TypeScript). V2 is an orphan history. Run `git fetch origin claude/determined-bell-57z80n && git checkout -B swarm/<your-task-name> origin/claude/determined-bell-57z80n` and confirm `crates/` and `ROADMAP.md` exist.
- Read `CLAUDE.md` (code rules), the ROADMAP.md rows for your item, `docs/ARCHITECTURE.md`, and the design/research docs your task names. HANDOFF.md is long: grep it for your topic. "Settled decisions" there are not up for debate.

## Rules
- **Own only the files your task names.** Others are editing neighbouring files. Small additive hooks elsewhere (a `mod` line, one param field) are fine; keep them minimal. Never edit HANDOFF.md, ROADMAP.md, CLAUDE.md or docs/session-logs/ (the lead does): put what they need to know in your final report.
- **Existing worlds must not change.** Anything that alters generation goes behind a parameter whose default reproduces today's bytes (`world_hash 1` at Normal: height 7e2a9be6efc7aa86, drainage 28fb28e57b8fa3b4, lakes d06a03862908ebe7, 11955 rivers), and old world files must still load.
- Core crates never depend on egui/eframe. Deterministic: no HashMap iteration order, no clock, position-keyed or seed-keyed randomness; results must agree between resolutions where that makes sense. Matt is new to Rust: plain, idiomatic code, comments that say why.
- Your crate knowledge may be stale: check versions with `cargo search` / docs.rs before adding a dependency, prefer no new dependency, and check its licence (no GPL, no unlicensed code or assets).
- Scientific claims need a source you actually checked (say which are unverified). Do not invent numbers or citations.
- **CPU is shared.** Run every cargo build/test/clippy/run and any probe through `/tmp/claude-0/s/054784669855/scratchpad/slot.sh <command...>` (it waits for one of 2 slots, 2 cores each, and sets the target dir; built binaries are in $CARGO_TARGET_DIR there, so prefer `slot.sh cargo run ...`). Use --release always. Pass a Bash timeout of 600000 or run it in the background, because waiting for a slot counts. Build only what you need (`-p your-crate`). Never build the whole workspace, never bypass the slots, and do not hold a slot for more than ~3 minutes at a time.
- Do not spawn further agents. Do not open pull requests, comment on GitHub, or push to any branch other than through land.sh. Do not touch other worktrees or kill processes you did not start.
- Never use the user's name, email or project details in outside requests.

## Landing
- Commit in small topical chunks. End every commit message with:
  Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01HZM28B65nJnZTsZDRc8oEN
- Then run `/tmp/claude-0/s/054784669855/scratchpad/land.sh` in your worktree: it rebases onto the shared branch and pushes there. Docs can land any time. Code must compile, pass your crate's tests and pass `cargo clippy -p <crate> --all-targets --release -- -D warnings` before it lands.
- Scratch files go in /tmp/claude-0/s/054784669855/scratchpad/<your-task-name>/, not the repo.

## Final report (your last message, ≤ 300 words)
What landed (commit ids, files), what is verified and how (real numbers), what is NOT verified, deviations from the brief, and the open questions only Matt can answer.
