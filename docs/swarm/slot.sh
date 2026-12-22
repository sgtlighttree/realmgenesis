#!/bin/bash
# Run a CPU-heavy command in one of 2 build slots (2 cores each, own shared target dir).
# Worktrees of one workspace share artifact names, and cargo compares only timestamps: a slot
# last used by another worktree would hand its compiled crates to this one (s10: tests passed
# against another agent's code). So on a change of worktree, touch the sources: cargo then
# rebuilds the workspace crates, not the dependencies.
S=/tmp/claude-0/s/054784669855/scratchpad
top=$(git rev-parse --show-toplevel 2>/dev/null || pwd)
while :; do
  for k in 0 1; do
    exec 9>$S/locks/slot$k
    if flock -n 9; then
      if [ -f "$top/Cargo.toml" ] && [ "$(cat $S/locks/last$k 2>/dev/null)" != "$top" ]; then
        find "$top/crates" \( -name '*.rs' -o -name '*.wgsl' -o -name Cargo.toml \) -print0 | xargs -0 touch
        echo "$top" > $S/locks/last$k
      fi
      export CARGO_TARGET_DIR=$S/tgt/$k CARGO_BUILD_JOBS=2
      nice -n 5 taskset -c $((k*2)),$((k*2+1)) "$@"; exit $?
    fi
  done
  sleep 1
done
