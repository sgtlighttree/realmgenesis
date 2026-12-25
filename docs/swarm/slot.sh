#!/bin/bash
# slot.sh <command...>: run a CPU-heavy command in one of 2 build slots (2 cores each). Every
# worktree has its own target folder, so nobody gets another agent's compiled code.
S=/tmp/claude-0/s/054784669855/scratchpad
top=$(git rev-parse --show-toplevel 2>/dev/null || pwd)
mkdir -p $S/locks
while :; do
  for k in 0 1; do
    exec 9>$S/locks/slot$k
    if flock -n 9; then
      export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$S/tgt/$(basename $top)} CARGO_BUILD_JOBS=2 CARGO_INCREMENTAL=0
      nice -n 5 taskset -c $((k*2)),$((k*2+1)) "$@"; exit $?
    fi
  done
  sleep 1
done
