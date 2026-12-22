#!/bin/bash
# Run a CPU-heavy command in one of 2 build slots (2 cores each, own shared target dir).
S=/tmp/claude-0/s/054784669855/scratchpad
while :; do
  for k in 0 1; do
    exec 9>$S/locks/slot$k
    if flock -n 9; then
      export CARGO_TARGET_DIR=$S/tgt/$k CARGO_BUILD_JOBS=2
      nice -n 5 taskset -c $((k*2)),$((k*2+1)) "$@"; exit $?
    fi
  done
  sleep 1
done
