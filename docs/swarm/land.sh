#!/bin/bash
# Rebase the current branch's commits onto the shared branch and push them there. Run inside your worktree.
S=/tmp/claude-0/s/054784669855/scratchpad; BR=claude/determined-bell-57z80n
set -e
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "commit your changes first"; exit 1; }
exec 8>$S/locks/land; flock 8
git fetch -q origin $BR
if [ -z "$RG_LEAD" ] && git diff --name-only $(git merge-base HEAD origin/$BR) HEAD | grep -qxE 'HANDOFF.md|ROADMAP.md|CLAUDE.md|docs/session-logs/.*'; then echo "refused: HANDOFF/ROADMAP/CLAUDE/session-logs belong to the lead"; exit 1; fi
if ! git rebase -q origin/$BR; then
  while [ -d "$(git rev-parse --git-path rebase-merge)" ]; do
    if [ "$(git diff --name-only --diff-filter=U)" = "Cargo.lock" ]; then
      git checkout -q --ours Cargo.lock; cargo metadata --format-version 1 >/dev/null; git add Cargo.lock; GIT_EDITOR=true git rebase --continue -q || true
    else echo "CONFLICT in:"; git diff --name-only --diff-filter=U; git rebase --abort; echo "rebase aborted: rebase by hand, then run land.sh again"; exit 1; fi
  done
fi
git merge-base --is-ancestor fda2114 HEAD || { echo "refused: this is not the V2 history"; exit 1; }
for t in 1 2 3; do git push -q origin HEAD:refs/heads/$BR && { echo "landed $(git rev-parse --short HEAD)"; exit 0; }; sleep 4; done; exit 1
