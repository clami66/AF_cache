#!/bin/bash
# Move the pinned colabfold-cuda (submodule colabfold_cuda/upstream) to a newer upstream commit.
#   update_upstream.sh            show what upstream has added since the pin; change nothing
#   update_upstream.sh <commit>   check that commit out in the submodule (default branch: origin/main)
# The pin is only moved in AF_cache by committing the submodule afterwards, and that is done by hand,
# after the binaries are rebuilt (bash build.sh in the submodule, on a machine with the GPU) and
# compare_pins.py shows that the check set gives the same scores as at the old pin.
set -eu
U="$(cd "$(dirname "$0")" && pwd)/upstream"
old=$(git -C "$U" rev-parse --short HEAD)
git -C "$U" fetch -q origin
n=$(git -C "$U" rev-list --count HEAD..origin/main)
echo "pinned at $old; upstream main is $n commits ahead"
git -C "$U" log --format='  %h %cd %s' --date=short HEAD..origin/main | cut -c1-140
git -C "$U" diff --stat HEAD origin/main -- af2 af3 cpp build.sh | tail -1
[ $# -eq 0 ] && exit 0
git -C "$U" checkout -q "$1"
git -C "$U" submodule update -q --init
echo "submodule now at $(git -C "$U" rev-parse --short HEAD) (was $old)."
echo "next: rebuild (bash build.sh), refold the check set, run compare_pins.py <old out> <new out>,"
echo "      then: git add colabfold_cuda/upstream && git commit"
