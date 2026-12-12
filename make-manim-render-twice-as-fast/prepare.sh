#!/bin/sh
# Two pinned public trees. Run from this directory.
set -eu
base=16ea443e2a5f1d79db0a721161411ce916d6e733
fork=f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f
mkdir -p work
git clone --depth 1 --branch v0.22.1 https://github.com/ManimCommunity/manim.git work/release
test "$(git -C work/release rev-parse HEAD)" = "$base"
git -C work/release fetch --depth 1 https://github.com/byrohan/manim.git "$fork"
git -C work/release worktree add --detach ../candidate "$fork"
test "$(git -C work/candidate rev-parse 'HEAD^{tree}')" = 3183c4c2919236c385d735ef88f49c8a05580fa4
