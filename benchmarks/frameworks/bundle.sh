#!/usr/bin/env bash
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
# Packs what a session of the framework benchmarks (#80) needs on a machine without this repository: the sources of
# C++QED at the commit that is checked out, those of its dependencies at their pins, and session.sh, which installs
# the other frameworks there, builds, measures and packs the results.
#
# usage: benchmarks/frameworks/bundle.sh OUTPUT.tar.gz [--committed | --worktree] [DEPS]
#
#   OUTPUT.tar.gz   the bundle; it unpacks into the directory cppqed-frameworks-session
#   --committed     pack the commit although tracked files differ from it in the working tree (work in progress that
#                   is not for the session): they are listed, and left out
#   --worktree      for trying out a change before it is committed: the tracked files as they are in the working
#                   tree, and what is new under benchmarks/frameworks. The session is then marked as not of a commit
#   DEPS            the _deps directory of a configured build of this checkout, which holds the dependencies as
#                   FetchContent fetched them (default: build/_deps)
#
# The bundle is the commit: without an option it is refused while tracked files differ from it. Each dependency is
# taken at the commit that CPPQEDutils/CMakeLists.txt pins, and refused if DEPS holds another one.
#
# On the machine (see session.sh):  tar xzf OUTPUT.tar.gz && cd cppqed-frameworks-session && ./session.sh check
set -euo pipefail

die() { echo "bundle.sh: $*" >&2; exit 2; }

worktree=no; committed=no; positional=()
for arg in "$@"; do
  case $arg in
    --worktree)  worktree=yes;;
    --committed) committed=yes;;
    *) positional+=("$arg");;
  esac
done
[[ ${#positional[@]} -ge 1 && ${#positional[@]} -le 2 && $worktree$committed != yesyes ]] || die "usage: bundle.sh OUTPUT.tar.gz [--committed | --worktree] [DEPS]"

here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel) || die "$here is not in a git checkout"
output=$(cd "$(dirname "${positional[0]}")" && pwd)/$(basename "${positional[0]}")
deps=$(cd "${positional[1]:-$repo/build/_deps}" 2>/dev/null && pwd) || die "no such directory: ${positional[1]:-$repo/build/_deps}"

commit=$(git -C "$repo" rev-parse HEAD)

stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
bundle=$stage/cppqed-frameworks-session
mkdir -p "$bundle/cppqed" "$bundle/deps"

if [[ $worktree == yes ]]; then
  # tracked files as they are, and the new ones of the benchmark alone: nothing else that happens to lie in the checkout
  ( cd "$repo" && { git ls-files -z; git ls-files -z --others --exclude-standard benchmarks/frameworks; } | tar --null -T - -c ) | tar -x -C "$bundle/cppqed"
  echo "$commit-worktree" > "$bundle/COMMIT"
else
  differing=$(git -C "$repo" status --porcelain --untracked-files=no)
  if [[ -n $differing ]]; then
    [[ $committed == yes ]] || die "tracked files differ from the commit: commit them first, try them out with --worktree, or leave them out with --committed"
    echo "bundle.sh: left out, since they are not in the commit: the changes in the working tree to"
    echo "$differing" | sed 's/^/    /'
  fi
  git -C "$repo" archive "$commit" | tar -x -C "$bundle/cppqed"
  echo "$commit" > "$bundle/COMMIT"
fi
[[ -f $bundle/cppqed/benchmarks/frameworks/session.sh ]] || die "benchmarks/frameworks/session.sh is not in what was packed: is it committed?"
cp "$bundle/cppqed/benchmarks/frameworks/session.sh" "$bundle/"

# the dependencies, each at its pin: the 40 hexadecimal digits after GIT_TAG in the declaration of its name
for name in cppqed-multidiagonal popl pcg-cpp xoshiro-cpp; do
  pin=$(awk -v n="FetchContent_Declare($name" 'index($0,n){f=1} f&&/GIT_TAG/{gsub(/[^0-9a-f]/,"",$2); print $2; exit}' "$repo/CPPQEDutils/CMakeLists.txt")
  [[ $pin =~ ^[0-9a-f]{40}$ ]] || die "no pin found for $name in CPPQEDutils/CMakeLists.txt"
  src=$deps/$name-src
  [[ -d $src ]] || die "$src is missing: configure a build of this checkout with network access first"
  [[ $(git -C "$src" rev-parse HEAD) == "$pin" ]] || die "$src is at $(git -C "$src" rev-parse --short HEAD), not at the pin ${pin:0:7} of $name"
  mkdir "$bundle/deps/$name"
  git -C "$src" archive "$pin" | tar -x -C "$bundle/deps/$name"
  echo "$name $pin" >> "$bundle/DEPENDENCIES"
done

tar -czf "$output" -C "$stage" cppqed-frameworks-session
echo "bundle.sh: $output ($(du -h "$output" | cut -f1)), C++QED at $(cut -c1-8 "$bundle/COMMIT")$([[ $worktree == yes ]] && echo ' with the working tree')"
