#!/usr/bin/env bash
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
# Packs what a timing session of the interaction-picture benchmark (#91) needs on a machine without this repository
# and without network: the sources of C++QED at the commit that is checked out, those of its dependencies at their
# pins, and session.sh, which builds and measures there.
#
# usage: benchmarks/picture/bundle.sh OUTPUT.tar.gz [DEPS]
#
#   OUTPUT.tar.gz   the bundle; it unpacks into the directory cppqed-picture-session
#   DEPS            the _deps directory of a configured build of this checkout, which holds the dependencies as
#                   FetchContent fetched them (default: build/_deps)
#
# The bundle is the commit: it is refused while tracked files differ from it. Each dependency is taken at the commit
# that CPPQEDutils/CMakeLists.txt pins, and refused if DEPS holds another one.
#
# On the machine (see session.sh):  tar xzf OUTPUT.tar.gz && cd cppqed-picture-session && ./session.sh check
set -euo pipefail

die() { echo "bundle.sh: $*" >&2; exit 2; }

[[ $# -ge 1 && $# -le 2 ]] || die "usage: bundle.sh OUTPUT.tar.gz [DEPS]"
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel) || die "$here is not in a git checkout"
output=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
deps=$(cd "${2:-$repo/build/_deps}" 2>/dev/null && pwd) || die "no such directory: ${2:-$repo/build/_deps}"

[[ -z $(git -C "$repo" status --porcelain --untracked-files=no) ]] || die "tracked files differ from the commit: commit or stash them first"
commit=$(git -C "$repo" rev-parse HEAD)

stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
bundle=$stage/cppqed-picture-session
mkdir -p "$bundle/cppqed" "$bundle/deps"

git -C "$repo" archive "$commit" | tar -x -C "$bundle/cppqed"
echo "$commit" > "$bundle/COMMIT"
cp "$here/session.sh" "$bundle/"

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

tar -czf "$output" -C "$stage" cppqed-picture-session
echo "bundle.sh: $output ($(du -h "$output" | cut -f1)), C++QED at ${commit:0:8}"
