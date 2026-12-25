#!/usr/bin/env bash
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
# A timing session of the interaction-picture benchmark (#91) on a machine that has neither this repository nor
# network: builds C++QED from the bundle that bundle.sh made, measures, and packs the results.
#
# Run it in the unpacked bundle (the directory cppqed-picture-session), with one of:
#
#   ./session.sh check    seconds: are the compiler, CMake, Boost, Eigen, Python and taskset there? Configures the
#                         build, changes nothing else. Do this first.
#   ./session.sh start [--core C] [--label TEXT] [--rounds N] [--jobs N] [--smoke]
#                         starts the session detached from the terminal and returns at once: it goes on if the
#                         connection drops. Build (minutes), then the measurements (under an hour).
#   ./session.sh status   where it is: the end of its log, and whether it has finished. As often as you like.
#
# When status says FINISHED, copy results.tar.gz back: it holds the raw results, the tables, the log, and the
# description of the build. Nothing is ever overwritten: for another session unpack the bundle again elsewhere.
#
#   --core C      the core that every measured process is pinned to (default 10, as in the library's sessions on
#                 the 16-core cloud machine). Pick one that handles no device interrupts
#   --label TEXT  the name of the machine in the results (default: zen2-vm)
#   --rounds N    processes per timing, whose median is taken (default 5)
#   --jobs N      compilers at once (default: one per 2.5 GB of free memory, and no more than the cores)
#   --smoke       a test of this script: a few cases and tolerances only, whose figures are not for use
#
# The toolchain is looked for under $TOOLCHAIN (default ~/opt/toolchain: bin, lib64, the packages), and where it
# is not there, in the system.
#
# Two sessions are measured, one after the other: the executables as they are built, which flush subnormal numbers
# to zero (#105), and the same with such numbers kept (keepSubnormals.c, preloaded), which shows what they would cost.
set -euo pipefail

cd "$(dirname "$0")"
root=$PWD
log=$root/session.log

die() { echo "session.sh: $*" >&2; exit 2; }

[[ -f COMMIT && -d cppqed && -d deps ]] || die "run this in the unpacked bundle (COMMIT, cppqed and deps are expected here)"

TOOLCHAIN=${TOOLCHAIN:-$HOME/opt/toolchain}
if [[ -d $TOOLCHAIN ]]; then
  export PATH=$TOOLCHAIN/bin:$PATH
  export LD_LIBRARY_PATH=$TOOLCHAIN/lib64:$TOOLCHAIN/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  prefix=(-DCMAKE_PREFIX_PATH="$TOOLCHAIN")
else
  prefix=()
fi

configure() {
  cmake -S cppqed -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
        -DCMAKE_CXX_COMPILER="$(command -v g++)" "${prefix[@]}" \
        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
        -DFETCHCONTENT_SOURCE_DIR_CPPQED-MULTIDIAGONAL="$root/deps/cppqed-multidiagonal" \
        -DFETCHCONTENT_SOURCE_DIR_POPL="$root/deps/popl" \
        -DFETCHCONTENT_SOURCE_DIR_PCG-CPP="$root/deps/pcg-cpp" \
        -DFETCHCONTENT_SOURCE_DIR_XOSHIRO-CPP="$root/deps/xoshiro-cpp"
}

check() {
  local ok=yes
  echo "toolchain:  $([[ -d $TOOLCHAIN ]] && echo "$TOOLCHAIN" || echo "the system's ($TOOLCHAIN is not there)")"
  for tool in g++ cmake python3 taskset; do
    if command -v $tool >/dev/null; then
      printf '%-11s %s: %s\n' "$tool:" "$(command -v $tool)" "$($tool --version 2>&1 | head -1)"
    else
      printf '%-11s MISSING\n' "$tool:"; ok=no
    fi
  done
  [[ $ok == yes ]] || die "something is missing, see above"
  echo "memory:     $(awk '/MemAvailable/{printf "%.1f GB available", $2/1048576}' /proc/meminfo), $(nproc) cores"
  echo
  echo "configuring the build (C++QED at $(cut -c1-8 COMMIT)) …"
  if configure > configure.log 2>&1; then
    grep -E 'Instruction set|Memory allocator|Found Boost|Eigen [0-9]|compiler identification' configure.log | sed 's/^-- /  /'
    echo
    echo "READY: ./session.sh start"
  else
    echo
    grep -B2 -A12 -E 'CMake Error' configure.log | head -60
    die "configuring failed: the whole output is in $root/configure.log"
  fi
}

running() { [[ -f session.pid ]] && kill -0 "$(cat session.pid)" 2>/dev/null; }

status() {
  if [[ -f FINISHED ]]; then
    echo "FINISHED: $(cat FINISHED)"; echo "copy back: $root/results.tar.gz"
  elif [[ -f FAILED ]]; then
    echo "FAILED: $(cat FAILED)"; echo; tail -70 "$log"
  elif running; then
    echo "running since $(date -r session.pid '+%F %T'), now $(date '+%T'):"; tail -6 "$log"
  elif [[ -f $log ]]; then
    echo "not running, and not finished: it was stopped"; tail -15 "$log"
  else
    echo "not started: ./session.sh start"
  fi
}

# ── the session itself: called by start, detached ─────────────────────────────────────────────────────────────────────

session() {
  local core=$1 label=$2 rounds=$3 jobs=$4 smoke=$5
  trap 'echo "$(date "+%F %T") stopped at: $BASH_COMMAND" > FAILED' ERR

  echo "$(date '+%F %T') session on $label, C++QED at $(cat COMMIT), core $core, $rounds processes per timing"
  [[ -f build/CMakeCache.txt ]] || configure > configure.log 2>&1

  echo "$(date '+%F %T') building with $jobs compilers at once"
  if ! cmake --build build --target mode_qjmc jc_master -j "$jobs" > build.log 2>&1; then
    echo "the build failed; the end of build.log:"; tail -60 build.log
    echo "$(date '+%F %T') the build failed: its output is in $root/build.log" > FAILED
    exit 1
  fi
  cc -O2 -shared -fPIC cppqed/benchmarks/picture/keepSubnormals.c -o keepSubnormals.so

  mkdir results
  {
    echo "revision:     $(cat COMMIT)"
    echo "dependencies: $(tr '\n' ' ' < DEPENDENCIES)"
    echo "compiler:     $(command -v g++): $(g++ --version | head -1)"
    echo "build type:   $(sed -n 's/^CMAKE_BUILD_TYPE:[A-Z]*=//p' build/CMakeCache.txt)"
    echo "-march:       $(sed -n 's/^CPPQED_ARCH:[A-Z]*=//p' build/CMakeCache.txt)"
    grep -E 'Memory allocator|Found Boost|Eigen [0-9]' configure.log | sed 's/^-- /              /'
  } > results/build.txt

  local day; day=$(date +%F)
  local py=cppqed/benchmarks/picture
  echo "$(date '+%F %T') measuring, as built"
  python3 $py/run.py build "results/$day-$label.json" --timings --core "$core" --rounds "$rounds" --label "$label" --commit "$(cat COMMIT)" $smoke
  python3 $py/report.py "results/$day-$label.json" > "results/$day-$label.md"

  # whether the preloaded library took effect is in the intro of a run
  if LD_PRELOAD=$root/keepSubnormals.so build/examples/mode_qjmc --T 0 | grep -q '^# Subnormal numbers are not flushed to zero'; then
    echo "$(date '+%F %T') measuring, with subnormal numbers kept"
    python3 $py/run.py build "results/$day-$label-subnormals-kept.json" --timings --core "$core" --rounds "$rounds" --label "$label" --commit "$(cat COMMIT)" \
            --preload keepSubnormals.so $smoke
    python3 $py/report.py "results/$day-$label-subnormals-kept.json" > "results/$day-$label-subnormals-kept.md"
    python3 $py/report.py --ratio "results/$day-$label-subnormals-kept.json" "results/$day-$label.json" > "results/$day-$label-subnormals.md"
  else
    echo "$(date '+%F %T') keepSubnormals.so has no effect here: the session with subnormal numbers kept is left out"
  fi

  cp configure.log build.log results/
  echo "$(date '+%F %T') packing"
  cp "$log" results/session.log
  tar -czf results.tar.gz results
  date '+%F %T' > FINISHED
  echo "$(date '+%F %T') finished: results.tar.gz"
}

# ── the commands ───────────────────────────────────────────────────────────────────────────────────────────────────────

command=${1:-}; shift || true
case $command in
  check) check;;
  status) status;;
  start)
    core=10; label=zen2-vm; rounds=5; jobs=; smoke=
    while [[ $# -gt 0 ]]; do
      case $1 in
        --core)   core=${2:?--core needs a core number}; shift 2;;
        --label)  label=${2:?--label needs a text}; shift 2;;
        --rounds) rounds=${2:?--rounds needs a number}; shift 2;;
        --jobs)   jobs=${2:?--jobs needs a number}; shift 2;;
        --smoke)  smoke=--quick; shift;;
        *) die "unknown option $1";;
      esac
    done
    [[ $label =~ ^[A-Za-z0-9._-]+$ ]] || die "--label: letters, digits, dots, dashes and underscores only: $label"
    running && die "a session is running here already: ./session.sh status"
    [[ ! -e results && ! -e FINISHED ]] || die "this directory has the results of a session: unpack the bundle elsewhere for another one"
    taskset -c "$core" true 2>/dev/null || die "cannot pin to core $core: choose another with --core"
    if [[ -z $jobs ]]; then
      jobs=$(awk -v n="$(nproc)" '/MemAvailable/{j=int($2/1048576/2.5); if (j<1) j=1; if (j>n) j=n; print j}' /proc/meminfo)
    fi
    rm -f FAILED
    # detached from the terminal and from the session of the login: a dropped connection doesn't stop it
    setsid nohup "$0" run-detached "$core" "$label" "$rounds" "$jobs" "$smoke" > "$log" 2>&1 < /dev/null &
    echo $! > session.pid
    sleep 1
    echo "started (process $(cat session.pid)). It goes on without this connection."
    echo "Look in with: $root/session.sh status"
    ;;
  run-detached) session "$@";;
  *) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 2;;
esac
