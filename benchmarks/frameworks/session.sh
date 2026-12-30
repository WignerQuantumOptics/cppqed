#!/usr/bin/env bash
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
# A session of the framework benchmarks (#80) on a machine that doesn't have this repository: installs the other
# frameworks (QuTiP, QuantumOptics.jl, Qiskit Dynamics, dynamiqs, QuantumToolbox.jl) into this directory, builds
# C++QED from the bundle that bundle.sh made, measures, and packs the results.
#
# Run it in the unpacked bundle (the directory cppqed-frameworks-session), with one of:
#
#   ./session.sh check    seconds: are the compiler, CMake, Python and taskset there, is there room, can the servers
#                         of the installs be reached? Configures the build of C++QED, changes nothing else. Do this first.
#   ./session.sh start [--smoke] [--core C] [--label TEXT] [--rounds N] [--jobs N] [--time-limit SECONDS]
#                      [--frameworks LIST] [--systems LIST] [--problems LIST] [--no-install]
#                         starts the session detached from the terminal and returns at once: it goes on if the
#                         connection drops. It installs what is not there yet (about half an hour, 6 GB), builds
#                         (minutes), measures, and packs.
#   ./session.sh status   where it is: the end of its log, and whether it has finished. As often as you like.
#   ./session.sh pack     what a running session has so far, with its tables, as results-so-far.tar.gz: what takes
#                         long is measured last, so a long session can be looked at underway
#   ./session.sh stop     stops the session that runs here, with whatever it is measuring at the moment. Nothing is
#                         lost but that one unit of work: start goes on from where it was
#
# First a smoke session, then the real one, in the same directory:
#
#   ./session.sh start --smoke    every system at its smallest sizes, with every framework and every kind of problem:
#                                 it tells whether everything works on this machine. An hour without QuantumOptics.jl,
#                                 and a few with it: every process of Julia compiles what it runs, and there are
#                                 about two hundred. When status says FINISHED, copy results-smoke.tar.gz back, and
#                                 wait for it to be looked at.
#   ./session.sh start            the measurements: days (a single solution may take --time-limit). What takes long
#                                 is measured last, and ./session.sh pack gives what there is so far. When status
#                                 says FINISHED, copy results.tar.gz back.
#
# A session that was stopped (the machine restarted, or something failed and was repaired) goes on where it was when
# it is started again with the same options: what is installed, built or measured is not done again.
#
# A directory is of one bundle. A later bundle (a corrected driver, say) is unpacked elsewhere, and can use what an
# earlier one installed, if that directory stays where it is: in the new directory, before anything else,
#
#   ln -s /where/the/earlier/one/is/cppqed-frameworks-session/env env
#
#   --core C         the core that every measured process is pinned to (default 10, as in the earlier sessions on the
#                    16-core cloud machine). Pick one that handles no device interrupts
#   --label TEXT     the name of the machine in the results (default: zen2-vm)
#   --rounds N       processes per timing, whose median is taken (default 3)
#   --jobs N         compilers at once (default: one per 2.5 GB of free memory, and no more than the cores)
#   --time-limit S   seconds that a single solution may take (default 1800, in a smoke session 300). A framework that
#                    takes longer at a size is left out at the larger ones. This is what the length of a session
#                    depends on most: a ladder is up to twenty solutions, of up to twenty-two configurations
#   --frameworks, --systems   only these, separated by commas (cppqed/benchmarks/frameworks/run.py has the names:
#                    cppqed, pyref, qutip, quantumoptics, qiskit-dynamics, dynamiqs, quantumtoolbox). Only what the
#                    frameworks named need is installed: Julia and a project for each of quantumoptics and
#                    quantumtoolbox, uv and a Python environment for each of the other three
#   --problems LIST  of master, nojump (the evolution between two jumps) and trajectories: only these (default: all)
#   --no-install     install nothing: the session runs with the frameworks that are under env/ already, if any
#
# What is installed, all of it under env/ in this directory and nothing as root:
#   - uv, a single program, which fetches a Python of its own and makes an environment with it for each of QuTiP,
#     Qiskit Dynamics (with the JAX of its time) and dynamiqs (with a current JAX);
#   - Julia, and a project of its own for each of QuantumOptics.jl and QuantumToolbox.jl, with what they depend on.
#   The versions are in cppqed/benchmarks/frameworks/env; what was installed in the end is packed with the results.
#   The servers that have to be reachable: github.com, pypi.org, files.pythonhosted.org, julialang-s3.julialang.org and
#   pkg.julialang.org. A framework that cannot be installed is left out and the session goes on with the others:
#   the log says so, and env/install-NAME.log why. To try that install again, remove env/failed-NAME and start again.
#
# The toolchain of C++QED is looked for under $TOOLCHAIN (default ~/opt/toolchain: bin, lib64, the packages), and
# where it is not there, in the system.
set -euo pipefail

cd "$(dirname "$0")"
root=$PWD
log=$root/session.log
env=$root/env
frameworks=$root/cppqed/benchmarks/frameworks

die() { echo "session.sh: $*" >&2; exit 2; }

[[ -f COMMIT && -d cppqed && -d deps ]] || die "run this in the unpacked bundle (COMMIT, cppqed and deps are expected here)"

# shellcheck source=env/versions.sh
source "$frameworks/env/versions.sh"

# The libraries of C++QED's toolchain are for C++QED's executables. The other frameworks bring their own, and are
# installed and run with the library path as it was (run.py restores it for the drivers from this variable)
export SESSION_ORIGINAL_LD_LIBRARY_PATH=${SESSION_ORIGINAL_LD_LIBRARY_PATH-${LD_LIBRARY_PATH-}}

TOOLCHAIN=${TOOLCHAIN:-$HOME/opt/toolchain}
if [[ -d $TOOLCHAIN ]]; then
  export PATH=$TOOLCHAIN/bin:$PATH
  export LD_LIBRARY_PATH=$TOOLCHAIN/lib64:$TOOLCHAIN/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  prefix=(-DCMAKE_PREFIX_PATH="$TOOLCHAIN")
else
  prefix=()
fi

# everything that uv and Julia keep goes under env/
export UV_CACHE_DIR=$env/uv-cache UV_PYTHON_INSTALL_DIR=$env/python UV_PYTHON_BIN_DIR=$env/python-bin UV_NO_CONFIG=1 UV_MANAGED_PYTHON=1
export JULIA_DEPOT_PATH="$env/julia-depot:" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_PRECOMPILE_TASKS=4

uv_url=https://github.com/astral-sh/uv/releases/download/$UV_VERSION/uv-x86_64-unknown-linux-gnu.tar.gz
julia_url=https://julialang-s3.julialang.org/bin/linux/x64/${JULIA_VERSION%.*}/julia-$JULIA_VERSION-linux-x86_64.tar.gz

configure() {
  cmake -S cppqed -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DCPPQED_FRAMEWORK_BENCHMARKS=ON \
        -DCMAKE_CXX_COMPILER="$(command -v g++)" "${prefix[@]}" \
        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
        -DFETCHCONTENT_SOURCE_DIR_CPPQED-MULTIDIAGONAL="$root/deps/cppqed-multidiagonal" \
        -DFETCHCONTENT_SOURCE_DIR_POPL="$root/deps/popl" \
        -DFETCHCONTENT_SOURCE_DIR_PCG-CPP="$root/deps/pcg-cpp" \
        -DFETCHCONTENT_SOURCE_DIR_XOSHIRO-CPP="$root/deps/xoshiro-cpp"
}

reachable() {  # whether a server answers
  python3 - "$1" <<'EOF'
import sys, urllib.request
try:
    urllib.request.urlopen(urllib.request.Request(sys.argv[1], method='HEAD'), timeout=15)
except urllib.error.HTTPError:
    pass  # it answered
except Exception as e:
    sys.exit(f'{type(e).__name__}: {e}')
EOF
}

check() {
  local ok=yes
  echo "toolchain:  $([[ -d $TOOLCHAIN ]] && echo "$TOOLCHAIN" || echo "the system's ($TOOLCHAIN is not there)")"
  for tool in g++ cmake python3 taskset tar sha256sum; do
    if command -v $tool >/dev/null; then
      printf '%-11s %s: %s\n' "$tool:" "$(command -v $tool)" "$($tool --version 2>&1 | head -1)"
    else
      printf '%-11s MISSING\n' "$tool:"; ok=no
    fi
  done
  [[ $ok == yes ]] || die "something is missing, see above"
  python3 -c 'import sys; sys.exit(sys.version_info < (3, 8))' || die "python3 is older than 3.8"
  echo "memory:     $(awk '/MemAvailable/{printf "%.1f GB available", $2/1048576}' /proc/meminfo), $(nproc) cores"
  echo "room here:  $(df -BG --output=avail . | tail -1 | tr -d ' ') (the installs take about 6 GB)"
  echo
  if [[ -n ${SESSION_NO_NETWORK:-} ]]; then
    echo "the servers of the installs are not asked (SESSION_NO_NETWORK is set)"
  else
    echo "the servers of the installs:"
    for url in "$uv_url" https://pypi.org/simple/qutip/ https://files.pythonhosted.org/ "$julia_url" https://pkg.julialang.org/registries; do
      local host=${url#https://}; host=${host%%/*}
      if why=$(reachable "$url" 2>&1); then printf '  %-30s reachable\n' "$host"; else printf '  %-30s NOT REACHABLE (%s)\n' "$host" "$why"; ok=no; fi
    done
    [[ $ok == yes ]] || echo "  a framework whose server cannot be reached will be left out of the session"
  fi
  echo
  echo "configuring the build (C++QED at $(cut -c1-8 COMMIT)) …"
  if configure > configure.log 2>&1; then
    grep -E 'Instruction set|Memory allocator|Found Boost|Eigen [0-9]|compiler identification|framework benchmarks' configure.log | sed 's/^-- /  /'
    echo
    echo "READY: ./session.sh start --smoke"
  else
    echo
    grep -B2 -A12 -E 'CMake Error' configure.log | head -60
    die "configuring failed: the whole output is in $root/configure.log"
  fi
}

# ── the installs: each is a process of its own, called by `step`, so that it stops at its first error ────────────────

fetch() {  # URL FILE SHA256: downloads unless the file is there already with the right checksum
  local url=$1 file=$2 sum=$3
  if [[ -f $file ]] && echo "$sum  $file" | sha256sum -c - >/dev/null 2>&1; then return 0; fi
  rm -f "$file"
  if command -v curl >/dev/null; then
    curl -fsSL --retry 3 -o "$file" "$url"
  else
    python3 -c 'import shutil, sys, urllib.request
with urllib.request.urlopen(sys.argv[1], timeout=300) as r, open(sys.argv[2], "wb") as f: shutil.copyfileobj(r, f)' "$url" "$file"
  fi
  echo "$sum  $file" | sha256sum -c -
}

python_environment() {  # NAME, and a line of Python that imports what was installed
  local name=$1
  "$env/uv/uv" venv --clear --python "$PYTHON_VERSION" "$env/$name"
  if [[ -f $frameworks/env/$name.lock ]]; then  # the packages of an earlier session, to the last one
    "$env/uv/uv" pip sync --python "$env/$name" "$frameworks/env/$name.lock"
  else
    "$env/uv/uv" pip install --python "$env/$name" -r "$frameworks/env/requirements-$name.txt"
  fi
  "$env/uv/uv" pip freeze --python "$env/$name" > "$env/$name.freeze"
  "$env/$name/bin/python" -c "$2"
}

# A project of its own for a Julia framework, with JSON for its driver: DIRECTORY, the directory of benchmarks/frameworks/env
# that has the packages of an earlier session (if it has them, exactly these are installed), PACKAGE, VERSION
julia_project() {
  local project=$1 locked=$frameworks/env/$2 package=$3 version=$4
  mkdir -p "$project"
  if [[ -f $locked/Manifest.toml ]]; then
    cp "$locked/Project.toml" "$locked/Manifest.toml" "$project/"
  fi
  "$env/julia/bin/julia" --startup-file=no --project="$project" -e '
    using Pkg
    package, version, json = ARGS
    if isfile(joinpath(dirname(Base.active_project()), "Manifest.toml"))
        Pkg.instantiate()
    else
        try
            Pkg.add([PackageSpec(name=package, version=version), PackageSpec(name="JSON", version=json)])
        catch e1
            println("not as asked: ", first(sprint(showerror, e1), 500))
            try  # the drivers read their jobs with either major version of JSON: let the resolver choose
                Pkg.add([PackageSpec(name=package, version=version), PackageSpec(name="JSON")])
            catch e2  # whatever goes with this Julia: the results say which version it was
                println("not with this version of ", package, " either: ", first(sprint(showerror, e2), 500))
                Pkg.add([PackageSpec(name=package), PackageSpec(name="JSON")])
            end
        end
    end
    Pkg.precompile()
    Pkg.status(mode=Pkg.PKGMODE_MANIFEST)' "$package" "$version" "$JSON_VERSION"
}

install() {
  if [[ -n $SESSION_ORIGINAL_LD_LIBRARY_PATH ]]; then export LD_LIBRARY_PATH=$SESSION_ORIGINAL_LD_LIBRARY_PATH; else unset LD_LIBRARY_PATH; fi
  case $1 in
    uv)
      mkdir -p "$env/uv"
      fetch "$uv_url" "$env/uv.tar.gz" "$UV_SHA256"
      tar -xzf "$env/uv.tar.gz" --strip-components 1 -C "$env/uv"
      "$env/uv/uv" python install "$PYTHON_VERSION"
      "$env/uv/uv" --version
      ;;
    qutip)
      python_environment qutip 'import qutip; print("QuTiP", qutip.__version__)'
      ;;
    qiskit-dynamics)
      python_environment qiskit-dynamics 'import jax, qiskit, qiskit_dynamics; print("Qiskit Dynamics", qiskit_dynamics.__version__, "qiskit", qiskit.__version__, "jax", jax.__version__)'
      ;;
    dynamiqs)
      python_environment dynamiqs 'import dynamiqs, jax; print("dynamiqs", dynamiqs.__version__, "jax", jax.__version__)'
      ;;
    julia)
      fetch "$julia_url" "$env/julia.tar.gz" "$JULIA_SHA256"
      rm -rf "$env/julia"; mkdir -p "$env/julia"
      tar -xzf "$env/julia.tar.gz" --strip-components 1 -C "$env/julia"
      "$env/julia/bin/julia" --startup-file=no -e 'println("Julia ", VERSION)'
      ;;
    quantumoptics)
      julia_project "$env/julia-project" julia QuantumOptics "$QUANTUMOPTICS_VERSION"
      # what the driver loads, and JSON at work; the last line is what the log of the session shows
      "$env/julia/bin/julia" --startup-file=no --project="$env/julia-project" -e '
        using LinearAlgebra, SparseArrays, QuantumOptics
        import JSON
        JSON.parse(sprint(JSON.print, Dict("a" => Any[1, 2.5, nothing, true])))["a"][2] == 2.5 || error("JSON does not give back what it was given")
        println("QuantumOptics.jl ", pkgversion(QuantumOptics), " with JSON ", pkgversion(JSON), " on Julia ", VERSION)'
      ;;
    quantumtoolbox)
      julia_project "$env/julia-quantumtoolbox" julia-quantumtoolbox QuantumToolbox "$QUANTUMTOOLBOX_VERSION"
      # what the driver loads and the names that it takes from inside the package, and JSON at work
      "$env/julia/bin/julia" --startup-file=no --project="$env/julia-quantumtoolbox" -e '
        using LinearAlgebra, SparseArrays, Random, QuantumToolbox
        import JSON
        QuantumToolbox.DP5(); QuantumToolbox.Vern7(lazy = false); QuantumToolbox.EnsembleSerial(); Xoshiro(1)
        JSON.parse(sprint(JSON.print, Dict("a" => Any[1, 2.5, nothing, true])))["a"][2] == 2.5 || error("JSON does not give back what it was given")
        println("QuantumToolbox.jl ", pkgversion(QuantumToolbox), " with JSON ", pkgversion(JSON), " on Julia ", VERSION)'
      ;;
    *) die "no such install: $1";;
  esac
}

step() {  # NAME: installs it unless that is done, or has failed before
  local name=$1
  [[ -f $env/done-$name ]] && return 0
  if [[ -f $env/failed-$name ]]; then
    echo "$(date '+%F %T') $name could not be installed before (env/install-$name.log): it is left out. To try again, remove env/failed-$name"
    return 0
  fi
  echo "$(date '+%F %T') installing $name"
  if "$root/session.sh" install "$name" > "$env/install-$name.log" 2>&1; then
    date '+%F %T' > "$env/done-$name"
    tail -1 "$env/install-$name.log" | sed 's/^/                    /'
  else
    touch "$env/failed-$name"
    echo "$(date '+%F %T') $name could not be installed: it is left out. The end of env/install-$name.log:"
    tail -15 "$env/install-$name.log" | sed 's/^/    /'
  fi
}

# how run.py starts each framework that is there
write_drivers() {
  python3 - "$env" "$frameworks/drivers" <<'EOF'
import json, os, sys
env, drivers = sys.argv[1:]
res = {}
if os.path.exists(f'{env}/done-qutip'):
    res['qutip'] = [f'{env}/qutip/bin/python', f'{drivers}/qutip_driver.py']
if os.path.exists(f'{env}/done-qiskit-dynamics'):
    res['qiskit-dynamics'] = [f'{env}/qiskit-dynamics/bin/python', f'{drivers}/qiskit_dynamics_driver.py']
if os.path.exists(f'{env}/done-dynamiqs'):
    res['dynamiqs'] = [f'{env}/dynamiqs/bin/python', f'{drivers}/dynamiqs_driver.py']
if os.path.exists(f'{env}/done-quantumoptics'):
    res['quantumoptics'] = [f'{env}/julia/bin/julia', '--startup-file=no', f'--project={env}/julia-project', f'{drivers}/quantumoptics_driver.jl']
if os.path.exists(f'{env}/done-quantumtoolbox'):
    res['quantumtoolbox'] = [f'{env}/julia/bin/julia', '--startup-file=no', f'--project={env}/julia-quantumtoolbox', f'{drivers}/quantumtoolbox_driver.jl']
with open(f'{env}/drivers.json', 'w') as f:
    json.dump(res, f, indent=1)
print('                    the frameworks beside C++QED:', ', '.join(res) or 'none')
EOF
}

# The time of compiling each executable, one compiler at a time: what C++QED has instead of just-in-time compilation
compile_times() {
  local sources=cppqed/benchmarks/frameworks/cppqed target start
  touch $sources/*.cc
  for target in $(sed -n 's/^build benchmarks\/frameworks\/cppqed\/\(bench_[a-z0-9_]*\):.*/\1/p' build/build.ninja 2>/dev/null || true) \
                $(sed -n 's/^\(bench_[a-z0-9_]*\):.*/\1/p' build/benchmarks/frameworks/cppqed/Makefile 2>/dev/null | sort -u || true); do
    start=$(date +%s.%N)
    cmake --build build --target "$target" -j 1 >> build.log 2>&1
    echo "$target $(awk -v a="$start" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b-a}') s"
  done
}

running() { [[ -f session.pid ]] && kill -0 "$(cat session.pid)" 2>/dev/null; }

status() {
  local suite found=no
  for suite in smoke full; do
    local out=results; [[ $suite == smoke ]] && out=results-smoke
    if [[ -f FINISHED-$suite ]]; then
      echo "the $suite session FINISHED: $(cat FINISHED-$suite). Copy back: $root/$out.tar.gz"; found=yes
    elif [[ -f FAILED-$suite ]]; then
      echo "the $suite session FAILED: $(cat FAILED-$suite)"; found=yes
    fi
  done
  if running; then
    echo "running since $(date -r session.pid '+%F %T'), now $(date '+%T'); units of work done: $(find results results-smoke -path '*/units/*' -name '*.json' 2>/dev/null | wc -l)"
    tail -8 "$log"
  elif [[ -f $log ]]; then
    [[ $found == yes ]] || echo "not running, and not finished: it was stopped. ./session.sh start goes on from where it was"
    echo; echo "the end of the log:"; tail -25 "$log"
  else
    echo "not started: ./session.sh start --smoke"
  fi
}

# The tables of what is measured. If they cannot be made, the results are complete without them, and are packed
tables() {
  python3 "$frameworks/report.py" "$1/results.json" > "$1/REPORT.md" 2> "$1/report-errors.log" && rm -f "$1/report-errors.log" \
    || echo "$(date '+%F %T') the tables could not be made ($1/report-errors.log says why): the results are packed without them"
}

# What the session that is running, or was run last, has so far: collected, with its tables, and packed
pack() {
  local out=results; [[ -d $out/units ]] || out=results-smoke
  [[ -d $out/units ]] || die "nothing measured yet"
  python3 "$frameworks/run.py" "$out" --collect > /dev/null
  tables "$out"
  cp "$log" "$out/session.log"
  tar -czf results-so-far.tar.gz --exclude='*.state' "$out"
  echo "packed $out as it is now: $root/results-so-far.tar.gz ($(du -h results-so-far.tar.gz | cut -f1))"
}

# ── the session itself: called by start, detached ─────────────────────────────────────────────────────────────────────

session() {
  local suite=$1 core=$2 label=$3 rounds=$4 jobs=$5 limit=$6 only_frameworks=$7 only_systems=$8 installing=$9 only_problems=${10}
  local out=results; [[ $suite == smoke ]] && out=results-smoke
  trap 'echo "$(date "+%F %T") stopped at: $BASH_COMMAND" > FAILED-'"$suite" ERR

  echo "$(date '+%F %T') $suite session on $label, C++QED at $(cat COMMIT), core $core, $rounds processes per timing, $limit s for a solution"

  mkdir -p "$env" "$out"
  wanted() { [[ -z $only_frameworks || ,$only_frameworks, == *,$1,* ]]; }  # whether a framework is in the session
  # the installs of an earlier bundle, where Julia and QuantumOptics.jl were one step
  if [[ -f $env/done-julia && -f $env/julia-project/Manifest.toml && ! -e $env/done-quantumoptics && ! -e $env/failed-quantumoptics ]]; then
    cp "$env/done-julia" "$env/done-quantumoptics"
  fi
  if [[ $installing == yes ]]; then
    if wanted qutip || wanted qiskit-dynamics || wanted dynamiqs; then
      step uv
      if [[ -f $env/done-uv ]]; then
        if wanted qutip; then step qutip; fi
        if wanted qiskit-dynamics; then step qiskit-dynamics; fi
        if wanted dynamiqs; then step dynamiqs; fi
      else
        echo "                    without uv there is no Python environment: QuTiP, Qiskit Dynamics and dynamiqs are left out"
      fi
    fi
    if wanted quantumoptics || wanted quantumtoolbox; then
      step julia
      if [[ -f $env/done-julia ]]; then
        if wanted quantumoptics; then step quantumoptics; fi
        if wanted quantumtoolbox; then step quantumtoolbox; fi
      else
        echo "                    without Julia, QuantumOptics.jl and QuantumToolbox.jl are left out"
      fi
    fi
  else
    echo "                    nothing is installed (--no-install)"
  fi
  write_drivers

  [[ -f build/CMakeCache.txt ]] || configure > configure.log 2>&1
  echo "$(date '+%F %T') building with $jobs compilers at once"
  if ! cmake --build build --target frameworkBenchmarks -j "$jobs" > build.log 2>&1; then
    echo "the build failed; the end of build.log:"; tail -60 build.log
    echo "$(date '+%F %T') the build failed: its output is in $root/build.log" > "FAILED-$suite"
    exit 1
  fi

  {
    echo "revision:     $(cat COMMIT)"
    echo "dependencies: $(tr '\n' ' ' < DEPENDENCIES)"
    echo "compiler:     $(command -v g++): $(g++ --version | head -1)"
    echo "build type:   $(sed -n 's/^CMAKE_BUILD_TYPE:[A-Z]*=//p' build/CMakeCache.txt)"
    echo "-march:       $(sed -n 's/^CPPQED_ARCH:[A-Z]*=//p' build/CMakeCache.txt)"
    grep -E 'Memory allocator|Found Boost|Eigen [0-9]' configure.log | sed 's/^-- /              /'
  } > "$out/build.txt"

  echo "$(date '+%F %T') measuring"
  # of the frameworks named, those that are there: one that could not be installed is left out, which is not an error
  local chosen=
  if [[ -n $only_frameworks ]]; then
    chosen=$(python3 -c 'import json, sys
there = ["cppqed", "pyref", *json.load(open(sys.argv[1]))]
print(",".join(f for f in sys.argv[2].split(",") if f in there))' "$env/drivers.json" "$only_frameworks")
  fi
  # shellcheck disable=SC2086
  python3 "$frameworks/run.py" "$out" --build build --drivers "$env/drivers.json" --suite "$suite" --core "$core" --rounds "$rounds" \
          --label "$label" --commit "$(cat COMMIT)" --time-limit "$limit" \
          ${chosen:+--frameworks "$chosen"} ${only_systems:+--systems "$only_systems"} ${only_problems:+--problems "$only_problems"}
  tables "$out"

  if [[ $suite == full ]]; then
    echo "$(date '+%F %T') the time of compiling each executable"
    compile_times | tee "$out/compile-times.txt"
  fi

  echo "$(date '+%F %T') packing"
  mkdir -p "$out/env"
  cp configure.log build.log COMMIT DEPENDENCIES "$out/"
  cp "$env"/*.freeze "$env"/install-*.log "$env/drivers.json" "$out/env/" 2>/dev/null || true
  for project in julia-project:julia julia-quantumtoolbox:julia-quantumtoolbox; do  # as benchmarks/frameworks/env names them
    if [[ -f $env/${project%%:*}/Manifest.toml ]]; then
      mkdir -p "$out/env/${project##*:}"
      cp "$env/${project%%:*}/Project.toml" "$env/${project%%:*}/Manifest.toml" "$out/env/${project##*:}/"
    fi
  done
  cp "$log" "$out/session.log"
  # without the states that were handed from one framework to another: they are large, and made again by a run
  tar -czf "$out.tar.gz" --exclude='*.state' "$out"
  date '+%F %T' > "FINISHED-$suite"
  echo "$(date '+%F %T') finished: $out.tar.gz ($(du -h "$out.tar.gz" | cut -f1))"
}

# ── the commands ───────────────────────────────────────────────────────────────────────────────────────────────────────

command=${1:-}; shift || true
case $command in
  check) check;;
  status) status;;
  pack) pack;;
  stop)
    if running; then
      pid=$(cat session.pid)
      had_smoke=no; [[ -f FAILED-smoke ]] && had_smoke=yes
      had_full=no; [[ -f FAILED-full ]] && had_full=yes
      # start made the session a process group of its own (setsid), and everything it runs is in it
      kill -TERM -- "-$pid" 2>/dev/null || kill -TERM "$pid" 2>/dev/null || true
      for _ in 1 2 3 4 5 6 7 8 9 10; do
        pgrep -g "$pid" > /dev/null 2>&1 || break
        sleep 1
      done
      if pgrep -g "$pid" > /dev/null 2>&1; then
        kill -KILL -- "-$pid" 2>/dev/null || true
        sleep 1
      fi
      # what the session may have written about being stopped is not a failure
      [[ $had_smoke == yes ]] || rm -f FAILED-smoke
      [[ $had_full == yes ]] || rm -f FAILED-full
      echo "$(date '+%F %T') stopped by ./session.sh stop" >> "$log"
      echo "stopped the session (process group $pid). ./session.sh start, with the options it had, goes on from where it was;"
      echo "./session.sh pack packs what there is."
    else
      echo "no session is running here"
    fi;;
  install) install "$@";;
  start)
    suite=full; core=10; label=zen2-vm; rounds=3; jobs=; limit=; only_frameworks=; only_systems=; only_problems=; installing=yes
    while [[ $# -gt 0 ]]; do
      case $1 in
        --smoke)      suite=smoke; shift;;
        --core)       core=${2:?--core needs a core number}; shift 2;;
        --label)      label=${2:?--label needs a text}; shift 2;;
        --rounds)     rounds=${2:?--rounds needs a number}; shift 2;;
        --jobs)       jobs=${2:?--jobs needs a number}; shift 2;;
        --time-limit) limit=${2:?--time-limit needs a number of seconds}; shift 2;;
        --frameworks) only_frameworks=${2:?--frameworks needs a list}; shift 2;;
        --systems)    only_systems=${2:?--systems needs a list}; shift 2;;
        --problems)   only_problems=${2:?--problems needs a list}; shift 2;;
        --no-install) installing=no; shift;;
        *) die "unknown option $1";;
      esac
    done
    [[ -n $limit ]] || { [[ $suite == smoke ]] && limit=300 || limit=1800; }
    [[ $label =~ ^[A-Za-z0-9._-]+$ ]] || die "--label: letters, digits, dots, dashes and underscores only: $label"
    running && die "a session is running here already: ./session.sh status"
    [[ ! -e FINISHED-$suite ]] || die "this directory has the finished $suite session: for another one unpack the bundle elsewhere"
    taskset -c "$core" true 2>/dev/null || die "cannot pin to core $core: choose another with --core"
    if [[ -z $jobs ]]; then
      jobs=$(awk -v n="$(nproc)" '/MemAvailable/{j=int($2/1048576/2.5); if (j<1) j=1; if (j>n) j=n; print j}' /proc/meminfo)
    fi
    rm -f "FAILED-$suite"
    # detached from the terminal and from the session of the login: a dropped connection doesn't stop it
    setsid nohup "$0" run-detached "$suite" "$core" "$label" "$rounds" "$jobs" "$limit" "$only_frameworks" "$only_systems" "$installing" "$only_problems" >> "$log" 2>&1 < /dev/null &
    echo $! > session.pid
    sleep 1
    echo "started the $suite session (process $(cat session.pid)). It goes on without this connection."
    echo "Look in with: $root/session.sh status"
    ;;
  run-detached) session "$@";;
  *) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 2;;
esac
