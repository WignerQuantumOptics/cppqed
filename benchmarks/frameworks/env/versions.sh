# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
# What session.sh installs for the framework benchmarks (#80), read by it as shell variables.
# The Python packages are in requirements-*.txt beside this file. Looked up on 2026-12-26.

# uv, which fetches a Python of its own and makes the two Python environments without root:
# https://github.com/astral-sh/uv/releases (the checksum is that of the release's .sha256 file)
UV_VERSION=0.14.0
UV_SHA256=5ef099434875a9c9178db4c6d058b829f9b0619aaf9258ee38dec848acc216b9

# QuTiP 5.4 needs Python 3.12 or later; Qiskit Dynamics 0.6.0 runs on 3.10 to 3.13
PYTHON_VERSION=3.12

# Julia, the current stable release: https://julialang.org/downloads/manual-downloads/
# (checksum from https://julialang-s3.julialang.org/bin/checksums/julia-1.13.5.sha256)
JULIA_VERSION=1.13.5
JULIA_SHA256=3e43b510e4174d2cf711d181eeb6980f87116224eac9d8c9a0ec21d6ec8acad1

# the latest registered QuantumOptics.jl, and the JSON package that its driver reads the jobs with
QUANTUMOPTICS_VERSION=1.2.10
JSON_VERSION=0.21.4

# QuantumToolbox.jl, in a Julia project of its own (looked up on 2026-12-29)
QUANTUMTOOLBOX_VERSION=0.52.0
