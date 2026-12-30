# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#
# The QuantumToolbox.jl driver of the framework benchmarks (#80).
#
# usage: julia --project=ENVIRONMENT quantumtoolbox_driver.jl JOB.json RESULT.json     (protocol.py describes the two files)
#
# Written for QuantumToolbox.jl 0.52.0 (matrix_form, a random generator instead of seeds, no jump callback to choose).
#
# The configuration of a job:
#   alg          the ODE integrator: DP5 (Dormand-Prince 5(4), the default of mesolve and mcsolve) or Vern7 (Verner's
#                7(6), the default of sesolve)
#   matrix_form  master equation only. false, the default of mesolve: ρ is a vector, and the Liouvillian a sparse
#                matrix of the squared dimension. true: ρ stays a matrix, multiplied from the left and from the right,
#                which the documentation has for large Hilbert spaces (since 0.48). In this form the package takes
#                an expectation value with a loop over all the elements of ρ (in 0.52.0): that is in its times
#
# What is timed is the call of the solver, as for every framework: the operators are built before, and a first
# solution, which Julia compiles for, is not counted (it is reported as seconds_first_call). That first solution is
# over a thousandth of the time with every instant of output, so that what saves between two steps is compiled too;
# for trajectories it is a whole trajectory, so that a jump is.
#
# - The operators are sparse matrices of the whole space: QuantumToolbox's tensor products of the model's local
#   operators. Its tensor is kron, with the last factor as the fast index, so the factor of axis 0 comes last.
# - The evolution between jumps and the trajectories get the same integrator, whichever it is: sesolve and mcsolve
#   have different defaults, and the tolerance of the trajectories is calibrated on the former.
# - For the evolution between jumps sesolve is given the non-Hermitian Hamiltonian: it checks nothing and normalizes
#   nothing, so the values are those of the state as it is, and the norm is one of them. (mesolve is never given
#   it: that one takes its Hamiltonian for Hermitian.)
# - Trajectories are one call of mcsolve, one after the other in the process (EnsembleSerial), from a generator made
#   of the first seed of the run: mcsolve takes one generator, not a seed for each trajectory. Their values are
#   those of normalized states. The instant of a jump is a root of the norm on the interpolant of a step: since
#   0.51 there is nothing to set for it.
# - A solution that did not reach the end says so in its return code, which is checked. An ensemble has no return
#   code for each trajectory; the integrator is given no limit of steps to run into.
# - mcsolve keeps the solution of every trajectory until it returns (some twenty state vectors each): with a
#   thousand trajectories of ten thousand amplitudes, gigabytes.
# - Subnormal numbers are flushed to zero, as in the QuantumOptics.jl driver and in C++QED.

using LinearAlgebra
using SparseArrays
using Random
using QuantumToolbox
import JSON

include(joinpath(@__DIR__, "protocol.jl"))  # what the Julia drivers share: the files of a job, the timing of its runs

const MAXITERS = typemax(Int)  # of the integrator: never the limit


function main()
    length(ARGS) == 2 || error("usage: quantumtoolbox_driver.jl JOB.json RESULT.json")
    job = JSON.parsefile(ARGS[1])
    model = JSON.parsefile(job["model"])
    config = job["config"]
    path = ARGS[2]
    result = Dict{String,Any}("framework" => "quantumtoolbox", "config" => config, "problem" => job["problem"], "runs" => Any[], "finished" => false)
    write_result(path, result)

    set_zero_subnormals(true)
    BLAS.set_num_threads(1)

    matrix_form = get(config, "matrix_form", false) === true
    # the integrators are QuantumToolbox's own imports: it does not export them
    algorithm() = get(config, "alg", "DP5") == "Vern7" ? QuantumToolbox.Vern7(lazy = false) : QuantumToolbox.DP5()
    times = Float64.(job["times"])
    dims = Int.(model["dims"])
    R = length(dims)
    D = prod(dims)
    factor_dims = Tuple(reverse(dims))  # the dimensions in the order of the factors of a tensor product

    # ── the operators ──────────────────────────────────────────────────────────────────────────────────────────────────

    start = time_ns()
    identities = [Qobj(sparse(one(ComplexF64) * I, dims[k], dims[k]); dims = (dims[k],)) for k in 1:R]

    small = Dict{String,Any}()
    axisof = Dict{String,Int}()
    for (name, entry) in model["local"]
        k = Int(entry["axis"]) + 1
        rows = Int[]
        columns = Int[]
        values = ComplexF64[]
        for e in entry["entries"]
            push!(rows, Int(e[1]) + 1)
            push!(columns, Int(e[2]) + 1)
            push!(values, complex(Float64(e[3]), Float64(e[4])))
        end
        small[name] = Qobj(sparse(rows, columns, values, dims[k], dims[k]); dims = (dims[k],))
        axisof[name] = k
    end

    # a sum of terms as a sparse operator of the whole space: the last factor of a tensor product is the fast index
    function whole_operator(terms)
        total = nothing
        for term in terms
            on = Dict{Int,Any}()
            for name in term[2]
                on[axisof[String(name)]] = small[String(name)]
            end
            op = complexof(term[1]) * reduce(tensor, [get(on, k, identities[k]) for k in R:-1:1])
            total = total === nothing ? op : total + op
        end
        total === nothing ? Qobj(spzeros(ComplexF64, D, D); dims = factor_dims) : total
    end

    H = whole_operator(model["H"])
    J = [whole_operator(c["terms"]) for c in model["c_ops"]]
    eops = [whole_operator(e["terms"]) for e in model["e_ops"]]
    product = reduce(tensor, [Qobj(ComplexF64[complexof(a) for a in model["psi0"][k]]; dims = (dims[k],)) for k in R:-1:1])
    psi0 = product
    if get(job, "psi0", nothing) !== nothing
        filesize(job["psi0"]) == 16 * D || error("$(job["psi0"]) holds $(div(filesize(job["psi0"]), 16)) amplitudes, not $D")
        data = Vector{ComplexF64}(undef, D)
        read!(job["psi0"], data)
        psi0 = Qobj(data; dims = factor_dims)
    end

    # K = -iH - ½ΣJ†J, and the non-Hermitian Hamiltonian H - (i/2)ΣJ†J, which is what a trajectory integrates between two jumps
    JdaggerJ = spzeros(ComplexF64, D, D)
    for j in J
        JdaggerJ += sparse(j.data' * j.data)
    end
    Hnh = Qobj(sparse(H.data) - 0.5im * JdaggerJ; dims = factor_dims)

    versions = Dict{String,Any}("julia" => string(VERSION), "QuantumToolbox" => string(pkgversion(QuantumToolbox)))
    try
        versions["JSON"] = string(pkgversion(JSON))
    catch
    end
    result["versions"] = versions
    result["threads"] = Dict("julia" => Threads.nthreads(), "blas" => BLAS.get_num_threads())
    result["seconds_setup"] = (time_ns() - start) / 1e9
    result["data_types"] = Dict("H" => string(typeof(H.data)), "psi0" => string(typeof(psi0.data)))
    write_result(path, result)

    # ── the comparison with C++QED's operators ────────────────────────────────────────────────────────────────────────

    if get(job, "operators", nothing) !== nothing
        rdims, K, Js, labels, psi = read_operators(job["operators"])
        check = Dict{String,Any}("labels" => labels)
        if rdims != dims
            check["ok"] = false
            check["why"] = "dimensions $rdims in the file, $dims in the model"
        elseif length(Js) != length(J)
            check["ok"] = false
            check["why"] = "$(length(Js)) jump operators in the file, $(length(J)) in the model"
        else
            check["K"] = largest_deviation(-im * sparse(H.data) - 0.5 * JdaggerJ, K)
            check["J"] = [largest_deviation(sparse(j.data), reference) for (j, reference) in zip(J, Js)]
            check["psi0"] = Float64(maximum(abs, product.data - psi))
            check["ok"] = max(check["K"], check["psi0"], check["J"]...) <= CHECK_TOLERANCE
        end
        result["check"] = check
        write_result(path, result)
    end

    # ── the problems ──────────────────────────────────────────────────────────────────────────────────────────────────

    if job["problem"] != "check"
        reached_the_end(sol) = occursin("Success", string(sol.retcode)) || error("the integration ended with the return code $(sol.retcode)")
        # sol.expect[observable, instant] -> for each instant the numbers of the output
        values_at_instants(expect) = [flat_values(expect[:, k], model) for k in axes(expect, 2)]

        function master(run, instants)
            sol = mesolve(H, psi0, instants, J; alg = algorithm(), e_ops = eops, progress_bar = Val(false),
                          matrix_form = matrix_form ? Val(true) : Val(false),
                          reltol = Float64(run["rtol"]), abstol = Float64(run["atol"]), maxiters = MAXITERS)
            reached_the_end(sol)
            Dict{String,Any}("values" => values_at_instants(sol.expect))
        end

        # the state is not normalized here, and neither are the values: the norm is one of them
        function nojump(run, instants)
            sol = sesolve(Hnh, psi0, instants; alg = algorithm(), e_ops = eops, progress_bar = Val(false),
                          reltol = Float64(run["rtol"]), abstol = Float64(run["atol"]), maxiters = MAXITERS)
            reached_the_end(sol)
            Dict{String,Any}("values" => values_at_instants(sol.expect))
        end

        # sol.expect[observable, trajectory, instant], of normalized states; col_times has the instants of the jumps of each trajectory
        function trajectories(run, instants)
            seeds = run["seeds"]
            n = length(seeds)
            sol = mcsolve(H, psi0, instants, J; alg = algorithm(), e_ops = eops, ntraj = n, ensemblealg = QuantumToolbox.EnsembleSerial(),
                          rng = Xoshiro(Int(seeds[1])), progress_bar = Val(false), keep_runs_results = Val(true),
                          reltol = Float64(run["rtol"]), abstol = Float64(run["atol"]), maxiters = MAXITERS)
            expect = sol.expect
            each = [[flat_values(expect[:, i, k], model) for k in axes(expect, 3)] for i in 1:n]
            ensemble_average(each, Int[length(c) for c in sol.col_times])
        end

        solve = Dict("master" => master, "nojump" => nojump, "trajectories" => trajectories)[job["problem"]]

        # A first solution, for the compilation. A trajectory has to be a whole one, so that a jump is compiled as well
        first_solution(job, result, path) do first_run
            if job["problem"] == "trajectories"
                first_run["seeds"] = [0]
                solve(first_run, times)
                ensemble_average([[[0.0, 1.0]], [[1.0, 0.0]]], [0, 1])  # the statistics of several trajectories, compiled here too
            else
                solve(first_run, times .* 1e-3)  # every instant, so that what saves between two steps is compiled as well
            end
        end

        timed_runs(job, result, path, run -> solve(run, times))
    end

    result["finished"] = true
    write_result(path, result)
end

run_driver(main)
