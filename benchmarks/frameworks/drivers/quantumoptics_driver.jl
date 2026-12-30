# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#
# The QuantumOptics.jl driver of the framework benchmarks (#80).
#
# usage: julia --project=ENVIRONMENT quantumoptics_driver.jl JOB.json RESULT.json     (protocol.py describes the two files)
#
# Written for QuantumOptics.jl 1.2.10 (QuantumOpticsBase 0.5.16).
#
# The configuration of a job:
#   operators   sparse: the operators of the whole space as sparse matrices, tensor products of the model's local ones.
#                       This is the usual way: timeevolution.master, mcwf and schroedinger as they are documented.
#               lazy:   the non-Hermitian Hamiltonian as a LazySum of LazyTensors, one for each term of the model, and
#                       the jump operators as LazyTensors. Nothing is formed in the whole space, which is the
#                       counterpart of how C++QED applies a composite system. The solvers are those that take the
#                       non-Hermitian Hamiltonian (master_nh, mcwf_nh): with lazy operators the others apply every
#                       jump operator and its adjoint at each evaluation of the right-hand side.
#   adjoints    of the lazy operators; only the master equation needs them (ρ is multiplied by them from the right):
#               own (the default): master_nh makes them itself, with `dagger`, as when a user gives none;
#               sparse: they are given to it, each factor of a LazyTensor a sparse matrix of its own (`lazyadjoint`).
#               In the source of QuantumOpticsBase the two are applied by different kernels. Which one is faster was
#               not known when this was written, so there is a configuration for each.
#
# The ODE integrator is the default one, DP5 (Dormand-Prince 5(4)), with the tolerances of the job.
#
# What is timed is the call of the solver, as for every framework: the operators are built before, and a first
# solution, which Julia compiles for, is not counted (it is reported as seconds_first_call). It is over a thousandth
# of the time, with every instant of output: with two instants, as it was at first, the first timed solution of a
# process was still slower than the following ones (by 4 to 60 ms, in the smoke session of 2026-12-29).
#
# - A tensor product has its first factor as the fast index, as the model has axis 0: nothing is reordered.
# - Subnormal numbers are flushed to zero, as the benchmarks of QuantumOptics.jl do, and as C++QED does.
# - The instant of a jump is a root of the norm on the interpolant of a step: there is no tolerance to set for it.
# - A solver that runs out of steps returns fewer instants than asked for, without an error: that is checked.

using LinearAlgebra
using SparseArrays
using QuantumOptics
import JSON

include(joinpath(@__DIR__, "protocol.jl"))  # what the Julia drivers share: the files of a job, the timing of its runs

const MAXITERS = typemax(Int)  # of the integrator: never the limit

"The adjoint of a LazyTensor of sparse factors, with factors that are sparse matrices again"
lazyadjoint(t) = LazyTensor(t.basis_r, t.basis_l, t.indices, Tuple(SparseOperator(o.basis_r, o.basis_l, sparse(o.data')) for o in t.operators), conj(t.factor))


function main()
    length(ARGS) == 2 || error("usage: quantumoptics_driver.jl JOB.json RESULT.json")
    job = JSON.parsefile(ARGS[1])
    model = JSON.parsefile(job["model"])
    config = job["config"]
    path = ARGS[2]
    result = Dict{String,Any}("framework" => "quantumoptics", "config" => config, "problem" => job["problem"], "runs" => Any[], "finished" => false)
    write_result(path, result)

    set_zero_subnormals(true)
    BLAS.set_num_threads(1)

    lazy = get(config, "operators", "sparse") == "lazy"
    given_adjoints = lazy && get(config, "adjoints", "own") == "sparse"
    times = Float64.(job["times"])
    dims = Int.(model["dims"])
    R = length(dims)
    D = prod(dims)

    # ── the operators ──────────────────────────────────────────────────────────────────────────────────────────────────

    start = time_ns()
    bases = [NLevelBasis(d) for d in dims]
    b = reduce(tensor, bases)
    identities = [SparseOperator(bases[k], sparse(ComplexF64(1) * I, dims[k], dims[k])) for k in 1:R]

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
        small[name] = SparseOperator(bases[k], sparse(rows, columns, values, dims[k], dims[k]))
        axisof[name] = k
    end

    # a sum of terms as a sparse operator of the whole space: the first factor of a tensor product is the fast index
    function whole(terms)
        total = nothing
        for term in terms
            on = Dict{Int,Any}()
            for name in term[2]
                on[axisof[String(name)]] = small[String(name)]
            end
            op = complexof(term[1]) * reduce(tensor, [get(on, k, identities[k]) for k in 1:R])
            total = total === nothing ? op : total + op
        end
        total === nothing ? SparseOperator(b, spzeros(ComplexF64, D, D)) : total
    end

    # a term as a LazyTensor, with the given factor instead of its own if there is one
    function lazytensor(term, operators, factor)
        names = [String(name) for name in term[2]]
        isempty(names) && error("a term without an operator has no lazy form")
        sites = [axisof[name] for name in names]
        order = sortperm(sites)
        LazyTensor(b, sites[order], Tuple(operators(names[i]) for i in order), factor)
    end

    H = whole(model["H"])
    J = [whole(c["terms"]) for c in model["c_ops"]]
    eops = [whole(e["terms"]) for e in model["e_ops"]]
    product = reduce(tensor, [Ket(bases[k], ComplexF64[complexof(a) for a in model["psi0"][k]]) for k in 1:R])
    psi0 = product
    if get(job, "psi0", nothing) !== nothing
        filesize(job["psi0"]) == 16 * D || error("$(job["psi0"]) holds $(div(filesize(job["psi0"]), 16)) amplitudes, not $D")
        data = Vector{ComplexF64}(undef, D)
        read!(job["psi0"], data)
        psi0 = Ket(b, data)
    end

    # K = -iH - ½ΣJ†J, and the non-Hermitian Hamiltonian H - (i/2)ΣJ†J, which is what a trajectory integrates between two jumps
    JdaggerJ = spzeros(ComplexF64, D, D)
    for j in J
        JdaggerJ += sparse(j.data' * j.data)
    end
    Hnh = SparseOperator(b, H.data - 0.5im * JdaggerJ)

    Hnh_lazy = nothing
    Hnh_lazy_dagger = nothing
    J_lazy = Any[]
    J_lazy_dagger = Any[]
    if lazy
        R >= 2 || error("lazy operators need a composite system")
        parts = Any[lazytensor(term, name -> small[name], complexof(term[1])) for term in model["H"]]
        for c in model["c_ops"]
            length(c["terms"]) == 1 || error("a jump operator of several terms has no lazy form here")
            term = c["terms"][1]
            square = name -> SparseOperator(bases[axisof[name]], sparse(small[name].data' * small[name].data))
            push!(parts, lazytensor(term, square, -0.5im * abs2(complexof(term[1]))))
            push!(J_lazy, lazytensor(term, name -> small[name], complexof(term[1])))
        end
        Hnh_lazy = LazySum(parts...)
        J_lazy = identity.(J_lazy)  # a vector of operators, not of anything
        if given_adjoints
            Hnh_lazy_dagger = LazySum([lazyadjoint(part) for part in parts]...)
            J_lazy_dagger = [lazyadjoint(j) for j in J_lazy]
        end
    end

    versions = Dict{String,Any}("julia" => string(VERSION), "QuantumOptics" => string(pkgversion(QuantumOptics)))
    try
        versions["QuantumOpticsBase"] = string(pkgversion(QuantumOptics.QuantumOpticsBase))
    catch
    end
    try
        versions["JSON"] = string(pkgversion(JSON))
    catch
    end
    result["versions"] = versions
    result["threads"] = Dict("julia" => Threads.nthreads(), "blas" => BLAS.get_num_threads())
    result["seconds_setup"] = (time_ns() - start) / 1e9
    # the type of a LazySum names every one of its terms: its size says as much
    result["data_types"] = Dict("H" => string(typeof(H.data)), "Hnh" => lazy ? "LazySum of $(length(parts)) LazyTensors" : string(typeof(Hnh.data)))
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
            check["K"] = largest_deviation(-im * H.data - 0.5 * JdaggerJ, K)
            check["J"] = [largest_deviation(sparse(j.data), reference) for (j, reference) in zip(J, Js)]
            check["psi0"] = Float64(maximum(abs, product.data - psi))
            check["ok"] = max(check["K"], check["psi0"], check["J"]...) <= CHECK_TOLERANCE
            if lazy  # what this configuration is solved with, as sparse matrices, against the operators just compared
                try
                    deviations = Float64[largest_deviation(sparse(Hnh_lazy).data, Hnh.data)]
                    for (a, j) in zip(J_lazy, J)
                        push!(deviations, largest_deviation(sparse(a).data, j.data))
                    end
                    if given_adjoints
                        push!(deviations, largest_deviation(sparse(Hnh_lazy_dagger).data, sparse(Hnh.data')))
                        for (a, j) in zip(J_lazy_dagger, J)
                            push!(deviations, largest_deviation(sparse(a).data, sparse(j.data')))
                        end
                    end
                    check["lazy"] = maximum(deviations)
                    check["ok"] = check["ok"] && check["lazy"] <= CHECK_TOLERANCE
                catch e  # the conversion is not what is measured: without it, the solutions still have to reach the reference
                    check["lazy_not_compared"] = first(sprint(showerror, e), 500)
                end
            end
        end
        result["check"] = check
        write_result(path, result)
    end

    # ── the problems ──────────────────────────────────────────────────────────────────────────────────────────────────

    if job["problem"] != "check"
        observe(state) = ComplexF64[expect(op, state) for op in eops]
        whole_run(tout, instants) = length(tout) == length(instants) || error("the solver stopped after $(length(tout)) of the $(length(instants)) instants")

        function master(run, instants)
            fout(t, rho) = observe(rho)
            if !lazy
                tout, values = timeevolution.master(instants, psi0, H, J; fout=fout, reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS)
            elseif given_adjoints
                tout, values = timeevolution.master_nh(instants, psi0, Hnh_lazy, J_lazy; Hnhdagger=Hnh_lazy_dagger, Jdagger=J_lazy_dagger, fout=fout,
                                                       reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS)
            else
                tout, values = timeevolution.master_nh(instants, psi0, Hnh_lazy, J_lazy; fout=fout, reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS)
            end
            whole_run(tout, instants)
            Dict{String,Any}("values" => [flat_values(v, model) for v in values])
        end

        # the state is not normalized here, and neither are the values: the norm is one of them
        function nojump(run, instants)
            fout(t, psi) = observe(psi)
            tout, values = timeevolution.schroedinger(instants, psi0, lazy ? Hnh_lazy : Hnh; fout=fout, reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS)
            whole_run(tout, instants)
            Dict{String,Any}("values" => [flat_values(v, model) for v in values])
        end

        # between jumps the norm of the state decays: the values are divided by it
        function trajectories(run, instants)
            fout(t, psi) = observe(psi) ./ real(dot(psi.data, psi.data))
            each = Vector{Vector{Float64}}[]
            jumps = Int[]
            for seed in run["seeds"]
                tout, values, jump_times, jump_indices = lazy ?
                    timeevolution.mcwf_nh(instants, psi0, Hnh_lazy, J_lazy; seed=UInt(seed), fout=fout, display_jumps=true,
                                          reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS) :
                    timeevolution.mcwf(instants, psi0, H, J; seed=UInt(seed), fout=fout, display_jumps=true,
                                       reltol=run["rtol"], abstol=run["atol"], maxiters=MAXITERS)
                whole_run(tout, instants)
                push!(each, [flat_values(v, model) for v in values])
                push!(jumps, length(jump_times))
            end
            ensemble_average(each, jumps)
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
