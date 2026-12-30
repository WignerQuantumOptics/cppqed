# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#
# What the Julia drivers of the framework benchmarks share (#80): the counterpart of protocol.py, which describes
# the two files of a job. A driver includes this file after its own `using` lines:
#
#   include(joinpath(@__DIR__, "protocol.jl"))
#   function main() … end      # reads the job, builds the operators, and calls timed_runs
#   run_driver(main)

using SparseArrays
import JSON

# How far an operator may be from the C++QED one, element by element, on the scale of its largest element where
# that is above 1 (protocol.py has why)
const CHECK_TOLERANCE = 1e-12
complexof(x) = complex(Float64(x[1]), Float64(x[2]))


function write_result(path, data)
    open(path * ".part", "w") do io
        JSON.print(io, data)
    end
    mv(path * ".part", path; force=true)
end


"The file that the C++QED executable writes with --dumpOperators: dims, K, the jump operators with their labels, and the state"
function read_operators(path)
    lines = readlines(path)
    (!isempty(lines) && lines[1] == "cppqed-frameworks-benchmark operators 1") || error("$path is not a file of operators")
    dims = Int[]
    K = nothing
    Js = Any[]
    labels = String[]
    psi = ComplexF64[]
    k = 2
    while k <= length(lines)
        head = split(lines[k])
        k += 1
        if head[1] == "dims"
            dims = parse.(Int, head[3:end])
        elseif head[1] == "K" || head[1] == "J"
            n = parse(Int, head[2])
            D = prod(dims)
            rows = Int[]
            columns = Int[]
            values = ComplexF64[]
            for line in lines[k:k+n-1]
                f = split(line)
                push!(rows, parse(Int, f[1]) + 1)
                push!(columns, parse(Int, f[2]) + 1)
                push!(values, complex(parse(Float64, f[3]), parse(Float64, f[4])))
            end
            k += n
            matrix = sparse(rows, columns, values, D, D)
            if head[1] == "K"
                K = matrix
            else
                push!(Js, matrix)
                push!(labels, join(head[3:end], " "))
            end
        elseif head[1] == "psi"
            n = parse(Int, head[2])
            for line in lines[k:k+n-1]
                f = split(line)
                push!(psi, complex(parse(Float64, f[1]), parse(Float64, f[2])))
            end
            k += n
        elseif head[1] == "end"
            K === nothing && error("$path has no K")
            return dims, K, Js, labels, psi
        else
            error("$path: unexpected line $(lines[k-1])")
        end
    end
    error("$path is cut short")
end


"The largest deviation of an element of a from that of the reference, on the scale of the largest element of the reference where that is above 1"
function largest_deviation(a, reference)
    d = a - reference
    scale = isempty(nonzeros(reference)) ? 1.0 : max(1.0, Float64(maximum(abs, nonzeros(reference))))
    isempty(nonzeros(d)) ? 0.0 : Float64(maximum(abs, nonzeros(d))) / scale
end


"The expectation values of e_ops as the numbers of the output: a complex one as two"
function flat_values(row, model)
    out = Float64[]
    for (v, e) in zip(row, model["e_ops"])
        isfinite(v) || error("the solution is not finite")
        push!(out, real(v))
        e["complex"] && push!(out, imag(v))
    end
    out
end


mean_of(v) = sum(v) / length(v)

"The standard error of the mean of v"
sem_of(v) = length(v) > 1 ? sqrt(sum(abs2, v .- mean_of(v)) / (length(v) - 1) / length(v)) : 0.0


"each[trajectory][instant][number] -> the mean and its standard error"
function ensemble_average(each, jumps)
    n = length(each)
    instants = length(each[1])
    numbers = length(each[1][1])
    means = [[mean_of([each[i][k][j] for i in 1:n]) for j in 1:numbers] for k in 1:instants]
    errors = [[sem_of([each[i][k][j] for i in 1:n]) for j in 1:numbers] for k in 1:instants]
    Dict{String,Any}("values" => means, "sem" => errors, "trajectories" => n, "jumps" => mean_of(jumps), "jumps_sem" => sem_of(jumps))
end


"The runs of a job: solve(run) -> the entries of the result besides the time. A run that fails is recorded and the next one tried"
function timed_runs(job, result, path, solve)
    limit = get(job, "time_limit", nothing)
    over = nothing
    stop = get(job, "stop", nothing)
    for run in job["runs"]
        stop !== nothing && isfile(stop) && break  # run.py has what it needs: the remaining runs are left
        entry = Dict{String,Any}("rtol" => run["rtol"], "atol" => run["atol"])
        if over !== nothing
            entry["skipped"] = "a run before this took $(round(Int, over)) s, over the limit of $(round(Int, limit)) s"
        else
            try
                seconds = Float64[]
                solved = Dict{String,Any}()
                for _ in 1:get(run, "repeats", 1)
                    start = time_ns()
                    solved = solve(run)
                    push!(seconds, (time_ns() - start) / 1e9)
                    if limit !== nothing && seconds[end] > limit
                        over = seconds[end]
                        break
                    end
                end
                entry["seconds"] = seconds
                merge!(entry, solved)
            catch e
                showerror(stderr, e, catch_backtrace())  # the whole of it into the log
                println(stderr)
                entry["error"] = first(sprint(showerror, e), 2000)
            end
        end
        push!(result["runs"], entry)
        write_result(path, result)
    end
end

"""
The first solution of a process, which Julia compiles for: `solve_once(run)` with a copy of the first run of the job.
It is not counted, and is reported as seconds_first_call. If it fails, the driver goes on: the runs that follow fail
in the same way if they do, and are recorded one by one.
"""
function first_solution(solve_once, job, result, path)
    (get(job, "warmup", false) && !isempty(job["runs"])) || return
    start = time_ns()
    try
        solve_once(copy(job["runs"][1]))
    catch e
        showerror(stderr, e, catch_backtrace())
        println(stderr)
        result["first_call_error"] = first(sprint(showerror, e), 2000)
    end
    result["seconds_first_call"] = (time_ns() - start) / 1e9
    write_result(path, result)
end


"Runs the main function of a driver. An error anywhere outside a run goes into the log whole, with its message at the end, where run.py takes it from"
function run_driver(main)
    try
        main()
    catch e
        showerror(stderr, e, catch_backtrace())
        println(stderr, "\nFAILED: ", first(sprint(showerror, e), 1000))
        exit(1)
    end
end
