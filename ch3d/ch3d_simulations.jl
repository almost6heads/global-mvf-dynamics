#
# ch3d_simulations.jl
#
# All computations for the Cahn-Hilliard example cited in Section 2.1 of
# the paper. Run from the top folder of the repository with
#
#     julia --project=. -t 4 ch3d/ch3d_simulations.jl [task ...]
#
# where the optional tasks are (default: all of them, in this order)
#
#   equilibria  The 15 equilibria for λ = 36, μ = 0.1, b = 0.9, their
#               pairwise distances (the "distance of about 0.3"), and the
#               attracting box.
#               Output: results/equilibria.txt
#   scan        Number and Morse indices of the equilibria for
#               λ = 20, 20.5, ..., 46 (primary bifurcations, the change
#               between λ = 28.5 and 29, the choice λ = 36).
#               Output: results/scan.txt
#   uniform1    Uniform mesh, maxvol 1e-3 (18,864 tetrahedra, 11 Morse
#               sets, two clusters of three equilibria).
#               Output: results/run_uniform_1e-3.{txt,jld2}
#   uniform2    Uniform mesh, maxvol 2e-4 (95,203 tetrahedra; the
#               equilibrium on the α3-axis and one neighbor lie in a
#               regular multivector with trivial Conley index).
#               Output: results/run_uniform_2e-4.{txt,jld2}
#   pole        Mesh refined near the poles, maxvol 3e-4 and polevol
#               2e-5 (158,699 tetrahedra, 15 Morse sets, each with exactly
#               one equilibrium and the correct Conley index; Figure 1).
#               Output: results/run_pole_3e-4_2e-5.{txt,jld2}
#
# Memory: The pole run peaks at about 3.4 GB, the others need less. Use
# at most 4 threads. Running all tasks takes about one minute.
#

include(joinpath(@__DIR__, "ch3d_morse.jl"))

const RESULTS = joinpath(@__DIR__, "results")
const PAPER_PARAMS = CHParams(lambda=36.0, mu=0.1, a=1.0, b=0.9)

"""
    task_equilibria()

Compute the equilibria for the parameters of the paper, their pairwise
distances, and the attracting box, and write them to
`results/equilibria.txt`.
"""
function task_equilibria()
    p = PAPER_PARAMS
    io = IOBuffer()
    k = ch_kappas(p)
    @printf(io, "Parameters: lambda=%g mu=%g a=%g b=%g\n", p.lambda, p.mu,
            p.a, p.b)
    @printf(io, "kappa = (%.4f, %.4f, %.4f), f'(mu) = %.4f\n", k...,
            1 - 3 * p.mu^2)
    eqs = ch3d_equilibria(p)
    @printf(io, "Number of equilibria: %d (Morse indices 0-3: %s)\n",
            length(eqs), join([count(e -> e.index == i, eqs) for i in 0:3], " "))
    print_equilibria(io, eqs, p)
    d = sort([norm(eqs[i].x - eqs[j].x) for i in eachindex(eqs)
              for j in i+1:length(eqs)])
    @printf(io, "Smallest pairwise distances: %s\n",
            join([@sprintf("%.4f", x) for x in d[1:6]], ", "))
    R = ch3d_box(p)
    @printf(io, "Attracting box half sides: (%.4f, %.4f, %.4f)\n", R...)
    @printf(io, "Max. outward normal component on box faces: %.4e\n",
            check_box_inflow(p, R))
    s = String(take!(io))
    print(s)
    write(joinpath(RESULTS, "equilibria.txt"), s)
end

"""
    task_scan(; lambdas=20.0:0.5:46.0)

Compute the number and the Morse indices of the equilibria for the values
`lambdas` of λ, and write them to `results/scan.txt`.
"""
function task_scan(; lambdas=20.0:0.5:46.0)
    p0 = PAPER_PARAMS
    io = IOBuffer()
    k = ch_kappas(p0)
    fp = 1 - 3 * p0.mu^2
    @printf(io, "b = %g, mu = %g, kappa = (%.3f, %.3f, %.3f)\n", p0.b,
            p0.mu, k...)
    @printf(io, "Primary bifurcations at lambda = kappa_k / f'(mu) = %.3f, %.3f, %.3f\n",
            (k ./ fp)...)
    @printf(io, "%7s %4s  %-12s %8s %8s %8s\n", "lambda", "#eq",
            "indices 0-3", "mindist", "minRe", "stiff")
    for lam in lambdas
        p = CHParams(lambda=lam, mu=p0.mu, a=p0.a, b=p0.b)
        eqs = ch3d_equilibria(p)
        n = length(eqs)
        dmin = minimum(norm(eqs[i].x - eqs[j].x) for i in 1:n for j in i+1:n)
        hyp = minimum(minimum(abs.(real.(e.eigs))) for e in eqs)
        stiff = maximum(maximum(abs.(e.eigs)) / minimum(abs.(e.eigs))
                        for e in eqs)
        @printf(io, "%7.2f %4d  %-12s %8.4f %8.3f %8.1f\n", lam, n,
                join([count(e -> e.index == i, eqs) for i in 0:3], " "),
                dmin, hyp, stiff)
    end
    println(io, "mindist: smallest distance between two equilibria; " *
            "minRe: smallest |Re| of all eigenvalues; stiff: largest ratio " *
            "of eigenvalue moduli at one equilibrium")
    s = String(take!(io))
    print(s)
    write(joinpath(RESULTS, "scan.txt"), s)
end

"""
    task_run(name; maxvol, polevol=0.0)

Compute the Morse decomposition on a mesh with the maximal volume `maxvol`
(and `polevol` near the poles, if positive), and write the report
`results/<name>.txt` and the run `results/<name>.jld2`.
"""
function task_run(name; maxvol, polevol=0.0)
    rep = ch3d_morse_decomposition(PAPER_PARAMS; maxvol=maxvol,
                                   polevol=polevol,
                                   savefile=joinpath(RESULTS, name * ".jld2"))
    write(joinpath(RESULTS, name * ".txt"), rep)
    GC.gc()
end

const TASKS = Dict(
    "equilibria" => task_equilibria,
    "scan"       => task_scan,
    "uniform1"   => () -> task_run("run_uniform_1e-3"; maxvol=1e-3),
    "uniform2"   => () -> task_run("run_uniform_2e-4"; maxvol=2e-4),
    "pole"       => () -> task_run("run_pole_3e-4_2e-5"; maxvol=3e-4,
                                   polevol=2e-5))
const ORDER = ["equilibria", "scan", "uniform1", "uniform2", "pole"]

if abspath(PROGRAM_FILE) == @__FILE__
    mkpath(RESULTS)
    tasks = isempty(ARGS) ? ORDER : ARGS
    for t in tasks
        haskey(TASKS, t) || error("Unknown task $t, use one of $ORDER")
        println("\n===== ", t, " =====")
        TASKS[t]()
    end
end
