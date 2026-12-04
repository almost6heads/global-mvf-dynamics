#
# knot3d_simulations.jl
#
# All computations for the knot example of Section 2.3 of the paper ("A
# knotted periodic orbit"): the trefoil and the (2,1) variant. Run from the
# top folder of the repository with
#
#     julia --project=. -t 8 knot3d/knot3d_simulations.jl [group | task ...]
#
# The paper uses the finest strongly accumulating multivector field
# (create_strong_mvf) with npts = 6 sample points on every edge and in every
# direction of a face, followed by the merging of small cycles of the
# multivector digraph in the Morse set of the periodic orbit
# (analysis/merge_cycles.jl). Without arguments, the script runs the task
# group "paper", i.e., the tasks
#
#   trefoil     The run of the trefoil (mesh with the level sets |F| = 0.85
#               and |F| = 1.5, multivector field, Morse sets, Conley
#               indices), followed by the merging. About 13 minutes.
#               Output: results/trefoil.{txt,jld2},
#               results/trefoil_merged.{txt,jld2}
#   variant     The same for the variant beta = -0.6, R = 0.8, L = 1,
#               C = 10, with isolating blocks at the equilibria (no cycle
#               is merged there). About 6 minutes.
#               Output: results/variant.{txt,jld2},
#               results/variant_merged.{txt,jld2}
#   periodic    The hypotheses (L), (C1)-(C4), and (D) for the Morse set of
#               the periodic orbit, for both merged runs (for the trefoil
#               with the orbit polygon of equal arc length).
#               Output: results/{trefoil,variant}_merged_periodic.txt
#   numbers     The equilibria, eigenvalues, inflow on the cube, and the
#               length and period of the orbit, for both models.
#               Output: results/{trefoil,variant}_numbers.txt
#   maxF        The maximum of |F| on the closure of the Morse set of the
#               orbit, for both merged runs.
#               Output: results/{trefoil,variant}_maxF.txt
#   connection  The connection matrix of the variant.
#               Output: results/variant_connection.txt
#
# The task group "comparison" (give the group name as the only argument)
# runs the computations behind the comparisons in Section 2.3. They need the
# task trefoil first, and their output is written to results/comparison:
#
#   unmerged         The hypotheses for the trefoil before the merging:
#                    (C4) fails for every p because of one small cycle.
#                    Output: trefoil_unmerged_periodic.txt
#   trefoil_np10     The trefoil with npts = 10 and the same check: The
#                    cycle is not removed by a finer sampling.
#                    Output: trefoil_np10.txt, trefoil_np10_periodic.txt
#   trefoil_acc      The accumulating multivector field (create_spatial_mvf,
#                    default sampling) on the trefoil mesh and the same
#                    check: The cycle also occurs there.
#                    Output: trefoil_acc.txt, trefoil_acc_periodic.txt
#   trefoil_noshell  The trefoil without the level set |F| = 0.85: The
#                    origin joins the cluster of the equilibria of index one.
#                    Output: trefoil_noshell.txt
#   variant_meshes   The variant on four other meshes, Morse decompositions
#                    only: the maximal volumes 0.03 and 0.014 instead of
#                    0.02, the level set |F| = 2 instead of 1.5, and the tube
#                    |F| = 0.25 instead of 0.3.
#                    Output: variant_vol0.03.txt, variant_vol0.014.txt,
#                    variant_shell2.txt, variant_eps0.25.txt
#
# The model parameters are constants which are read from environment
# variables when the code is loaded (see model/knot_model.jl). Therefore
# every task runs the scripts in runs/ and analysis/ in a separate Julia
# process with the environment of the respective model, and prints its
# command. See README.md for the output files.
#

const ROOT = normpath(joinpath(@__DIR__, ".."))
const KNOT = @__DIR__
const RESULTS = joinpath(KNOT, "results")
const COMPARISON = joinpath(RESULTS, "comparison")

# The environments of the two models
const TREFOIL_ENV = Dict("KNOT_C" => "5")
const VARIANT_ENV = Dict("KNOT_PQ" => "2,1", "KNOT_BETA" => "-0.6", "KNOT_R" => "0.8",
                         "KNOT_L" => "1", "KNOT_C" => "10")

# The meshes of the two models, as arguments of runs/morse_decomposition.jl
const TREFOIL_MESH = ["shells=0.85:0.05,1.5:0.08"]
const VARIANT_BLOCKS = ["blocks=0.02:0.1,0.04:0.1,0.04:0.1", "blockvol=3e-7"]
const VARIANT_MESH = ["eps=0.3"; "shells=1.5:0.08"; VARIANT_BLOCKS]

# The number of sample points of the transitions in the paper
const NPTS = 6

# The runs used in the paper, after the merging of small cycles
const TREFOIL_RUN = joinpath(RESULTS, "trefoil_merged.jld2")
const VARIANT_RUN = joinpath(RESULTS, "variant_merged.jld2")

"""
    knot_run(env, script, args; output=nothing)

Run a script in a new Julia process with the environment of a model.

The path of `script` is relative to the folder `knot3d`, and `args` are its
arguments. The new process uses the environment variables `env`, the project
of the repository, and the same number of threads. Its command is printed,
with the paths relative to the top folder of the repository. If `output` is
given, the standard output of the process is written to this file.
"""
function knot_run(env, script, args; output=nothing)
    cmd = `$(Base.julia_cmd()) --project=$ROOT -t $(Threads.nthreads()) $(joinpath(KNOT, script)) $args`
    cmd = addenv(cmd, env)
    shown = [replace(a, rstrip(ROOT, '/') * "/" => "") for a in args]
    println("\n>>> ", join(["$k=$v" for (k, v) in sort(collect(env))], " "),
            " knot3d/", script, " ", join(shown, " "))

    # Keep this line before the output of the new process in a log file

    flush(stdout)
    t = @elapsed run(output === nothing ? cmd : pipeline(cmd; stdout=output))
    println(">>> done in ", round(t; digits=1), " s")
    flush(stdout)
end

"""
    strong_merged(env, mesh, name)

Compute the run `name` of the finest strongly accumulating multivector
field with `NPTS` sample points on the mesh `mesh`, and merge its small
cycles.
"""
function strong_merged(env, mesh, name)
    knot_run(env, "runs/morse_decomposition.jl", [mesh; "strong=1"; "npts=$NPTS"; "name=$name"])
    knot_run(env, "analysis/merge_cycles.jl", [joinpath(RESULTS, "$name.jld2"), "npts=$NPTS"])
end

"""
    knot_task(task)

Run one of the tasks listed in the header of this file.
"""
function knot_task(task)
    #
    # Run a task
    #

    mkpath(COMPARISON)
    if task == "trefoil"
        strong_merged(TREFOIL_ENV, TREFOIL_MESH, "trefoil")
    elseif task == "variant"
        strong_merged(VARIANT_ENV, VARIANT_MESH, "variant")
    elseif task == "periodic"
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl", [TREFOIL_RUN, "arclength=1"])
        knot_run(VARIANT_ENV, "analysis/periodic_check.jl", [VARIANT_RUN])
    elseif task == "numbers"
        knot_run(TREFOIL_ENV, "analysis/model_numbers.jl", String[];
                 output=joinpath(RESULTS, "trefoil_numbers.txt"))
        knot_run(VARIANT_ENV, "analysis/model_numbers.jl", String[];
                 output=joinpath(RESULTS, "variant_numbers.txt"))
    elseif task == "maxF"
        knot_run(TREFOIL_ENV, "analysis/max_F.jl", [TREFOIL_RUN];
                 output=joinpath(RESULTS, "trefoil_maxF.txt"))
        knot_run(VARIANT_ENV, "analysis/max_F.jl", [VARIANT_RUN];
                 output=joinpath(RESULTS, "variant_maxF.txt"))
    elseif task == "connection"
        knot_run(VARIANT_ENV, "analysis/connection_matrix.jl", [VARIANT_RUN];
                 output=joinpath(RESULTS, "variant_connection.txt"))
    elseif task == "unmerged"
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [joinpath(RESULTS, "trefoil.jld2"), "arclength=1",
                  "out=" * joinpath(COMPARISON, "trefoil_unmerged_periodic.txt")])
    elseif task == "trefoil_np10"
        knot_run(TREFOIL_ENV, "runs/morse_decomposition.jl",
                 [TREFOIL_MESH; "strong=1"; "npts=10"; "name=trefoil_np10"; "subdir=comparison"])
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [joinpath(COMPARISON, "trefoil_np10.jld2"), "arclength=1"])
    elseif task == "trefoil_acc"
        knot_run(TREFOIL_ENV, "runs/morse_decomposition.jl",
                 [TREFOIL_MESH; "name=trefoil_acc"; "subdir=comparison"])
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [joinpath(COMPARISON, "trefoil_acc.jld2"), "arclength=1"])
    elseif task == "trefoil_noshell"
        knot_run(TREFOIL_ENV, "runs/morse_decomposition.jl",
                 ["shells=1.5:0.08", "strong=1", "npts=$NPTS", "name=trefoil_noshell",
                  "subdir=comparison"])
    elseif task == "variant_meshes"
        meshes = [("variant_vol0.03", ["eps=0.3", "shells=1.5:0.08", "vol=0.03"]),
                  ("variant_vol0.014", ["eps=0.3", "shells=1.5:0.08", "vol=0.014"]),
                  ("variant_shell2", ["eps=0.3", "shells=2.0:0.08"]),
                  ("variant_eps0.25", ["eps=0.25", "shells=1.5:0.08"])]
        for (name, mesh) in meshes
            knot_run(VARIANT_ENV, "runs/morse_decomposition.jl",
                     [mesh; VARIANT_BLOCKS; "strong=1"; "npts=$NPTS"; "name=$name";
                      "subdir=comparison"])
        end
    else
        error("unknown task $task")
    end
end

const GROUPS = Dict(
    "paper" => ["trefoil", "variant", "periodic", "numbers", "maxF", "connection"],
    "comparison" => ["unmerged", "trefoil_np10", "trefoil_acc", "trefoil_noshell",
                     "variant_meshes"])

if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        tasks = GROUPS["paper"]
    elseif (length(ARGS) == 1) && haskey(GROUPS, ARGS[1])
        tasks = GROUPS[ARGS[1]]
    else
        tasks = ARGS
    end
    for task in tasks
        knot_task(task)
    end
end
