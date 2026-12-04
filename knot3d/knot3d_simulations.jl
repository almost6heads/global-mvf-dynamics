#
# knot3d_simulations.jl
#
# All computations for the knot example of Section 2.3 of the paper
# ("A knotted periodic orbit"): the trefoil and the (2,1) variant. Run from
# the top folder of the repository with
#
#     julia --project=. -t 8 knot3d/knot3d_simulations.jl [group | task ...]
#
# The paper uses the finest strongly accumulating multivector field
# (create_strong_mvf) with npts = 6 sample points on every edge and in every
# direction of a face, followed by the merging of small cycles of the
# multivector digraph in the orbit Morse set (analysis/merge_cycles.jl,
# which recomputes the finest strongly accumulating field containing the
# toplexes of each such cycle in one multivector). Without arguments, the
# script runs the task group "paper", i.e., the tasks
#
#   trefoil    Stage-1 run for the trefoil (mesh with the level shells
#              |F| = 0.85 and |F| = 1.5, strong multivector field, Morse
#              sets, Conley indices), then the cycle merging. About 13 min.
#   variant    The same for the variant beta = -0.6, R = 0.8, L = 1,
#              C = 10, with isolating blocks at the equilibria (no cycle is
#              merged there). About 6 min.
#   periodic   Hypotheses (L), (C1)-(C4), and (D) for the orbit Morse set,
#              for both merged runs (trefoil with the arc-length polygon).
#   numbers    Equilibria, eigenvalues, cube inflow, orbit length and
#              period, for both models.
#   maxF       max |F| on the closure of the orbit Morse set, for both runs.
#   connection The connection matrix of the variant.
#
# The task group "comparison" (give the group name as the only argument)
# runs the computations behind the comparisons in Section 2.3. They write
# to knot3d/results/comparison, and they need the task trefoil first:
#
#   unmerged         Hypotheses (L), (C1)-(C4), and (D) for the trefoil run
#                    before the merging: (C4) fails for every p because of
#                    one small cycle.
#   trefoil_np10     The trefoil with npts = 10 and the same check: the
#                    cycle is not removed by a finer sampling.
#   trefoil_acc      The accumulating multivector field (create_spatial_mvf,
#                    default sampling) on the trefoil mesh and the same
#                    check: the cycle also occurs there.
#   trefoil_noshell  The trefoil without the level shell |F| = 0.85: the
#                    origin joins the cluster of the equilibria of index one.
#   variant_meshes   The variant on four other meshes (maximal volume 0.03
#                    and 0.014, level set |F| = 2 instead of 1.5, tube
#                    |F| = 0.25 instead of 0.3), Morse decompositions only.
#
# The model parameters are constants that are read from environment
# variables when the code is loaded (see model/knot_model.jl), so every
# task runs the scripts in runs/ and analysis/ in a separate Julia process
# with the environment of the respective model. All output is written to
# knot3d/results, see README.md for the files.
#

const ROOT = normpath(joinpath(@__DIR__, ".."))
const KNOT = @__DIR__
const RESULTS = joinpath(KNOT, "results")
const COMPARISON = joinpath(RESULTS, "comparison")

const TREFOIL_ENV = Dict("KNOT_C" => "5")
const VARIANT_ENV = Dict("KNOT_PQ" => "2,1", "KNOT_BETA" => "-0.6", "KNOT_R" => "0.8",
                         "KNOT_L" => "1", "KNOT_C" => "10")
# mesh arguments of runs/stage1.jl
const TREFOIL_MESH = ["shells=0.85:0.05,1.5:0.08"]
const VARIANT_MESH = ["eps=0.3", "shells=1.5:0.08", "blocks=0.02:0.1,0.04:0.1,0.04:0.1",
                      "blockvol=3e-7"]
const TREFOIL_BASE = joinpath(RESULTS, "stage1_C5.0_eps0.5_nu150_nv16_v0.02_q2.0_sh0.85-1.5")
const VARIANT_BASE = joinpath(RESULTS, "torus21_b-0.6_R0.8_L1.0",
    "stage1_C10.0_eps0.3_nu150_nv16_v0.02_q2.0_blk0.02x0.1_0.04x0.1_0.04x0.1-bv3.0e-7_sh1.5")
# result files: stage 1 (strong field), after merging, accumulating field
strongrun(base, npts) = base * "_np$(npts)_strong.jld2"
mergedrun(base, npts) = base * "_np$(npts)_strong_merged.jld2"
accrun(base) = base * ".jld2"
# the runs used in the paper
const NPTS = 6
const TREFOIL_RUN = mergedrun(TREFOIL_BASE, NPTS)
const VARIANT_RUN = mergedrun(VARIANT_BASE, NPTS)

"""
    knot_run(env, script, args; output=nothing)

Run `script` (relative to knot3d) with the arguments `args` in a new Julia
process with the environment variables `env`, the project of this folder,
and the same number of threads. If `output` is given, the standard output
is written to this file.
"""
function knot_run(env, script, args; output=nothing)
    cmd = `$(Base.julia_cmd()) --project=$ROOT -t $(Threads.nthreads()) $(joinpath(KNOT, script)) $args`
    cmd = addenv(cmd, env)
    # paths relative to the top folder of the repository, as in the commands of the README
    shown = [replace(a, rstrip(ROOT, '/') * "/" => "") for a in args]
    println("\n>>> ", join(["$k=$v" for (k, v) in sort(collect(env))], " "), " knot3d/", script, " ", join(shown, " "))
    flush(stdout)   # keep this line before the output of the new process in a log file
    t = @elapsed run(output === nothing ? cmd : pipeline(cmd; stdout=output))
    println(">>> done in ", round(t; digits=1), " s")
    flush(stdout)
end

"Stage-1 run with the strong multivector field, followed by the merging of small cycles."
function strong_merged(env, mesh, base, npts)
    knot_run(env, "runs/stage1.jl", [mesh; "strong=1"; "npts=$npts"])
    knot_run(env, "analysis/merge_cycles.jl", [strongrun(base, npts), "npts=$npts"])
end

function periodic(trefoil_run, variant_run)
    knot_run(TREFOIL_ENV, "analysis/periodic_check.jl", [trefoil_run, "arclength=1"])
    knot_run(VARIANT_ENV, "analysis/periodic_check.jl", [variant_run])
end

function knot_task(task)
    mkpath(joinpath(RESULTS, "paper"))
    mkpath(COMPARISON)
    if task == "trefoil"
        strong_merged(TREFOIL_ENV, TREFOIL_MESH, TREFOIL_BASE, NPTS)
    elseif task == "variant"
        strong_merged(VARIANT_ENV, VARIANT_MESH, VARIANT_BASE, NPTS)
    elseif task == "periodic"
        periodic(TREFOIL_RUN, VARIANT_RUN)
    elseif task == "numbers"
        knot_run(TREFOIL_ENV, "analysis/paper_numbers.jl", String[];
                 output=joinpath(RESULTS, "paper", "numbers_trefoil.txt"))
        knot_run(VARIANT_ENV, "analysis/paper_numbers.jl", String[];
                 output=joinpath(RESULTS, "paper", "numbers_variant.txt"))
    elseif task == "maxF"
        knot_run(TREFOIL_ENV, "analysis/paper_maxF.jl", [TREFOIL_RUN];
                 output=joinpath(RESULTS, "paper", "maxF_trefoil.txt"))
        knot_run(VARIANT_ENV, "analysis/paper_maxF.jl", [VARIANT_RUN];
                 output=joinpath(RESULTS, "paper", "maxF_variant.txt"))
    elseif task == "connection"
        knot_run(VARIANT_ENV, "analysis/connection_c5.jl", [VARIANT_RUN];
                 output=joinpath(RESULTS, "torus21_b-0.6_R0.8_L1.0", "connection.txt"))
    elseif task == "unmerged"
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [strongrun(TREFOIL_BASE, NPTS), "arclength=1",
                  "out=" * joinpath(COMPARISON, basename(strongrun(TREFOIL_BASE, NPTS))[1:end-5] * "_periodic_arcl.txt")])
    elseif task == "trefoil_np10"
        knot_run(TREFOIL_ENV, "runs/stage1.jl", [TREFOIL_MESH; "strong=1"; "npts=10"; "subdir=comparison"])
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [joinpath(COMPARISON, basename(strongrun(TREFOIL_BASE, 10))), "arclength=1"])
    elseif task == "trefoil_acc"
        knot_run(TREFOIL_ENV, "runs/stage1.jl", [TREFOIL_MESH; "subdir=comparison"])
        knot_run(TREFOIL_ENV, "analysis/periodic_check.jl",
                 [joinpath(COMPARISON, basename(accrun(TREFOIL_BASE))), "arclength=1"])
    elseif task == "trefoil_noshell"
        knot_run(TREFOIL_ENV, "runs/stage1.jl", ["shells=1.5:0.08", "strong=1", "npts=$NPTS", "subdir=comparison"])
    elseif task == "variant_meshes"
        # Morse decompositions only: volume 0.03 and 0.014, level set |F| = 2 instead of 1.5,
        # tube |F| = 0.25 instead of 0.3
        blk = VARIANT_MESH[3:4]
        for mesh in (["eps=0.3", "shells=1.5:0.08", "vol=0.03"], ["eps=0.3", "shells=1.5:0.08", "vol=0.014"],
                     ["eps=0.3", "shells=2.0:0.08"], ["eps=0.25", "shells=1.5:0.08"])
            knot_run(VARIANT_ENV, "runs/stage1.jl", [mesh; blk; "strong=1"; "npts=$NPTS"; "subdir=comparison"])
        end
    else
        error("unknown task $task")
    end
end

const GROUPS = Dict(
    "paper" => ["trefoil", "variant", "periodic", "numbers", "maxF", "connection"],
    "comparison" => ["unmerged", "trefoil_np10", "trefoil_acc", "trefoil_noshell", "variant_meshes"])

if abspath(PROGRAM_FILE) == @__FILE__
    tasks = isempty(ARGS) ? GROUPS["paper"] :
            length(ARGS) == 1 && haskey(GROUPS, ARGS[1]) ? GROUPS[ARGS[1]] : ARGS
    for task in tasks
        knot_task(task)
    end
end
