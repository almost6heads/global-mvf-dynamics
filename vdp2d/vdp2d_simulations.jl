#
# vdp2d_simulations.jl
#
# All computations for the van der Pol example cited in Section 2.2 of the
# paper. Run from the top folder of the repository with
#
#     julia --project=. -t 4 vdp2d/vdp2d_simulations.jl [group | task ...]
#
# The paper uses the finest strongly accumulating multivector field
# (create_strong_mvf). Without arguments, the script runs the task group
# "paper", i.e., the tasks
#
#   orbit, control_strong, nodams_strong, final_strong, refined_strong,
#   final_strong_nt
#
# which produce every number of Section 2.2 (about 19 minutes with 4
# threads, peak memory 4.2 GB). The group "accumulating" runs the same
# computations with the accumulating multivector field (create_planar_mvf)
# for comparison, i.e., the tasks control, nodams, final, and refined
# (about 16 minutes). A group name has to be the only argument. Otherwise,
# the arguments are the names of single tasks. The tasks are
#
#   orbit     The equilibrium and its eigenvalues, the limit cycle (period,
#             crossing of the positive x-axis), the angle arctan(-mu/2) at
#             which the periodic orbits of f_alpha shrink to the origin, and
#             the periodic orbits Gamma_alpha of the rotated vector fields on
#             the ray {y = 0, x > 0} for a range of angles.
#             Output: results/orbit.txt
#
# Accumulating multivector field (group "accumulating"):
#
#   control   X without firewalls and dams (14,233 triangles): a single
#             multivector.
#             Output: results/control.{txt,jld2}
#   nodams    The four firewalls without dams (187,321 triangles): five
#             Morse sets, three of them with trivial Conley index.
#             Output: results/nodams.{txt,jld2}
#   final     Firewalls and dams (244,351 triangles): two Morse sets, the
#             hypotheses (L), (C1)-(C4), (D) of Theorem 5.10,
#             and a plain text export of the discretization.
#             Output: results/final.{txt,jld2}, results/export_final/
#   refined   The final configuration with spacing and edge lengths halved
#             (584,464 triangles): the same two Morse sets.
#             Output: results/refined.txt
#
# Finest strongly accumulating multivector field (group "paper", used in
# the paper, together with the task orbit):
#
#   control_strong, nodams_strong, final_strong, refined_strong
#             The same computations as above with create_strong_mvf.
#             The figures of the paper (Figures 2 and 3) are made
#             from control_strong, nodams_strong, and final_strong.
#             Output: results/<task>.{txt,jld2} (refined_strong: only .txt,
#             final_strong also results/export_final_strong/)
#   final_strong_nt
#             The robustness run: final_strong with the stricter edge test
#             planar_nontransverse_edges in both directions. It also
#             computes the field with the standard edge test on the same
#             triangulation and compares the two fields directly.
#             Output: results/final_strong_nt.txt
#
# The refined runs need about 4.2 GB of memory.
#

include(joinpath(@__DIR__, "vdp2d_morse.jl"))

const RESULTS = joinpath(@__DIR__, "results")

# The angles alpha of the four firewalls: two exit firewalls around the
# equilibrium, and an exit and an entrance firewall around the limit cycle
const FIREWALLS = (ein=[-0.46, -0.4], enest=[-0.02, 0.02])

"""
    with_report(f, name)

Run `f(out)` and write everything passed to the function `out` to the
report `results/<name>.txt`, and to the standard output.

The report starts with a header line and ends with the total time.
"""
function with_report(f, name)
    mkpath(RESULTS)
    open(joinpath(RESULTS, name * ".txt"), "w") do io
        function out(x)
            print(x)
            print(io, x)
            flush(stdout)
            flush(io)
        end
        out(@sprintf("# vdp2d_simulations.jl, task %s, %s, Julia %s, %d threads\n", name,
                     Libc.strftime("%Y-%m-%d %H:%M", time()), VERSION, Threads.nthreads()))
        t = @elapsed f(out)
        out(@sprintf("total time: %.0f s\n", t))
    end
end

"""
    vdp2d_save(file, cfg, blk, an)

Save a run for the figures as a JLD2 file with plain arrays only.

The file contains the triangulation (the vertex coordinates `P`, `2 x n`,
and the triangles `T`, `3 x m`), for every triangle its multivector, its
Morse set, and its subcollection for `p = 4`, the boundary of `X`, the
firewalls and the dams as polygons (`2 x k` matrices, concatenated, with
offsets), and the configuration as a string. See `vdp2d_load` in
`vdp2d_figures.jl`.
"""
function vdp2d_save(file, cfg, blk, an)
    pm(Q) = isempty(Q) ? zeros(2, 0) : reduce(hcat, [collect(Float64, q) for q in Q])
    function flat(list)
        xy = isempty(list) ? zeros(2, 0) : reduce(hcat, [pm(Q) for Q in list])
        return xy, Int32.(cumsum([0; [length(Q) for Q in list]]))
    end
    pxy, poff = flat([P for (P, _, _) in blk.polys])
    dxy, doff = flat([D for (D, _, _) in blk.dams])
    jldsave(file, true; format=1, cfg=string(cfg), P=blk.m.P, T=Int32.(blk.m.T),
            boundary=pm(blk.B), polys=pxy, polys_offsets=poff, dams=dxy, dams_offsets=doff,
            seed=collect(Float64, blk.seed), tri2mv=Int32.(an.tri2mv), eqmv=an.eqmv,
            trims=Int16.(an.trims),
            conley=reduce(vcat, [permutedims(collect(Int, c)) for c in an.conley]),
            kEq=an.kEq, kU=an.kU, Ctri4=Int8.(an.Ctri4),
            julia=string(VERSION), conleydynamics=string(pkgversion(ConleyDynamics)))
end

"""
    task_orbit()

Compute the equilibrium and its eigenvalues, the limit cycle, and the
periodic orbits of the rotated vector fields on the ray `{y = 0, x > 0}`,
and write them to `results/orbit.txt`.
"""
function task_orbit()
    with_report("orbit") do out

        # The equilibrium and the limit cycle

        mu = VDP2D_DEFAULTS.mu
        vf(z) = vdp_vf(z, mu)
        ev = eigvals(vdp_jac(vf, zeros(2)))
        out(@sprintf("mu = %g; equilibrium (0, 0), eigenvalues %s; rotation rate / expansion \
                     rate = %.4f\n",
                     mu, string(round.(ev, digits=6)), abs(imag(ev[1])) / real(ev[1])))
        Z, T = vdp_cycle(mu)
        xc = maximum(z[1] for z in Z if abs(z[2]) < 0.02)
        out(@sprintf("limit cycle: period %.4f, crosses the positive x-axis near x = %.3f, \
                     clockwise\n", T, xc))
        out(@sprintf("the trace of the linearization of f_alpha at the origin vanishes at \
                     alpha = arctan(-mu/2) = %.4f\n", atan(-mu / 2)))

        # The periodic orbits of the rotated vector fields

        out("periodic orbits of f_alpha on the ray {y = 0, x > 0} (spacing 0.01):\n")
        for a in (-0.46, -0.45, -0.4, -0.3, -0.2, -0.1, -0.05, -0.02, 0.02, 0.05, 0.1, 0.2)
            cs = rotated_orbits(vf, a, zeros(2), [1.0, 0.0]; smin=0.02, smax=4.0, n=120,
                                ds=0.0025, maxlen=200.0, inside=x -> norm(x) < 50)
            for c in cs
                P = cycle_polygon(c.pts, 0.01)
                out(@sprintf("  alpha %+.2f: x = %.5f, %s, encloses the limit cycle: %s, \
                             distance to it %.4f\n", a, c.s, polygon_side(P, vf),
                             all(z -> point_in_poly(z, P), Z),
                             minimum(norm(p - z) for p in P for z in Z)))
            end
        end
    end
end

"""
    run_case(name, cfg; proof=false, exportdata=false, save=true)

Compute the triangulation and the Morse decomposition for the configuration
`cfg`, and write the report `results/<name>.txt`.

If `proof=true`, the hypotheses of Theorem 5.10 are checked as well. If
`save=true`, the run is saved as `results/<name>.jld2` for the figures, and
if `exportdata=true`, the discretization is exported to the folder
`results/export_<name>`.
"""
function run_case(name, cfg; proof=false, exportdata=false, save=true)
    with_report(name) do out
        out("configuration: " * string(cfg) * "\n")
        blk = vdp2d_block(cfg; out=out)
        an = vdp2d_analyze(blk, cfg; out=out, proof=proof)
        save && vdp2d_save(joinpath(RESULTS, name * ".jld2"), cfg, blk, an)
        exportdata && vdp2d_export(joinpath(RESULTS, "export_" * name), blk, an, cfg)
    end
end

# The final configuration, with firewalls and dams, and its refinement
const FINAL = (; FIREWALLS..., dams=true)
const REFINED = (; FINAL..., h=0.01, efine=0.005, emax=0.05)

const TASKS = Dict(
    "orbit" => task_orbit,
    "control" => () -> run_case("control", vdp2d_config()),
    "nodams" => () -> run_case("nodams", vdp2d_config(; FIREWALLS...)),
    "final" => () -> run_case("final", vdp2d_config(; FINAL...); proof=true, exportdata=true),
    "refined" => () -> run_case("refined", vdp2d_config(; REFINED...); save=false),
    "control_strong" => () -> run_case("control_strong", vdp2d_config(; strong=true)),
    "nodams_strong" => () -> run_case("nodams_strong",
                                      vdp2d_config(; FIREWALLS..., strong=true)),
    "final_strong" => () -> run_case("final_strong", vdp2d_config(; FINAL..., strong=true);
                                     proof=true, exportdata=true),
    "refined_strong" => () -> run_case("refined_strong",
                                       vdp2d_config(; REFINED..., strong=true); save=false),
    "final_strong_nt" => () -> run_case("final_strong_nt",
                                        vdp2d_config(; FINAL..., strong=true,
                                                     nontransverse=true);
                                        proof=true, save=false),
)

const GROUPS = Dict(
    "paper" => ["orbit", "control_strong", "nodams_strong", "final_strong", "refined_strong",
                "final_strong_nt"],
    "accumulating" => ["control", "nodams", "final", "refined"])

if isempty(ARGS)
    tasks = GROUPS["paper"]
elseif (length(ARGS) == 1) && haskey(GROUPS, ARGS[1])
    tasks = GROUPS[ARGS[1]]
else
    tasks = ARGS
end
for t in tasks
    haskey(TASKS, t) || error("unknown task $t")
    println("=== task ", t)
    TASKS[t]()
end
