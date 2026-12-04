#
# periodic_check.jl
#
# The hypotheses (L), (C1)-(C4), and (D) of Theorem 5.10 of the paper for
# the Morse set U of the periodic orbit of a run. Run from the top folder of
# the repository with
#
#     KNOT_C=5 julia --project=. -t 8 knot3d/analysis/periodic_check.jl <run>.jld2 [key=value ...]
#
# for the trefoil, and with the environment of the variant
#
#     KNOT_PQ=2,1 KNOT_BETA=-0.6 KNOT_R=0.8 KNOT_L=1 KNOT_C=10
#
# for the variant. The options are
#
#   ps=3,4,6,8      the numbers p of subcollections which are checked
#   npoly=4000      the number of vertices of the orbit polygon
#   arclength=0     1 if the vertices of the orbit polygon are equally
#                   spaced in arc length, 0 if they are equally spaced in
#                   the parameter of knot_point
#   out=<file>      the report file, by default <run>_periodic.txt
#
# The report is also printed.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))

"""
    periodic_check_run(args)

Check the hypotheses of the periodic-orbit theorem for a run with the
command line arguments `args`, see the header of this file.
"""
function periodic_check_run(args)
    #
    # Check the hypotheses of the periodic-orbit theorem
    #

    runfile = args[1]
    opts = script_options(args[2:end])
    ps = parse.(Int, split(get(opts, "ps", "3,4,6,8"), ","))
    npoly = parse(Int, get(opts, "npoly", "4000"))
    arcl = get(opts, "arclength", "0") == "1"
    fout = get(opts, "out", replace(runfile, ".jld2" => "_periodic.txt"))
    report = open(fout, "w")
    function out(s)
        print(stdout, s)
        print(report, s)
        flush(report)
        flush(stdout)
    end
    t00 = time()
    d = load_run(runfile; io=report)
    ec = d.ec
    print(stdout, "loaded\n")

    # The Morse set U of the periodic orbit

    tk = locate_points(ec, knot_test_points())
    kU = orbit_morse_set(d.cell2ms, length(d.ms), tk)
    U = d.ms[kU]
    out(@sprintf("M_K = M%d: %d cells, %d tets, CI(GF2) %s\n", kU, length(U),
                 count(c -> ec.dimensions[c] == 3, U), string(d.ci[kU])))

    # (L): The Lefschetz homology of U over the rationals, and its mouth

    t0 = time()
    ecQ = tetmesh_to_euclidean(d.points, d.tets; p=0)
    @assert ecQ.labels == ec.labels
    hQ = conley_index(ecQ, U)
    ecQ = nothing
    GC.gc()
    moU = setdiff(lefschetz_closure(ec, U), U)
    out(@sprintf("(L): homology over Q %s, |mo M_K| = %d (%.0f s)\n", string(hQ),
                 length(moU), time() - t0))

    # The multivectors C of U, and the multivector digraph

    t0 = time()
    mvf = mvf_with_singletons(ec, d.mvf)
    dg, cell2mv, mouths = mvf_digraph(ec, mvf)
    C = sort(unique(cell2mv[U]))
    @assert sort(reduce(vcat, mvf[C])) == sort(U)
    ntet = [count(c -> ec.dimensions[c] == 3, mvf[v]) for v in C]
    out(@sprintf("C: %d multivectors, largest %s tets (%.0f s)\n", length(C),
                 string(sort(ntet; rev=true)[1:5]), time() - t0))

    # The positions of the multivectors along the orbit

    P, nforward = orbit_polygon(npoly; arclength=arcl)
    out(@sprintf("orientation: flow along increasing parameter at %d of %d polygon points\n",
                 nforward, npoly))
    t0 = time()
    par, dist = knot_param(ec, mvf, C, P)
    out(@sprintf("parameter: max distance of a barycenter to K %.3f (%.0f s)\n",
                 maximum(dist), time() - t0))

    # The edges of the digraph restricted to C which point backward along
    # the orbit

    pos = Dict(v => k for (k, v) in enumerate(C))
    nE = 0
    nB = 0
    for (k, v) in enumerate(C), w in dg[v]
        haskey(pos, w) || continue
        nE += 1
        dt = mod(par[pos[w]] - par[k] + 0.5, 1.0) - 0.5
        if dt < 0
            nB += 1
        end
    end
    out(@sprintf("G_C: %d edges, %d (%.1f%%) point backward along K\n", nE, nB, 100nB / nE))

    # (C1)-(C4) for the partitions into p arcs

    t0 = time()
    for p in ps
        lab = knot_partition(par, p)
        r = check_cyclic_conditions(ec, mvf, C, lab, p; out=dg, mouths=mouths)
        out(@sprintf("  p = %2d: sizes %s; (C2) %s, (C3) %s, (C4) %s%s\n", p,
                     string(r.sizes), r.C2, r.C3, r.C4,
                     r.C4 ? "" : " (failing start multivectors per C_i: " *
                                 string(r.fails) * ")"))
    end
    out(@sprintf("cyclic checks: %.0f s\n", time() - t0))

    # (D) with the normalized mean direction of the vector field

    t0 = time()
    vD, _ = check_brick_lyapunov(ec, mvf, C, knot_vf64; method=:mean)
    wD, nD = minimum(vD), count(<=(0), vD)
    out(@sprintf("(D): min over C of v.f/|f| = %.4f, failing multivectors %d (%.0f s)\n",
                 wD, nD, time() - t0))
    out(@sprintf("total %.0f s\n", time() - t00))

    # (D) with the optimal direction

    t0 = time()
    best, diam = check_brick_lyapunov(ec, mvf, C, knot_vf64; method=:optimal)
    out(@sprintf("(D) best direction: min over C %.4f, failing %d; largest diameter of \
                 B_V %.3f (%.0f s)\n",
                 minimum(best), count(<=(0), best), maximum(diam), time() - t0))

    # The data for the Lyapunov argument in the paper

    eqs, _ = knot_equilibria()
    Fmax = maximum(sqrt(2knot_V(sum(ec.coords[c]) / 4)) for c in U if ec.dimensions[c] == 3)
    out(@sprintf("(D) Lyapunov argument: |F| at the equilibria %s; M_K tets have \
                 barycenter |F| <= %.3f; orbit length %.2f\n",
                 string(round.([sqrt(2knot_V(e)) for e in eqs]; digits=3)), Fmax,
                 sum(norm(P[mod1(k + 1, npoly)] - P[k]) for k in 1:npoly)))
    close(report)
end

periodic_check_run(ARGS)
