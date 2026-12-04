#
# merge_cycles.jl
#
# The merging of small cycles of the multivector digraph in the Morse set U
# of the periodic orbit (Remark 4.23 of the paper). Run from the top folder
# of the repository with
#
#     KNOT_C=5 julia --project=. -t 8 knot3d/analysis/merge_cycles.jl <run>.jld2 [npts=6] [nw=100]
#
# where <run>.jld2 is a run of the finest strongly accumulating multivector
# field, computed by runs/morse_decomposition.jl with the same sampling npts.
#
# A small cycle is a strongly connected set of multivectors within an arc of
# the orbit of relative length 2/nw, found by cyclic_local_cycles of
# ConleyDynamics. Such a cycle is a combinatorial artifact near the slow
# part of the orbit, where the flow rotates around K: A ring of tetrahedra
# around K whose shared faces are almost parallel to K is crossed only in
# the angular direction. The union of the multivectors of every such cycle
# is passed to create_strong_mvf as a merge set, i.e., the result is the
# multivector field of Theorem 4.22(b) of the paper. This is repeated until
# no small cycle is left. The result is strongly accumulating, and its
# multivectors are connected, since the union of a cycle of connected
# multivectors is connected.
#
# The output is the report <run>_merged.txt, which is also printed, and the
# run <run>_merged.jld2 in the format of lib/runio.jl.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))

"""
    cycles = small_cycles(ec, mvf, ms, cell2ms, tk, P, nw)

Find the small cycles of the multivector digraph in the Morse set of the
periodic orbit.

The Morse sets `ms`, the Morse set `cell2ms` of every cell, and the
tetrahedra `tk` of the test points on the orbit determine the Morse set of
the orbit, see `orbit_morse_set`. The multivectors in it are assigned their
positions on the oriented orbit polygon `P` by `knot_param`, and
`cyclic_local_cycles` finds the strongly connected sets of multivectors
within windows of relative length `2/nw`. The function returns every cycle
as the sorted union of the cells of its multivectors.
"""
function small_cycles(ec, mvf, ms, cell2ms, tk, P, nw)
    kU = orbit_morse_set(cell2ms, length(ms), tk)
    allmvf = mvf_with_singletons(ec, mvf)
    dg, cell2mv, _ = mvf_digraph(ec, allmvf)
    C = sort(unique(cell2mv[ms[kU]]))
    par, _ = knot_param(ec, allmvf, C, P)
    cycles = cyclic_local_cycles(dg, C, par; width=2 / nw, nwindows=nw)
    return [sort(reduce(vcat, allmvf[cyc])) for cyc in cycles]
end

"""
    merge_cycles_run(args)

Merge the small cycles of a run with the command line arguments `args`,
see the header of this file.
"""
function merge_cycles_run(args)
    #
    # Merge the small cycles of a run
    #

    runfile = args[1]
    opts = script_options(args[2:end])
    npts = parse(Int, get(opts, "npts", "6"))
    nw = parse(Int, get(opts, "nw", "100"))
    fout = replace(runfile, ".jld2" => "_merged")
    report = open(fout * ".txt", "w")
    function out(s)
        print(stdout, s)
        print(report, s)
        flush(report)
        flush(stdout)
    end

    # Load the run, and compute the transitions with its sampling

    d = load_run(runfile; io=report)
    ec = d.ec
    if npts != d.npts
        error("npts=$npts differs from the sampling $(d.npts) of the run")
    end
    fwd = spatial_transitions(ec, knot_vf64; npts=npts)
    bwd = spatial_transitions(ec, z -> -knot_vf64(z); npts=npts)
    P, _ = orbit_polygon(4000)
    tk = locate_points(ec, knot_test_points())
    ntets(S) = count(c -> ec.dimensions[c] == 3, S)

    # Merge the small cycles until none is left

    extra = copy(d.extra)
    mvf, ms, cell2ms = d.mvf, d.ms, d.cell2ms
    dual = d.dual
    for round in 1:20
        cyc = small_cycles(ec, mvf, ms, cell2ms, tk, P, nw)
        out(@sprintf("round %d: %d small cycles in M_K%s\n", round, length(cyc),
                     isempty(cyc) ? "" : ", tets " * string(ntets.(cyc))))
        isempty(cyc) && break
        append!(extra, cyc)
        mvf, dual = create_strong_mvf(ec, fwd, bwd; merge=extra)
        ms = morse_sets(ec, mvf)
        cell2ms = zeros(Int, ec.ncells)
        for (k, m) in enumerate(ms), c in m
            cell2ms[c] = k
        end
    end

    # Verify the result, and report its Morse sets

    ok, rep = mvf_is_strongly_accumulating(ec, mvf, dual, fwd, bwd; merge=extra, details=true)
    ci = [conley_index(ec, m) for m in ms]
    eqs, idx = knot_equilibria()
    teq = locate_points(ec, eqs)
    out(@sprintf("result: %d multivectors (before %d), strongly accumulating: %s, \
                 disconnected multivectors: %d, %d Morse sets\n",
                 length(mvf), length(d.mvf), ok, length(rep["disconnected"]), length(ms)))
    for (k, m) in enumerate(ms)
        eqin = [i for i in eachindex(eqs) if (teq[i] > 0) && (cell2ms[teq[i]] == k)]
        out(@sprintf("  M%-3d tets=%-7d CI=%-14s eqs=%s knot pts %d/400\n", k, ntets(m),
                     string(ci[k]), string(eqin), count(t -> (t > 0) && (cell2ms[t] == k), tk)))
    end
    close(report)

    # Save the merged run

    save_run(fout * ".jld2"; points=d.points, tets=d.tets, ec=ec, mvf=mvf, cell2ms=cell2ms,
             ci=ci, eqs=eqs, idx=idx, tetattr=d.tetattr, npts=npts, strong=true,
             args=d.args * " (merged)", merge=extra)
end

merge_cycles_run(ARGS)
