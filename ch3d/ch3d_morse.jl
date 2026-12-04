#
# ch3d_morse.jl
#
# The complete pipeline for one run of the Cahn-Hilliard example in
# Section 2.1 of the paper:
#
#   1. the equilibria and the attracting box,
#   2. a TetGen mesh of the box (uniform or refined near the poles),
#   3. the flow-induced multivector field via create_spatial_mvf
#      (over-approximated dynamical transitions by sampling, followed by
#      the merging of locally closed hulls, Theorem 4.4),
#   4. the Morse sets via morse_sets and their Conley indices via
#      conley_index (over GF(2)),
#   5. the matching of Morse sets and equilibria, and for every equilibrium
#      outside all Morse sets the multivector containing it, together
#      with its Conley index (this is the explanation of the 95k run in
#      the paper),
#   6. the mesh and the Morse sets are saved for ch3d_figures.jl.
#

using ConleyDynamics
using LinearAlgebra
using Printf
using JLD2

include(joinpath(@__DIR__, "ch3d_model.jl"))
include(joinpath(@__DIR__, "ch3d_mesh.jl"))

"""
    cell_to_tetcol(lc, tets)

Dictionary which maps the cell index of every tetrahedron in `lc` to the
corresponding column of `tets`.
"""
function cell_to_tetcol(lc, tets::Matrix{Int})
    col = Dict(Tuple(sort(tets[:, k])) => k for k in 1:size(tets, 2))
    return Dict(c => col[Tuple(sort(lefschetz_skeleton(lc, [c], 0)))]
                for c in 1:lc.ncells if lc.dimensions[c] == 3)
end

"""
    ch3d_morse_decomposition(p; maxvol, polevol=0.0, savefile=nothing)

Run the pipeline described at the top of this file for the parameters
`p`. The mesh uses the maximal tetrahedron volume `maxvol`, and if
`polevol > 0` the volume `polevol` near the two equilibria on the
α3-axis (see `pole_sizefun`). Returns a report string, which is also
printed, and saves the results to `savefile` if one is given.
"""
function ch3d_morse_decomposition(p::CHParams; maxvol::Float64,
                                  polevol::Float64=0.0, savefile=nothing)
    #
    # The Morse decomposition for one mesh
    #

    io = IOBuffer()
    function out(args...)
        print(io, args...)
        print(args...)
    end
    outf(fmt, args...) = out(Printf.format(Printf.Format(fmt), args...))
    ttotal = time()

    outf("Cahn-Hilliard Galerkin system: lambda=%g mu=%g a=%g b=%g\n",
         p.lambda, p.mu, p.a, p.b)
    outf("ConleyDynamics %s, %d threads\n",
         string(pkgversion(ConleyDynamics)), Threads.nthreads())

    # 1. Equilibria and attracting box

    eqs = ch3d_equilibria(p)
    out("Number of equilibria: ", length(eqs), "\n")
    eqbuf = IOBuffer()
    print_equilibria(eqbuf, eqs, p)
    out(String(take!(eqbuf)))
    R = ch3d_box(p)
    outf("Box half sides: (%.4f, %.4f, %.4f)\n", R...)
    outf("Max. outward normal component on box faces: %.4e\n",
         check_box_inflow(p, R))

    # 2. Mesh

    t0 = time()
    sizefun = polevol > 0 ? pole_sizefun(maxvol, polevol) : nothing
    points, tets = box_tetmesh(R; maxvol=maxvol, sizefun=sizefun)
    lc, coords = tetmesh_to_complex(points, tets)
    if polevol > 0
        outf("Mesh: maxvol %g, polevol %g in |a1|<0.45, |a2|<0.45, |a3|>0.35\n",
             maxvol, polevol)
    else
        outf("Mesh: uniform, maxvol %g\n", maxvol)
    end
    outf("Mesh: %d vertices, %d tetrahedra, %d cells (%.1fs)\n",
         size(points, 2), size(tets, 2), lc.ncells, time() - t0)
    vf(z) = ch3d_vf(z, p)
    outf("Max. normalized outward component on mesh boundary: %.4f\n",
         check_mesh_inflow(points, tets, vf))

    # 3. Flow-induced multivector field

    t0 = time()
    mvf = create_spatial_mvf(lc, coords, vf)
    outf("Multivector field: %d multivectors (%.1fs)\n", length(mvf),
         time() - t0)

    # 4. Morse sets and Conley indices

    t0 = time()
    ms = morse_sets(lc, mvf)
    outf("Morse sets: %d (%.1fs)\n", length(ms), time() - t0)
    t0 = time()
    ci = [conley_index(lc, M) for M in ms]
    outf("Conley indices of the Morse sets (%.1fs)\n", time() - t0)

    # 5. Matching of equilibria with tetrahedra, Morse sets, multivectors

    t0 = time()
    tetcells = [c for c in 1:lc.ncells if lc.dimensions[c] == 3]
    tcol = cell_to_tetcol(lc, tets)
    eqcell = map(eqs) do e
        k = findfirst(c -> tet_contains(points, tets[:, tcol[c]], e.x), tetcells)
        tetcells[k]
    end
    cell2ms = Dict(c => k for (k, M) in enumerate(ms) for c in M)
    cell2mv = Dict(c => k for (k, V) in enumerate(mvf) for c in V)
    insets = [[e for e in eachindex(eqs) if get(cell2ms, eqcell[e], 0) == k]
              for k in eachindex(ms)]
    outf("Matching of equilibria (%.1fs)\n", time() - t0)

    # The number of multivectors in a Morse set: create_spatial_mvf lists
    # only multivectors with more than one cell, and the remaining cells
    # are singletons
    nmv(M) = length(unique(get(cell2mv, c, 0) for c in M if haskey(cell2mv, c))) +
             count(c -> !haskey(cell2mv, c), M)
    outf("%4s %7s %8s %4s  %26s %7s  %-14s %s\n", "#", "tets", "cells", "mvs",
         "centroid", "diam", "Conley index", "equilibria (Morse index)")
    for (k, M) in enumerate(ms)
        verts = lefschetz_skeleton(lc, M, 0)
        V = points[:, verts]
        ctr = vec(sum(V; dims=2)) ./ size(V, 2)
        diam = maximum(norm(V[:, i] - V[:, j]) for i in 1:size(V, 2)
                       for j in i:size(V, 2))
        ins = insets[k]
        outf("%4d %7d %8d %4d  (%7.4f,%7.4f,%7.4f) %7.4f  %-14s %s\n", k,
             count(c -> lc.dimensions[c] == 3, M), length(M), nmv(M), ctr..., diam,
             string(ci[k]),
             join(["$e ($(eqs[e].index))" for e in ins], ", "))
    end
    missing_eqs = [e for e in eachindex(eqs) if !haskey(cell2ms, eqcell[e])]
    multi = [k for k in eachindex(ms) if length(insets[k]) > 1]
    empty = [k for k in eachindex(ms) if isempty(insets[k])]
    hyp(e) = [i == eqs[e].index ? 1 : 0 for i in 0:3]
    correct = [k for k in eachindex(ms)
               if length(insets[k]) == 1 && ci[k] == hyp(insets[k][1])]
    out("Equilibria not contained in any Morse set: ", missing_eqs, "\n")
    out("Morse sets with more than one equilibrium: ", multi, "\n")
    out("Morse sets without equilibrium: ", empty, "\n")
    outf("Morse sets which consist of a single multivector: %d of %d\n",
         count(M -> nmv(M) == 1, ms), length(ms))
    outf("Morse sets with exactly one equilibrium and the Conley index of a\n" *
         "hyperbolic equilibrium of the same Morse index: %d of %d\n",
         length(correct), length(ms))
    for e in missing_eqs
        k = cell2mv[eqcell[e]]
        W = mvf[k]
        others = [f for f in eachindex(eqs) if f != e && eqcell[f] in W]
        outf("  Equilibrium %d (index %d) lies in multivector %d with %d cells " *
             "(%d tetrahedra), Conley index %s, other equilibria %s\n", e,
             eqs[e].index, k, length(W), count(c -> lc.dimensions[c] == 3, W),
             string(conley_index(lc, W)), string(others))
    end
    outf("Total time: %.1fs\n", time() - ttotal)

    # 6. Save the results for the figures

    if savefile !== nothing
        # Plain arrays only (see ch3d_load in ch3d_figures.jl): the Morse set
        # of every tetrahedron (0: none) instead of the cells of the Morse sets
        tetms = zeros(Int16, size(tets, 2))
        for (k, M) in enumerate(ms), c in M
            lc.dimensions[c] == 3 && (tetms[tcol[c]] = k)
        end
        jldsave(savefile, true; format=1, lambda=p.lambda, mu=p.mu, a=p.a, b=p.b,
                maxvol=maxvol, polevol=polevol, R=collect(Float64, R),
                eqx=reduce(hcat, [collect(Float64, e.x) for e in eqs]),
                eqindex=[e.index for e in eqs], points=points, tets=Int32.(tets),
                tetms=tetms, conley=reduce(vcat, [permutedims(collect(Int, c)) for c in ci]),
                julia=string(VERSION), conleydynamics=string(pkgversion(ConleyDynamics)))
        out("Saved results to ", relpath(savefile, joinpath(@__DIR__, "..")), "\n")
    end
    return String(take!(io))
end
