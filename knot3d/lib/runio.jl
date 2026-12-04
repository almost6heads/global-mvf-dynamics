#
# runio.jl
#
# Saving and loading the runs of the knot example as JLD2 files.
#
# A run file contains only plain arrays, so that it does not depend on the
# versions of Julia, TetGen, or ConleyDynamics:
#
#   points          3 x n Float64   vertex coordinates of the mesh
#   tets            4 x m Int32     tetrahedra, as indices into points
#   tetattr         m Int16         TetGen region of every tetrahedron
#   tetmv           m Int32         multivector of every tetrahedron
#   tetms           m Int16         Morse set of every tetrahedron (0: none)
#   ci              k x 4 Int       Conley indices of the Morse sets over GF(2)
#   eqs, idx        3 x e Float64, e Int   equilibria and their Morse indices
#   merge_tets, merge_offsets       the merge sets of create_strong_mvf, as
#                                   lists of tetrahedra (empty if none)
#   npts, strong                    the sampling and the type of the field
#   model, args, julia, conleydynamics, format   metadata
#
# The multivector field itself is not stored. Since every multivector of an
# accumulating multivector field is determined by its tetrahedra together
# with the dynamical transitions, load_run recomputes the field from the
# mesh and the vector field (with the same sampling and merge sets), as well
# as its Morse sets and Conley indices. It then checks that the tetrahedra
# of the recomputed multivectors and Morse sets agree with the stored ones,
# which makes every loaded run a reproducibility check.
#

using JLD2, ConleyDynamics, Printf

const RUN_FORMAT = 1

"""
    points, tets = mesh_arrays(res)

Extract the mesh arrays from the result `res` of `tetgen_mesh`.

The function returns the vertex coordinates as a `3 x n` matrix and the
tetrahedra as a `4 x m` matrix of type `Int32`. Points of the TetGen
result which are not vertices of a tetrahedron are removed.
"""
function mesh_arrays(res)
    used = falses(length(res.points))
    for t in res.tetrahedra
        used[t] .= true
    end
    newindex = cumsum(used)
    points = reduce(hcat, [Vector{Float64}(res.points[k])
                           for k in eachindex(res.points) if used[k]])
    tets = Int32.(reduce(hcat, [newindex[t] for t in res.tetrahedra]))
    return points, tets
end

"""
    tc = tet_cells(ec, tets, nverts)

Find the cell indices of the tetrahedra `tets` in the complex `ec`.

The complex has to be built by `tetmesh_to_euclidean` from the mesh arrays,
or by `tetgen_to_simplicial`. The label of a simplex is the concatenation of
the zero-padded labels of its sorted vertices, see the documentation of
`tetmesh_to_euclidean`, and `nverts` is the number of vertices.
"""
function tet_cells(ec, tets, nverts)
    width = ndigits(nverts)
    vlabel(v) = lpad(string(v), width, '0')
    if ec.labels[1] != vlabel(1)
        error("tet_cells: unexpected vertex labels in the complex")
    end
    return [ec.indices[join(vlabel.(sort(Int.(tets[:, k]))))] for k in axes(tets, 2)]
end

"""
    lab = canonical_labels(lab)

Renumber the labels of a partition in the order of their first occurrence.

The label zero denotes singletons, which receive distinct negative labels.
Two label vectors describe the same partition if and only if their
canonical labels agree.
"""
function canonical_labels(lab)
    d = Dict{Int,Int}()
    n = 0
    return [l == 0 ? -k : get!(() -> (n += 1), d, l) for (k, l) in enumerate(lab)]
end

"""
    s = model_string()

Describe the model by its environment variables, see `knot_model.jl`.
"""
function model_string()
    return @sprintf("KNOT_PQ=%d,%d KNOT_BETA=%g KNOT_R=%g KNOT_L=%g KNOT_C=%g",
                    KP, KQ, KB, KR, KL, KC)
end

"""
    save_run(file; points, tets, ec, mvf, cell2ms, ci, eqs, idx, tetattr,
             npts, strong, args="", merge=Vector{Vector{Int}}())

Save a run as a JLD2 file.

The arrays `points` and `tets` describe the mesh, see `mesh_arrays`, and
`ec` is the complex created from it. The multivector field `mvf`, the
Morse set `cell2ms` of every cell, the Conley indices `ci`, the equilibria
`eqs` with their Morse indices `idx`, and the region `tetattr` of every
cell (as computed by `tet_attributes`) are stored for the tetrahedra only.
The merge sets `merge` of `create_strong_mvf` are stored as lists of
tetrahedra, which determine the same multivector field. The string `args`
records how the run was computed.
"""
function save_run(file; points, tets, ec, mvf, cell2ms, ci, eqs, idx, tetattr, npts,
                  strong, args="", merge=Vector{Vector{Int}}())
    #
    # Save a run
    #

    tc = tet_cells(ec, tets, size(points, 2))
    cell2mv = zeros(Int32, ec.ncells)
    for (k, V) in enumerate(mvf), c in V
        cell2mv[c] = k
    end
    cell2tet = zeros(Int32, ec.ncells)
    cell2tet[tc] .= 1:length(tc)
    mlists = [sort(Int32[cell2tet[c] for c in S if ec.dimensions[c] == 3]) for S in merge]
    jldsave(file, true;
            format=RUN_FORMAT, model=model_string(), args=args, npts=npts, strong=strong,
            julia=string(VERSION), conleydynamics=string(pkgversion(ConleyDynamics)),
            points=points, tets=tets, tetattr=Int16.(tetattr[tc]),
            tetmv=cell2mv[tc], tetms=Int16.(cell2ms[tc]),
            ci=reduce(vcat, [permutedims(collect(Int, c)) for c in ci]),
            eqs=reduce(hcat, [Vector{Float64}(e) for e in eqs]), idx=collect(Int, idx),
            merge_tets=isempty(mlists) ? Int32[] : reduce(vcat, mlists),
            merge_offsets=Int32.(cumsum([0; length.(mlists)])))
end

"""
    d = load_run(file; io=stdout)

Load a run and recompute its multivector field, Morse sets, and Conley
indices.

The complex is rebuilt from the mesh with `tetmesh_to_euclidean`, and the
multivector field is recomputed from the vector field with the stored
sampling and merge sets, see the header of this file. The function checks
that the recomputed multivectors, Morse sets, and Conley indices agree with
the stored ones, and writes the result of this check to `io`. The current
model, i.e., the environment variables of `knot_model.jl`, has to be the
one of the run. The result is a named tuple with the complex `ec`, the mesh
arrays `points` and `tets`, the region `tetattr` of every cell, the
multivector field `mvf` and its dual `dual` (`nothing` for an accumulating
field), the Morse sets `ms`, their Conley indices `ci`, the Morse set
`cell2ms` of every cell, the equilibria `eqs` and their Morse indices
`idx`, the merge sets `extra` as lists of cells, the sampling `npts`, the
type `strong` of the field, and the metadata.
"""
function load_run(file; io=stdout)
    #
    # Load a run
    #

    t0 = time()
    d = load(file)
    if d["model"] != model_string()
        error("load_run: the run was computed for the model $(d["model"]), " *
              "but the current model is $(model_string())")
    end
    points, tets = d["points"], d["tets"]
    ec = tetmesh_to_euclidean(points, tets)
    tc = tet_cells(ec, tets, size(points, 2))
    tetattr = zeros(Int, ec.ncells)
    tetattr[tc] .= d["tetattr"]
    offs = d["merge_offsets"]
    extra = Vector{Int}[sort(tc[d["merge_tets"][offs[k]+1:offs[k+1]]])
                        for k in 1:length(offs)-1]
    npts, strong = d["npts"], d["strong"]
    t1 = time()

    # Recompute the multivector field, its Morse sets, and Conley indices

    dual = nothing
    if strong
        fwd = spatial_transitions(ec, knot_vf64; npts=npts)
        bwd = spatial_transitions(ec, z -> -knot_vf64(z); npts=npts)
        mvf, dual = create_strong_mvf(ec, fwd, bwd; merge=extra)
    else
        mvf = create_spatial_mvf(ec, knot_vf64; npts=npts)
    end
    ms = morse_sets(ec, mvf)
    ci = [conley_index(ec, m) for m in ms]
    cell2ms = zeros(Int, ec.ncells)
    for (k, m) in enumerate(ms), c in m
        cell2ms[c] = k
    end

    # Compare with the stored multivectors and Morse sets of the tetrahedra

    cell2mv = zeros(Int, ec.ncells)
    for (k, V) in enumerate(mvf), c in V
        cell2mv[c] = k
    end
    okmv = canonical_labels(cell2mv[tc]) == canonical_labels(d["tetmv"])
    okms = canonical_labels(cell2ms[tc]) == canonical_labels(d["tetms"])

    # Every Morse set contains tetrahedra. Compare its Conley index with the
    # stored one of the Morse set of one of its tetrahedra

    okci = okms
    if okms
        for k in eachindex(ms)
            j = findfirst(t -> cell2ms[t] == k, tc)
            okci &= (j !== nothing) && (collect(ci[k]) == d["ci"][d["tetms"][j], :])
        end
    end
    ok = okmv && okms && okci
    @printf(io, "loaded %s: %d cells, %d multivectors, %d Morse sets \
                (mesh %.0f s, multivector field %.0f s); recomputed multivectors, \
                Morse sets, and Conley indices agree with the file: %s\n",
            basename(file), ec.ncells, length(mvf), length(ms), t1 - t0, time() - t1, ok)
    if !ok
        @warn "load_run: the recomputed multivector field differs from the stored one " *
              "(multivectors $okmv, Morse sets $okms, Conley indices $okci). The run was " *
              "computed with Julia $(d["julia"]) and ConleyDynamics $(d["conleydynamics"])."
    end

    eqs = [d["eqs"][:, k] for k in axes(d["eqs"], 2)]
    return (ec=ec, points=points, tets=tets, tetattr=tetattr, mvf=mvf, dual=dual, ms=ms,
            ci=ci, cell2ms=cell2ms, eqs=eqs, idx=d["idx"], extra=extra, npts=npts,
            strong=strong, C=KC, args=d["args"], julia=d["julia"],
            conleydynamics=d["conleydynamics"])
end
