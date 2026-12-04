#
# runio.jl
#
# Saving and loading the stage-1 runs of the knot example as JLD2 files.
#
# A run file contains only plain arrays, so that it does not depend on the
# versions of Julia, TetGen, or ConleyDynamics:
#
#   points     3 x n Float64   vertex coordinates of the mesh (no unused points)
#   tets       4 x m Int32     tetrahedra, as 1-based indices into points
#   tetattr    m Int16         TetGen region of every tetrahedron
#   tetmv      m Int32         multivector of every tetrahedron (0: singleton)
#   tetms      m Int16         Morse set of every tetrahedron (0: none)
#   ci         k x 4 Int       Conley indices of the Morse sets over GF(2)
#   eqs, idx   3 x e Float64, e Int   equilibria and their Morse indices
#   merge_tets, merge_offsets  the merge sets of create_strong_mvf, as lists
#                              of tetrahedra (empty for a plain stage-1 run)
#   npts, strong               the sampling and the type of multivector field
#   model, args, julia, conleydynamics, format   metadata
#
# The multivector field itself is not stored. Since every multivector of an
# accumulating multivector field is determined by its toplexes only together
# with the dynamical transitions, load_run recomputes the field from the mesh
# and the vector field (transitions with the same sampling, and the merge
# sets), as well as its Morse sets and Conley indices. It then checks that
# the tetrahedra of the recomputed multivectors and Morse sets agree with the
# stored ones, which makes every loaded run a reproducibility check.
#
using JLD2, ConleyDynamics, Printf
import Pkg

const RUN_FORMAT = 1

"Mesh arrays of a TetGen result, without unused points: points (3 x n) and tets (4 x m, Int32)."
function mesh_arrays(res)
    used = falses(length(res.points))
    for t in res.tetrahedra
        used[t] .= true
    end
    newindex = cumsum(used)
    points = reduce(hcat, [Vector{Float64}(res.points[k]) for k in eachindex(res.points) if used[k]])
    tets = Int32.(reduce(hcat, [newindex[t] for t in res.tetrahedra]))
    return points, tets
end

"""
Cell indices of the tetrahedra (columns of tets) in a complex built by
tetmesh_to_euclidean from points and tets (or by tetgen_to_simplicial): the
label of a simplex is the concatenation of the zero-padded labels of its
sorted vertices, see the documentation of tetmesh_to_euclidean.
"""
function tet_cells(ec, tets, nverts)
    width = ndigits(nverts)
    vlabel(v) = lpad(string(v), width, '0')
    ec.labels[1] == vlabel(1) || error("tet_cells: unexpected vertex labels in the complex")
    return [ec.indices[join(vlabel.(sort(Int.(tets[:, k]))))] for k in axes(tets, 2)]
end

"Canonical labels of a partition given by a label vector (0 = singleton)."
function canonical_labels(lab)
    d = Dict{Int,Int}()
    n = 0
    return [l == 0 ? -k : get!(() -> (n += 1), d, l) for (k, l) in enumerate(lab)]
end

"Model description from the environment variables of model/knot_model.jl."
model_string() = @sprintf("KNOT_PQ=%d,%d KNOT_BETA=%g KNOT_R=%g KNOT_L=%g KNOT_C=%g", KP, KQ, KB, KR, KL, KC)

conleydynamics_version() = string(pkgversion(ConleyDynamics))

"""
    save_run(file; points, tets, ec, mvf, cell2ms, ci, eqs, idx, tetattr, npts,
             strong, args="", merge=Vector{Vector{Int}}())

Save a stage-1 run. `points` and `tets` are the mesh arrays (see
mesh_arrays), `ec` the complex created from them, `mvf` the multivector field, `cell2ms` the Morse set of every cell,
`tetattr` the region of every cell (as from tet_attributes), and `merge`
the merge sets passed to create_strong_mvf (only their tetrahedra are
stored, which determines the same multivector field).
"""
function save_run(file; points, tets, ec, mvf, cell2ms, ci, eqs, idx, tetattr, npts, strong,
                  args="", merge=Vector{Vector{Int}}())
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
            julia=string(VERSION), conleydynamics=conleydynamics_version(),
            points=points, tets=tets, tetattr=Int16.(tetattr[tc]),
            tetmv=cell2mv[tc], tetms=Int16.(cell2ms[tc]),
            ci=reduce(vcat, [permutedims(collect(Int, c)) for c in ci]),
            eqs=reduce(hcat, [Vector{Float64}(e) for e in eqs]), idx=collect(Int, idx),
            merge_tets=isempty(mlists) ? Int32[] : reduce(vcat, mlists),
            merge_offsets=Int32.(cumsum([0; length.(mlists)])))
end

"""
    d = load_run(file; io=stdout)

Load a stage-1 run and recompute its multivector field, Morse sets, and
Conley indices, see the header of this file. Returns a named tuple with the
fields ec, points, tets, tetattr (per cell), mvf, dual, ms, ci, cell2ms,
eqs, idx, extra (the merge sets as cell lists), npts, strong, and the
metadata. The model (environment variables) has to be the one of the run.
"""
function load_run(file; io=stdout)
    t0 = time()
    d = load(file)
    d["model"] == model_string() ||
        error("load_run: the run was computed for the model $(d["model"]), " *
              "but the current model is $(model_string())")
    points, tets = d["points"], d["tets"]
    ec = tetmesh_to_euclidean(points, tets)
    tc = tet_cells(ec, tets, size(points, 2))
    tetattr = zeros(Int, ec.ncells)
    tetattr[tc] .= d["tetattr"]
    offs = d["merge_offsets"]
    extra = Vector{Int}[sort(tc[d["merge_tets"][offs[k]+1:offs[k+1]]]) for k in 1:length(offs)-1]
    npts, strong = d["npts"], d["strong"]
    t1 = time()

    # the multivector field, its Morse sets, and Conley indices
    dual = nothing
    if strong
        fwd = spatial_transitions(ec, knot_vf64; npts=npts)
        bwd = spatial_transitions(ec, z -> -knot_vf64(z); npts=npts)
        mvf, dual = create_strong_mvf(ec, fwd, bwd; merge=extra)
    elseif npts != 3
        mvf = create_spatial_mvf(ec, knot_vf64; npts=npts)
    else
        mvf = fast_spatial_mvf(ec, knot_vf64)
    end
    ms = morse_sets(ec, mvf)
    ci = [conley_index(ec, m) for m in ms]
    cell2ms = zeros(Int, ec.ncells)
    for (k, m) in enumerate(ms), c in m
        cell2ms[c] = k
    end

    # reproducibility check against the stored tetrahedra
    cell2mv = zeros(Int, ec.ncells)
    for (k, V) in enumerate(mvf), c in V
        cell2mv[c] = k
    end
    okmv = canonical_labels(cell2mv[tc]) == canonical_labels(d["tetmv"])
    okms = canonical_labels(cell2ms[tc]) == canonical_labels(d["tetms"])
    # every Morse set contains tetrahedra; compare its Conley index with the
    # stored one of the Morse set of one of its tetrahedra
    okci = okms
    if okms
        for k in eachindex(ms)
            j = findfirst(t -> cell2ms[t] == k, tc)
            okci &= (j !== nothing) && (collect(ci[k]) == d["ci"][d["tetms"][j], :])
        end
    end
    @printf(io, "loaded %s: %d cells, %d multivectors, %d Morse sets (mesh %.0f s, multivector field %.0f s); recomputed multivectors, Morse sets, and Conley indices agree with the file: %s\n",
            basename(file), ec.ncells, length(mvf), length(ms), t1 - t0, time() - t1, okmv && okms && okci)
    (okmv && okms && okci) ||
        @warn "load_run: the recomputed multivector field differs from the stored one " *
              "(multivectors $okmv, Morse sets $okms, Conley indices $okci). The run was " *
              "computed with Julia $(d["julia"]) and ConleyDynamics $(d["conleydynamics"])."

    eqs = [d["eqs"][:, k] for k in axes(d["eqs"], 2)]
    return (ec=ec, points=points, tets=tets, tetattr=tetattr, mvf=mvf, dual=dual, ms=ms,
            ci=ci, cell2ms=cell2ms, eqs=eqs, idx=d["idx"], extra=extra, npts=npts,
            strong=strong, C=KC, args=d["args"], julia=d["julia"],
            conleydynamics=d["conleydynamics"])
end
