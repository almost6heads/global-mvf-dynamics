# Merge small cycles of the multivector digraph inside the orbit Morse set M_K.
# A small cycle (a strongly connected set of multivectors within an arc of the orbit of
# relative length 2/nw, found by cyclic_local_cycles of ConleyDynamics) is a combinatorial
# artifact near the slow part of the orbit, where the flow rotates around K: a ring of tets
# around K whose shared faces are almost parallel to K is crossed only in the angular
# direction. The union of the multivectors of every such cycle is passed to
# create_strong_mvf as a merge set, i.e., the result is the multivector field of
# Theorem thm:strongflowmvf(b) of the paper, with A = the set of these unions. This is
# repeated until no small cycle is left. The result is strongly accumulating, and its
# multivectors are connected, since the union of a cycle of connected multivectors is
# connected.
# Usage: KNOT_C=5 julia --project=. -t 8 knot3d/analysis/merge_cycles.jl <stage1 jld2 of a strong run> [npts=6] [nw=100]
# Output: <run>_merged.{jld2,txt}, in the format of runs/stage1.jl (see lib/runio.jl).
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
opts = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS[2:end])
npts = parse(Int, get(opts, "npts", "6")); nw = parse(Int, get(opts, "nw", "100"))
fout = replace(ARGS[1], ".jld2" => "_merged")
io = open(fout * ".txt", "w")
log(s) = (print(stdout, s); print(io, s); flush(io); flush(stdout))
d = load_run(ARGS[1]; io=io); ec = d.ec
npts == d.npts || error("npts=$npts differs from the sampling $(d.npts) of the run")
fwd = spatial_transitions(ec, knot_vf64; npts=npts)
bwd = spatial_transitions(ec, z -> -knot_vf64(z); npts=npts)
npoly = 4000
P = arclength_resample([knot_point(2pi * (k - 1) / 20npoly) for k in 1:20npoly], npoly)
dot(knot_vf64(P[1]), P[2] - P[1]) < 0 && (P = reverse(P))
kpts = [knot_point(2pi * (k - 1) / 400) for k in 1:400]
tk = locate_points(ec, kpts)

# The small cycles of G_C in M_K, as unions of the cells of their multivectors
function small_cycles(mvf, ms, cell2ms)
    kU = argmax([count(t -> t > 0 && cell2ms[t] == k, tk) for k in eachindex(ms)])
    allmvf = mvf_with_singletons(ec, mvf)
    dg, cell2mv, _ = mvf_digraph(ec, allmvf)
    C = sort(unique(cell2mv[ms[kU]]))
    par, _ = knot_param(ec, allmvf, C, P)
    cycles = cyclic_local_cycles(dg, C, par; width=2 / nw, nwindows=nw)
    return [sort(reduce(vcat, allmvf[cyc])) for cyc in cycles]
end
ntets(S) = count(c -> ec.dimensions[c] == 3, S)

extra = copy(d.extra)
mvf, ms, cell2ms = d.mvf, d.ms, d.cell2ms
dual = d.dual
for round in 1:20
    cyc = small_cycles(mvf, ms, cell2ms)
    log(@sprintf("round %d: %d small cycles in M_K%s\n", round, length(cyc),
                 isempty(cyc) ? "" : ", tets " * string(ntets.(cyc))))
    isempty(cyc) && break
    append!(extra, cyc)
    global mvf, dual = create_strong_mvf(ec, fwd, bwd; merge=extra)
    global ms = morse_sets(ec, mvf)
    global cell2ms = zeros(Int, ec.ncells)
    for (k, m) in enumerate(ms), c in m
        cell2ms[c] = k
    end
end
ok, rep = mvf_is_strongly_accumulating(ec, mvf, dual, fwd, bwd; merge=extra, details=true)
ci = [conley_index(ec, m) for m in ms]
eqs, idx = knot_equilibria()
teq = locate_points(ec, eqs)
log(@sprintf("result: %d multivectors (before %d), strongly accumulating: %s, disconnected multivectors: %d, %d Morse sets\n",
             length(mvf), length(d.mvf), ok, length(rep["disconnected"]), length(ms)))
for (k, m) in enumerate(ms)
    eqin = [i for i in eachindex(eqs) if teq[i] > 0 && cell2ms[teq[i]] == k]
    log(@sprintf("  M%-3d tets=%-7d CI=%-14s eqs=%s knot pts %d/400\n", k, count(c -> ec.dimensions[c] == 3, m),
                 string(ci[k]), string(eqin), count(t -> t > 0 && cell2ms[t] == k, tk)))
end
close(io)
save_run(fout * ".jld2"; points=d.points, tets=d.tets, ec=ec, mvf=mvf, cell2ms=cell2ms, ci=ci, eqs=eqs,
         idx=idx, tetattr=d.tetattr, npts=npts, strong=true, args=d.args * " (merged)", merge=extra)
