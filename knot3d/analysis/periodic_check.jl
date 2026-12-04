# Hypotheses (L), (C1)-(C4), and (D) of the periodic-orbit theorem for the orbit Morse set M_K of a stage-1 run.
# Usage (trefoil):  KNOT_C=5 julia --project=. -t 8 analysis/periodic_check.jl <stage1 jld2> [ps=3,4,6,8] [npoly=4000]
# Usage (variant):  KNOT_PQ=2,1 KNOT_BETA=-0.6 KNOT_R=0.8 KNOT_L=1 KNOT_C=10 julia ... (same)
# Output: <run without .jld2>_periodic.txt (with arclength=1: _periodic_arcl.txt), or the file given by out=<file>
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
opts = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS[2:end])
ps = parse.(Int, split(get(opts, "ps", "3,4,6,8"), ","))
npoly = parse(Int, get(opts, "npoly", "4000"))
arcl = get(opts, "arclength", "0") == "1"   # resample the orbit polygon at equal arc length
fout = get(opts, "out", replace(ARGS[1], ".jld2" => (arcl ? "_periodic_arcl.txt" : "_periodic.txt")))
io = open(fout, "w")
log(s) = (print(stdout, s); print(io, s); flush(io); flush(stdout))
t00 = time()
d = load_run(ARGS[1]; io=io); ec = d.ec
print(stdout, "loaded\n")

# the orbit Morse set
kpts = [knot_point(2pi * (k - 1) / 400) for k in 1:400]
tk = locate_points(ec, kpts)
kU = argmax([count(t -> t > 0 && d.cell2ms[t] == k, tk) for k in eachindex(d.ms)])
U = d.ms[kU]
log(@sprintf("M_K = M%d: %d cells, %d tets, CI(GF2) %s\n", kU, length(U), count(c -> ec.dimensions[c] == 3, U), string(d.ci[kU])))

# (L): Lefschetz homology over Q
t0 = time()
ecQ = tetmesh_to_euclidean(d.points, d.tets; p=0)
@assert ecQ.labels == ec.labels
hQ = conley_index(ecQ, U)
ecQ = nothing; GC.gc()
moU = setdiff(lefschetz_closure(ec, U), U)
log(@sprintf("(L): homology over Q %s, |mo M_K| = %d (%.0f s)\n", string(hQ), length(moU), time() - t0))

# multivectors of M_K, digraph
t0 = time()
mvf = mvf_with_singletons(ec, d.mvf)
dg, cell2mv, mouths = mvf_digraph(ec, mvf)
C = sort(unique(cell2mv[U]))
@assert sort(reduce(vcat, mvf[C])) == sort(U)
ntet = [count(c -> ec.dimensions[c] == 3, mvf[v]) for v in C]
log(@sprintf("C: %d multivectors, largest %s tets (%.0f s)\n", length(C), string(sort(ntet; rev=true)[1:5]), time() - t0))

# orbit polygon, oriented along the flow
P = [knot_point(2pi * (k - 1) / npoly) for k in 1:npoly]
arcl && (P = arclength_resample([knot_point(2pi * (k - 1) / 20npoly) for k in 1:20npoly], npoly))
sgn = [dot(knot_vf64(P[k]), P[mod1(k + 1, npoly)] - P[k]) for k in 1:npoly]
log(@sprintf("orientation: flow along increasing parameter at %d of %d polygon points\n", count(>(0), sgn), npoly))
all(<(0), sgn) && (P = reverse(P))
(all(>(0), sgn) || all(<(0), sgn)) || error("parameter not monotone along the flow")
t0 = time()
par, dist = knot_param(ec, mvf, C, P)
log(@sprintf("parameter: max distance of a barycenter to K %.3f (%.0f s)\n", maximum(dist), time() - t0))

# backward edges (as in the paper: edges of G_C pointing backward along the orbit)
pos = Dict(v => k for (k, v) in enumerate(C))
nE = 0; nB = 0
for (k, v) in enumerate(C), w in dg[v]
    haskey(pos, w) || continue
    global nE += 1
    dt = mod(par[pos[w]] - par[k] + 0.5, 1.0) - 0.5
    dt < 0 && (global nB += 1)
end
log(@sprintf("G_C: %d edges, %d (%.1f%%) point backward along K\n", nE, nB, 100nB / nE))

# (C1)-(C4)
t0 = time()
for p in ps
    lab = knot_partition(par, p)
    r = check_cyclic_conditions(ec, mvf, C, lab, p; out=dg, mouths=mouths)
    log(@sprintf("  p = %2d: sizes %s; (C2) %s, (C3) %s, (C4) %s%s\n", p, string(r.sizes), r.C2, r.C3, r.C4,
                 r.C4 ? "" : " (failing start multivectors per C_i: " * string(r.fails) * ")"))
end
log(@sprintf("cyclic checks: %.0f s\n", time() - t0))

# (D)
t0 = time()
vD, _ = check_brick_lyapunov(ec, mvf, C, knot_vf64; method=:mean)
wD, nD = minimum(vD), count(<=(0), vD)
log(@sprintf("(D): min over C of v.f/|f| = %.4f, failing multivectors %d (%.0f s)\n", wD, nD, time() - t0))
log(@sprintf("total %.0f s\n", time() - t00))
close(io)
io = open(fout, "a")
t0 = time()
best, diam = check_brick_lyapunov(ec, mvf, C, knot_vf64; method=:optimal)
log(@sprintf("(D) best direction: min over C %.4f, failing %d; largest diameter of B_V %.3f (%.0f s)\n",
             minimum(best), count(<=(0), best), maximum(diam), time() - t0))
eqs, _ = knot_equilibria()
log(@sprintf("(D) Lyapunov argument: |F| at the equilibria %s; M_K tets have barycenter |F| <= %.3f; orbit length %.2f\n",
             string(round.([sqrt(2knot_V(e)) for e in eqs]; digits=3)),
             maximum(sqrt(2knot_V(sum(ec.coords[c]) / 4)) for c in U if ec.dimensions[c] == 3),
             sum(norm(P[mod1(k + 1, npoly)] - P[k]) for k in 1:npoly)))
close(io)
