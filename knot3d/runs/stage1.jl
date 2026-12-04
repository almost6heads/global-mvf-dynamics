# Stage 1 (combinatorial, global, coarse): cube [-2.5,2.5]^3 with the normal-section level tube
# {|F| = eps} (region 1) and optional level shells {|F| = c} (constraint surfaces, regions by TetGen).
# C is taken from ENV KNOT_C (see model/knot_model.jl).
# Usage: KNOT_C=5 julia --project=. -t 8 runs/stage1.jl key=value ...
#   eps=0.5 nu=150 nv=16 vol=0.02 minratio=2 tubevol=-1 shells=c:h,c:h (e.g. 1.5:0.08) meshonly=0
#   strong=1 (finest strongly accumulating multivector field), npts=3 (sample points of the transitions)
#   subdir=comparison (write the output to results/<subdir> instead of results)
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "shells.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
opts = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS)
getp(k, d) = parse(Float64, get(opts, k, string(d)))
eps = getp("eps", 0.5); nu = Int(getp("nu", 150)); nv = Int(getp("nv", 16))
vol = getp("vol", 0.02); mr = getp("minratio", 2.0); tubevol = getp("tubevol", -1)
meshonly = getp("meshonly", 0) > 0
ballr = getp("ballr", 0.0); ballvol = getp("ballvol", 1e-4)   # refinement balls around the equilibria (ballr > 0)
balleqs = haskey(opts, "balleqs") ? parse.(Int, split(opts["balleqs"], ":")) : Int[]   # e.g. balleqs=1:2 (default: all)
shellspec = get(opts, "shells", "")
strong = getp("strong", 0) > 0; npts = Int(getp("npts", 3))
bandvol = getp("bandvol", -1.0)   # maxvol in the band between the tube and the first shell (seed point (0.2,0,0), |F| = 0.72)
# isolating cylinder blocks at the equilibria (knot_equilibria order): blocks=a1:b1,a2:b2,... (empty entry = none)
blockspec = get(opts, "blocks", ""); blockvol = getp("blockvol", 1e-7); blocknth = Int(getp("blocknth", 48))
blocksz = isempty(blockspec) ? Tuple{Float64,Float64}[] :
          [isempty(b) ? (0.0, 0.0) : Tuple(parse.(Float64, split(b, ":"))) for b in split(blockspec, ",")]
shells = isempty(shellspec) ? Tuple{Float64,Float64}[] :
         [Tuple(parse.(Float64, split(s, ":"))) for s in split(shellspec, ",")]
tag = "C$(KC)_eps$(eps)_nu$(nu)_nv$(nv)_v$(vol)_q$(mr)" *
      (ballr > 0 ? "_b$(ballr)-$(ballvol)" * (isempty(balleqs) ? "" : "e" * join(balleqs, "-")) : "") * (bandvol > 0 ? "_band$(bandvol)" : "") * (isempty(blocksz) ? "" : "_blk" * replace(blockspec, ":" => "x", "," => "_") * (blockvol == 1e-7 ? "" : "-bv$(blockvol)")) * (isempty(shells) ? "" : "_sh" * join([string(c) for (c, _) in shells], "-")) * (npts == 3 ? "" : "_np$(npts)") * (strong ? "_strong" : "") * (meshonly ? "_meshonly" : "")
# (2,1) results go to results/torus21... (the trefoil files stay untouched)
resdir = normpath(joinpath(@__DIR__, "..", "results", get(opts, "subdir", "")))
fname = KQ == 3 ? joinpath(mkpath(resdir), "stage1_$tag") :
                  joinpath(mkpath(joinpath(resdir, "torus21" * KVARIANT)), "stage1_$tag")
out = open(fname * ".txt", "w")
log(s...) = (println(stdout, s...); println(out, s...); flush(out); flush(stdout))
log("stage 1, (p,q) = ($KP,$KQ), C = $KC, ", join(ARGS, " "))

dom = tetgen_domain_box([-2.5,-2.5,-2.5], [2.5,2.5,2.5])
Vt, Tt = knot_level_tube(eps, nu, nv)
_, maxs = surface_margins(Vt, Tt)
log(@sprintf("tube eps=%.2f nu=%d nv=%d: %d triangles, max cos(f,n) = %.4f", eps, nu, nv, length(Tt), maximum(maxs)))
maximum(maxs) < 0 || error("tube not transverse")
dom = tetgen_domain_add_surface(dom, Vt, Tt; region=(1, tubevol))
if ballr > 0
    eqs0, _ = knot_equilibria()
    for (i, p) in enumerate(eqs0)
        isempty(balleqs) || i in balleqs || continue
        Vb, Tb = trisurface_sphere(p, ballr, 2)
        global dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(10 + i, ballvol))
    end
    log(@sprintf("refinement balls: radius %.3f, maxvol %.1e (regions 11-%d)", ballr, ballvol, 10 + length(eqs0)))
end
if !isempty(blocksz)
    eqsb, _ = knot_equilibria()
    for (i, p) in enumerate(eqsb)
        (i <= length(blocksz) && blocksz[i][1] > 0) || continue
        a, b = blocksz[i]; Q, nun = block_basis(p)
        Vb, Tb = block_surface(p, Q, a, b; nth=blocknth, nr=max(3, round(Int, blocknth/8)),
                               nz=max(2, round(Int, blocknth*a/b/3)))
        mn, mx = surface_margins(Vb, Tb)
        mixed = count(k -> mn[k] < 0 < mx[k], eachindex(Tb))
        log(@sprintf("block eq %d (x=%.3f, index %d) a=%.3f b=%.3f: %d triangles, mixed %d, min |cos| %.3f, maxvol %.1e (region %d)",
                     i, p[1], nun, a, b, length(Tb), mixed, minimum(max.(mn, -mx)), blockvol, 20 + i))
        global dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(20 + i, blockvol))
    end
end
for (c, h) in shells
    Vs, Ts = level_shell(c; h=h); Vs, Ts, _ = refine_shell(Vs, Ts, c; tol=-0.01)
    mn, mx = surface_margins(Vs, Ts)
    log(@sprintf("shell c=%.2f h=%.3f: %d triangles, max cos(f,n) = %.4f", c, h, length(Ts), maximum(mx)))
    maximum(mx) < 0 || error("shell $c not transverse")
    global dom = tetgen_domain_add_surface(dom, Vs, Ts)
end
if bandvol > 0
    isempty(shells) && error("bandvol needs a shell")
    global dom = tetgen_domain_add_region(dom, [0.2, 0.0, 0.0], 2, bandvol)
    log(@sprintf("band region (seed (0.2,0,0), |F| = %.3f): maxvol %.1e", sqrt(2knot_V([0.2, 0.0, 0.0])), bandvol))
end
t0 = time()
res = tetgen_mesh(dom; maxvolume=vol, minratio=mr)
ec = tetgen_to_simplicial(res)
tetattr = tet_attributes(res, ec)
at = res.tetattributes
log(@sprintf("mesh: %d tets (tube %d, rest %d), %d cells, %.1f s", length(at), count(==(1), at),
             count(!=(1), at), ec.ncells, time()-t0))
# exterior tets by |F| band (barycenters)
if !isempty(shells)
    cs = [eps; sort(first.(shells)); Inf]
    labels = ConleyDynamics._tetgen_point_labels(res)
    Fb = [sqrt(2knot_V(sum(res.points[i] for i in t) / 4)) for t in res.tetrahedra]
    for k in 1:length(cs)-1
        log(@sprintf("  exterior tets with barycenter |F| in [%.2f, %.2f): %d", cs[k], cs[k+1],
                     count(i -> at[i] != 1 && cs[k] <= Fb[i] < cs[k+1], eachindex(at))))
    end
end
meshonly && (close(out); exit())
r = knot_analyze(ec; io=out, nknot=400, strong=strong, npts=npts)
viol = count(mv -> length(unique(tetattr[c] for c in mv if ec.dimensions[c] == 3)) > 1, r.mvf)
log("multivectors with tets in several regions: $viol")
for (k, m) in enumerate(r.ms)
    ats = sort(unique(tetattr[c] for c in m if ec.dimensions[c] == 3))
    Fs = [sqrt(2knot_V(sum(ec.coords[c])/4)) for c in m if ec.dimensions[c] == 3]
    log(@sprintf("  M%d: regions %s, tet barycenter |F| range %s", k, string(ats),
                 isempty(Fs) ? "-" : @sprintf("%.3f-%.3f", extrema(Fs)...)))
end
close(out)
print(read(fname * ".txt", String))
points, tets = mesh_arrays(res)
save_run(fname * ".jld2"; points=points, tets=tets, ec=ec, mvf=r.mvf, cell2ms=r.cell2ms, ci=r.ci, eqs=r.eqs, idx=r.idx,
         tetattr=tetattr, npts=npts, strong=strong, args=join(ARGS, " "))
