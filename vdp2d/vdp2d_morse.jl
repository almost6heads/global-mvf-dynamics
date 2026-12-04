#
# vdp2d_morse.jl
#
# The pipeline of Section 2.2:
#
#   vdp2d_block(cfg; out)   The region X (the inside of the periodic orbit
#                           of f_eout), the firewalls (periodic orbits of
#                           f_alpha), the dams, and the constrained Delaunay
#                           triangulation, with all checks on the mesh.
#   vdp2d_analyze(blk, cfg; out, proof)
#                           The flow-induced multivector field
#                           (create_planar_mvf), or with cfg.strong the
#                           finest strongly accumulating multivector field
#                           (create_strong_mvf), its statistics, the finest
#                           Morse decomposition, the Conley indices, and,
#                           with proof = true, the hypotheses (L), (C1)-(C4),
#                           and (D) of Theorem 5.10 for the Morse set of the
#                           limit cycle.
#   vdp2d_export(dir, blk, an, cfg)
#                           A plain text export of the discretization.
#
# The configuration `cfg` is a named tuple, see VDP2D_DEFAULTS. All curves
# are found by shooting along the ray {y = 0, x > 0}. The polygons are
# sampled with spacing h, which is halved (at most four times) until f
# crosses them in one direction at 50 sample points per edge and at all
# vertices.
#

using ConleyDynamics, Printf, LinearAlgebra, JLD2, DelimitedFiles
include(joinpath(@__DIR__, "vdp2d_model.jl"))
include(joinpath(@__DIR__, "vdp2d_mesh.jl"))

const VDP2D_DEFAULTS = (
    mu=1.0,          # parameter of the van der Pol equation (3)
    eout=0.2,        # X is bounded by the periodic orbit of f_eout
    ein=Float64[],   # angles of the exit firewalls around the equilibrium
    enest=Float64[], # angles of further firewalls (< 0: exit, > 0: entrance)
    dams=false,      # dams across all annuli between firewalls of the same kind
    efr=0.5,         # beta = efr * (angle of the firewall closer to the cycle)
    r0=0.02,         # the inner dam ends at this distance from the equilibrium
    h=0.02,          # vertex spacing of the polygons
    efine=0.01,      # edge length near the equilibrium and near all curves
    emax=0.1,        # largest edge length
    fine=0.15,       # radius of the refined disk around the equilibrium
    theta=0.3,       # elsewhere: edge length theta |f| / |Df|, clamped
    strong=false,    # finest strongly accumulating instead of accumulating field
    nontransverse=false,  # stricter edge test planar_nontransverse_edges
)

"""
    cfg = vdp2d_config(; kw...)

Create a configuration from `VDP2D_DEFAULTS`, with the values of the
keywords `kw` replacing the defaults.
"""
vdp2d_config(; kw...) = merge(VDP2D_DEFAULTS, (; kw...))

"""
    blk = vdp2d_block(cfg; out=print)

Construct the curves and the triangulation for the configuration `cfg`.

The report is passed line by line to the function `out`. The result is a
named tuple with the mesh `m`, the boundary polygon `B`, the firewalls
`polys` as triples `(polygon, side, alpha)`, the dams `dams` as triples
`(polyline, side, beta)`, the limit cycle `Z` with its period `period`, the
equilibrium `seed`, the boundary vertices `bloop`, and the timings.
"""
function vdp2d_block(cfg; out=print)
    #
    # The curves and the triangulation
    #

    t0 = time()
    vf(z) = vdp_vf(z, cfg.mu)
    seed = zeros(2)
    u = [1.0, 0.0]
    h = cfg.h
    Z, Tper = vdp_cycle(cfg.mu)

    # A periodic orbit of f_alpha as a polygon of the required side, with
    # the spacing halved until it is crossed robustly

    function orbit_polygon(alpha, want)
        cs = rotated_orbits(vf, alpha, seed, u; smin=0.02, smax=4.0, n=120, ds=h / 4,
                            maxlen=200.0, inside=x -> norm(x) < 50)
        isempty(cs) && error("no periodic orbit of f_$alpha on the ray")
        c = cs[end]
        hh = h
        P = cycle_polygon(c.pts, hh)
        typ = polygon_side(P, vf)
        while typ != want && hh > h / 16
            hh /= 2
            P = cycle_polygon(c.pts, hh)
            typ = polygon_side(P, vf)
        end
        typ == want || error("the orbit of f_$alpha is not a robust $want polygon")
        mg = polygon_margins(P, vf, want)
        out(@sprintf("  alpha %+g: crosses the ray at x = %.5f, %d vertices (spacing %.3g), \
                     %s, margins edge %.4f vertex %.4f, encloses the cycle: %s\n",
                     alpha, c.s, length(P), hh, typ, mg.edge, mg.vertex,
                     all(z -> point_in_poly(z, P), Z)))
        return P
    end

    # The boundary of X and the firewalls

    out("boundary of X:\n")
    B = orbit_polygon(cfg.eout, :entrance)
    out("firewalls:\n")
    polys = Any[(orbit_polygon(a, :exit), :exit, a) for a in cfg.ein]
    for a in cfg.enest
        side = a < 0 ? :exit : :entrance
        push!(polys, (orbit_polygon(a, side), side, a))
    end

    # The dams: inside the cycle from the inner to the outer exit firewall,
    # outside from the outer firewall (or the boundary) to the inner one

    dams = []
    if cfg.dams
        out("dams:\n")
        ex = sort([k for k in eachindex(polys) if polys[k][2] == :exit], by=k -> polys[k][3])
        en = sort([k for k in eachindex(polys) if polys[k][2] == :entrance], by=k -> -polys[k][3])
        strips = [(ex[i], ex[i+1]) for i in 1:length(ex)-1]
        if !isempty(en)
            append!(strips, [(0, en[1]); [(en[i], en[i+1]) for i in 1:length(en)-1]])
        end
        getP(k) = k == 0 ? B : polys[k][1]
        getA(k) = k == 0 ? cfg.eout : polys[k][3]
        for (n, (ku, kd)) in enumerate(strips)
            Pu, Pd = getP(ku), getP(kd)
            au, ad = getA(ku), getA(kd)
            beta = cfg.efr * sign(au) * min(abs(au), abs(ad))

            # The start points are spread around the annuli, and the spacing
            # is halved until the dam is crossed robustly

            phi = pi / 2 + 2.4 * n
            i0 = argmin([abs(angle(complex(p[1], p[2]) * cis(-phi))) for p in Pu])
            hd = h
            r = nothing
            dm = nothing
            while hd > h / 16
                r = make_dam(vf, beta, Pu, Pd, i0, hd; hp=h, ds=min(hd, h) / 8)
                r === nothing && break
                dm = polyline_side(r[1], vf)
                dm.side != :none && break
                hd /= 2
            end
            if r === nothing
                out(@sprintf("  annulus %+g -> %+g: no dam\n", au, ad))
                continue
            end
            D, Pd2 = r
            typ2 = polygon_side(Pd2, vf)
            out(@sprintf("  annulus %+g -> %+g: beta %+.4f, %d points (spacing %.3g, \
                         length %.3f), %s, margins edge %.4f vertex %.4f start %.4f; \
                         downstream firewall still %s\n",
                         au, ad, beta, length(D), hd,
                         sum(norm(D[i+1] - D[i]) for i in 1:length(D)-1), dm.side, dm.edge,
                         dm.vertex, dm.start, typ2))
            (dm.side == :none || typ2 != polys[kd][2]) && continue
            polys[kd] = (Pd2, polys[kd][2], polys[kd][3])
            push!(dams, (D, dm.side, beta))
        end

        # The dam which spirals into the equilibrium

        if !isempty(ex)
            Pi = polys[ex[1]][1]
            ai = polys[ex[1]][3]
            beta = cfg.efr * ai
            i0 = argmin([abs(angle(complex(p[1], p[2]) * cis(-pi / 2))) for p in Pi])
            hd = h
            D = nothing
            dm = nothing
            while hd > h / 16
                D = make_inner_dam(vf, beta, Pi, i0, hd; seed=seed, r0=cfg.r0, ds=min(hd, h) / 8)
                D === nothing && break
                dm = polyline_side(D, vf)
                dm.side != :none && break
                hd /= 2
            end
            if D === nothing || dm.side == :none
                out(@sprintf("  inner dam (alpha %+g): failed\n", ai))
            else
                out(@sprintf("  inner dam: equilibrium (r0 = %g) -> %+g: beta %+.4f, %d points \
                             (spacing %.3g, length %.3f), %s, margins edge %.4f vertex %.4f\n",
                             cfg.r0, ai, beta, length(D), hd,
                             sum(norm(D[i+1] - D[i]) for i in 1:length(D)-1), dm.side,
                             dm.edge, dm.vertex))
                push!(dams, (D, dm.side, beta))
            end
        end
    end
    tcurves = time() - t0

    # The constrained Delaunay triangulation of X, with small triangles near
    # the equilibrium and near all curves

    t0 = time()
    tarea(e) = sqrt(3) / 4 * e^2
    pts_all = reduce(vcat, [[P for (P, _, _) in polys]; [D for (D, _, _) in dams]];
                     init=Vector{Float64}[])
    function areafun(x)
        if norm(x) < cfg.fine || any(p -> norm(p - x) < 4h, pts_all)
            return tarea(cfg.efine)
        else
            return tarea(clamp(cfg.theta * norm(vf(x)) / opnorm(vdp_jac(vf, x)),
                               cfg.efine, cfg.emax))
        end
    end
    m = domain_delaunay([(p[1], p[2]) for p in vcat(B, [B[1]])]; maxarea=tarea(cfg.emax),
                        areafun=areafun,
                        polys=[[(p[1], p[2]) for p in vcat(P, [P[1]])] for (P, _, _) in polys],
                        paths=[[(p[1], p[2]) for p in D] for (D, _, _) in dams])
    tmesh = time() - t0
    out(@sprintf("triangulation: %d vertices, %d edges, %d triangles (curves %.0f s, \
                 mesh %.0f s)\n",
                 nverts(m), size(m.E, 2), ntris(m), tcurves, tmesh))

    # The checks on the mesh

    bc = boundary_check(m, vf, B)
    out(@sprintf("boundary of X: %d edges (%d vertices inserted), on Gamma_%g: %s; \
                 entrance margins: edges %.4f, vertices %.4f; two-sided edges: %d\n",
                 bc.edges, bc.edges - length(B), cfg.eout, bc.onB, bc.edge, bc.vertex,
                 bc.twosided))
    for (P, side, a) in polys
        fc = firewall_check(m, vf, P, side)
        out(@sprintf("  firewall alpha %+g (%s): %d mesh edges, violations: edges %d, \
                     vertices %d\n", a, side, fc.edges, fc.ebad, fc.vbad))
    end
    for (D, side, b) in dams
        dc = dam_check(m, vf, D, side)
        out(@sprintf("  dam beta %+.4f: %d mesh edges, violations: edges %d, vertices %d\n",
                     b, dc.edges, dc.ebad, dc.vbad))
    end
    return (m=m, B=B, polys=polys, dams=dams, Z=Z, period=Tper, seed=seed, bloop=bc.loop,
            tcurves=tcurves, tmesh=tmesh)
end

"""
    an = vdp2d_analyze(blk, cfg; out=print, proof=false)

Compute the multivector field, its Morse sets, and their Conley indices on
the triangulation of `blk`.

If `proof=true`, the function also checks the hypotheses (L), (C1)-(C4),
and (D) of Theorem 5.10 of the paper for the Morse set of the limit cycle.
The report is passed line by line to the function `out`. The result is a
named tuple with the data of the figures: the multivector `tri2mv` and the
Morse set `trims` of every triangle, the multivector `eqmv` of the
equilibrium, the Morse sets `kEq` of the equilibrium and `kU` of the limit
cycle, the Conley indices `conley`, and the subcollection `Ctri4` of every
triangle for `p = 4`.
"""
function vdp2d_analyze(blk, cfg; out=print, proof::Bool=false)
    #
    # The multivector field and its Morse decomposition
    #

    vf(z) = vdp_vf(z, cfg.mu)
    m = blk.m
    t0 = time()
    lc, coords, tcell, vcell = to_complex(m)
    if cfg.strong

        # Forward and backward transitions with the same samples, the finest
        # strongly accumulating multivector field and its dual, an
        # independent check of all conditions, and the number of rounds of
        # the iteration in the proof of Theorem 4.22

        fwd = planar_transitions(lc, coords, vf; nontransverse=cfg.nontransverse)
        bwd = planar_transitions(lc, coords, z -> -vf(z); nontransverse=cfg.nontransverse)
        mvf, dual, sinfo = create_strong_mvf(lc, fwd, bwd; details=true)
        tmvf = time() - t0
        if !isempty(sinfo["exit cells"])
            error("X has exit cells, Morse sets would have to be computed on X minus the exit set")
        end
        ok, rep = mvf_is_strongly_accumulating(lc, mvf, dual, fwd, bwd; details=true)
        mvf0 = create_mvf_hull(lc, fwd)
        _, _, rounds = ConleyDynamics.strong_mvf_reference(lc, fwd, bwd)
        out(@sprintf("strongly accumulating multivector field: %d nontrivial multivectors \
                     (accumulating: %d), %d nontrivial dual multivectors; exit cells %d, \
                     entrance cells %d; %d couplings; rounds of the iteration K = %d; all \
                     conditions verified: %s; disconnected multivectors: %d (%.0f s)\n",
                     length(mvf), length(mvf0), length(dual), length(sinfo["exit cells"]),
                     length(sinfo["entrance cells"]), sinfo["couplings"], rounds, ok,
                     length(rep["disconnected"]), tmvf))
        mvf0 = nothing
        if cfg.nontransverse

            # Direct comparison with the standard edge test on the same
            # triangulation: transitions, multivector field, and dual field

            t1 = time()
            fwdS = planar_transitions(lc, coords, vf)
            bwdS = planar_transitions(lc, coords, z -> -vf(z))
            mvfS, dualS = create_strong_mvf(lc, fwdS, bwdS)
            samesets(A, B) = Set(sort.(A)) == Set(sort.(B))
            ndiff(A, B) = count(k -> sort(A[k]) != sort(B[k]), eachindex(A))
            out(@sprintf("comparison with the standard edge test on the same triangulation: \
                         cells with different forward transitions: %d, with different \
                         backward transitions: %d, multivector field identical: %s, dual \
                         multivector field identical: %s (%.0f s)\n",
                         ndiff(fwd, fwdS), ndiff(bwd, bwdS), samesets(mvf, mvfS),
                         samesets(dual, dualS), time() - t1))
            fwdS = bwdS = mvfS = dualS = nothing
        end
    else
        mvf = create_planar_mvf(lc, coords, vf; nontransverse=cfg.nontransverse)
        tmvf = time() - t0
    end

    # Add the singletons, and find the multivector of every triangle

    cell2mv = zeros(Int, lc.ncells)
    for (k, V) in enumerate(mvf), c in V
        cell2mv[c] = k
    end
    for c in 1:lc.ncells
        if cell2mv[c] == 0
            push!(mvf, [c])
            cell2mv[c] = length(mvf)
        end
    end
    ntri = [count(c -> lc.dimensions[c] == 2, V) for V in mvf]
    tri2mv = [cell2mv[tcell[k]] for k in 1:ntris(m)]
    Lc = Locator(m)
    eqmv = tri2mv[locate(Lc, blk.seed)]
    out(@sprintf("multivector field: %d cells, %d multivectors (with one triangle: %d, \
                 with two: %d, more: %d); largest %s triangles; the equilibrium's: %d \
                 triangles (%.0f s)\n",
                 lc.ncells, length(mvf), count(==(1), ntri), count(==(2), ntri),
                 count(>(2), ntri), string(sort(ntri; rev=true)[1:min(5, end)]), ntri[eqmv],
                 tmvf))
    if length(mvf) > 1
        out(@sprintf("  largest multivector other than the equilibrium's: %d triangles\n",
                     maximum(ntri[k] for k in eachindex(ntri) if k != eqmv)))
    end

    # The Morse sets, their Conley indices, and the Hasse diagram

    t0 = time()
    ms, hasse = morse_sets(lc, [V for V in mvf if length(V) > 1]; poset=true)
    ci = [conley_index(lc, M) for M in ms]
    tmorse = time() - t0
    cell2ms = zeros(Int, lc.ncells)
    for (k, M) in enumerate(ms), c in M
        cell2ms[c] = k
    end
    trims = [cell2ms[tcell[k]] for k in 1:ntris(m)]
    function msat(x)
        k = locate(Lc, x)
        return k == 0 ? -1 : trims[k]
    end
    kEq = msat(blk.seed)
    out(@sprintf("Morse sets: %d (%.0f s)\n", length(ms), tmorse))
    for (k, M) in enumerate(ms)
        ks = findall(==(k), trims)
        what = String[]
        kEq == k && push!(what, "equilibrium")
        nc = count(z -> msat(z) == k, blk.Z)
        if nc > 0
            push!(what, @sprintf("limit cycle (%d of %d points)", nc, length(blk.Z)))
        end
        rad = [norm(tri_centroid(m, t) - blk.seed) for t in ks]
        dZ = maximum(minimum(norm(tri_centroid(m, t) - z) for z in blk.Z) for t in ks)
        out(@sprintf("  %d: %d triangles, %d cells, Conley index over GF(2) %s; distance \
                     from the equilibrium %.3f to %.3f, largest distance from the limit \
                     cycle %.3f%s\n",
                     k, length(ks), length(M), join(ci[k], ","), minimum(rad), maximum(rad),
                     dZ, isempty(what) ? "" : "; contains the " * join(what, " and the ")))
    end
    for k in eachindex(ms), l in eachindex(ms)
        hasse[l, k] && out("  connection: Morse set $k -> Morse set $l\n")
    end
    kU = argmax([count(z -> msat(z) == k, blk.Z) for k in eachindex(ms)])
    res = (m=m, tri2mv=tri2mv, ntri=ntri, eqmv=eqmv, trims=trims, conley=ci, kEq=kEq, kU=kU,
           Ctri4=Int[], tmvf=tmvf, tmorse=tmorse)
    proof || return res

    # (L): The Lefschetz homology of U over the rationals, and its mouth

    t0 = time()
    U = ms[kU]
    lcQ, _, _, _ = to_complex(m; p=0)
    @assert lcQ.labels == lc.labels
    hQ = conley_index(lcQ, U)
    lcQ = nothing
    GC.gc()
    out(@sprintf("(L): Lefschetz homology over Q of the Morse set %d of the limit cycle: %s; \
                 |mo U| = %d\n",
                 kU, join(hQ, ","), length(setdiff(lefschetz_closure(lc, U), U))))

    # The multivectors C of U, the multivector digraph, and the edges of the
    # digraph restricted to C which turn backward, i.e., counterclockwise

    P2 = zeros(2, lc.ncells)
    for v in 1:nverts(m)
        P2[:, vcell[v]] = m.P[:, v]
    end
    coords = [P2[:, c] for c in 1:lc.ncells]    # vertex coordinates, indexed by cell
    dg, c2mv, mouths = mvf_digraph(lc, mvf)
    C = sort(unique(c2mv[U]))
    @assert sort(reduce(vcat, mvf[C])) == sort(U)
    nback = 0
    ntot = 0
    function bc(V)
        a = lefschetz_skeleton(lc, mvf[V], 0)
        return vec(sum(P2[:, a]; dims=2)) / length(a) - blk.seed
    end
    Cset = Set(C)
    for v in C, w in dg[v]
        w in Cset || continue
        a = bc(v)
        b = bc(w)
        ntot += 1
        nback += (cross2(a, b) > 0)    # the flow turns clockwise
    end
    out(@sprintf("C: %d multivectors (largest %d triangles); %d edges of G_C, %d (%.1f%%) of \
                 them turn counterclockwise, i.e., backward\n",
                 length(C), maximum(ntri[v] for v in C), ntot, nback, 100nback / ntot))

    # (C1)-(C4) for the angular partitions

    Ctri4 = zeros(Int, ntris(m))
    for p in (3, 4, 6, 8)
        lab = cyclic_partition_angular(lc, coords, mvf, C, p; center=blk.seed, clockwise=true)
        r = check_cyclic_conditions(lc, mvf, C, lab, p; out=dg, mouths=mouths)
        out(@sprintf("  angular partition, p = %d: sizes %s; (C2) %s, (C3) %s, (C4) %s%s\n",
                     p, string(r.sizes), r.C2, r.C3, r.C4,
                     r.C4 ? "" : " (failing start multivectors per C_i: " *
                                 string(r.fails) * ")"))
        if p == 4
            pos = Dict(v => i for (i, v) in enumerate(C))
            for k in 1:ntris(m)
                i = get(pos, tri2mv[k], 0)
                if i > 0
                    Ctri4[k] = lab[i]
                end
            end
        end
    end

    # (D): A linear Lyapunov function on every brick

    vD, _ = check_brick_lyapunov(lc, coords, mvf, C, vf; method=:mean)
    wD, nD = minimum(vD), count(<=(0), vD)
    out(@sprintf("(D): linear Lyapunov function on every brick: smallest v.f/|f| over all \
                 samples %.4f; failing multivectors: %d\n", wD, nD))
    out(@sprintf("verification of (L), (C1)-(C4), (D): %.0f s\n", time() - t0))
    return merge(res, (Ctri4=Ctri4, hQ=hQ))
end

"""
    vdp2d_export(dir, blk, an, cfg)

Export the discretization as plain text files in the folder `dir`.

The files contain the vertices, the triangles, the boundary loop, the
firewalls, the dams, and the Morse set of every triangle, and `README.txt`
describes them.
"""
function vdp2d_export(dir, blk, an, cfg)
    #
    # A plain text export of the discretization
    #

    mkpath(dir)
    m = blk.m
    writedlm(joinpath(dir, "vertices.txt"), permutedims(m.P))
    writedlm(joinpath(dir, "triangles.txt"), permutedims(m.T))
    writedlm(joinpath(dir, "boundary_loop.txt"), blk.bloop)
    for (i, (P, side, a)) in enumerate(blk.polys)
        writedlm(joinpath(dir, @sprintf("firewall%d_%s_alpha%+g.txt", i, side, a)),
                 permutedims(reduce(hcat, P)))
    end
    for (i, (D, side, b)) in enumerate(blk.dams)
        writedlm(joinpath(dir, @sprintf("dam%d_beta%+.4f.txt", i, b)),
                 permutedims(reduce(hcat, D)))
    end
    writedlm(joinpath(dir, "triangle_morse_set.txt"), an.trims)

    # The description of the files

    task = replace(basename(normpath(dir)), "export_" => "")
    if cfg.strong
        field = "the finest strongly accumulating multivector field (create_strong_mvf)"
    else
        field = "the accumulating multivector field (create_planar_mvf)"
    end
    conley = join(["  Morse set $k: $(join(an.conley[k], ","))" for k in eachindex(an.conley)],
                  "\n")
    open(joinpath(dir, "README.txt"), "w") do f
        println(f, """Van der Pol discretization of Section 2.2 (vdp2d_simulations.jl, task $task)
Vector field: x' = y, y' = mu (1 - x^2) y - x with mu = $(cfg.mu).
X = inside of the periodic orbit of f_alpha = R_alpha f with alpha = $(cfg.eout) through the ray
{y = 0, x > 0}. The vector field f crosses the boundary inward, i.e., every boundary point is a
strong entrance point.
vertices.txt           : nv x 2 coordinates
triangles.txt          : nt x 3 vertex indices (1-based, counterclockwise)
boundary_loop.txt      : boundary vertices of X, counterclockwise (1-based)
firewall*.txt          : vertices of the firewalls (closed polygons, unions of mesh edges)
dam*.txt               : vertices of the dams (open polylines, unions of mesh edges)
triangle_morse_set.txt : Morse set of every triangle (0 = none) for
                         $field
Conley indices of the Morse sets over GF(2):
$conley""")
    end
end
