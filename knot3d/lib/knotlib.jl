# Shared tools for the knot study: knot geometry, equilibria, TetGen domains,
# and the analysis of the flow-induced multivector field.
using LinearAlgebra, ForwardDiff, Printf, Graphs
using TetGen, ConleyDynamics
include(joinpath(@__DIR__, "..", "model", "knot_model.jl"))

##############################  geometry  ##############################

"Point of the knot for the parameter phi in [0, 2pi)."
function knot_point(phi; R=KR, L=KL)
    KB != 0 && return knot_point_beta(phi; R=R, L=L)
    # w = rho^q e^{i q phi}, u = rho^p e^{i p phi} (p = KP = 2, q = KQ)
    c = cos(KQ*phi); rho = 1.2
    for _ in 1:60
        h = rho^4 - c*rho^KQ - R^2; dh = 4rho^3 - KQ*c*rho^(KQ-1)
        rho -= h/dh
    end
    return [rho^2*cos(2phi), rho^2*sin(2phi), rho^KQ*sin(KQ*phi)/L]
end

"Project p onto {F = 0} by Gauss-Newton with minimum-norm steps (generic in the element type)."
function _project_F0(p; iters=4)
    G(q) = collect(knot_F(q))
    for _ in 1:iters
        J = ForwardDiff.jacobian(G, p); p = p - J' * ((J * J') \ G(p))
    end
    return p
end

const _BETA_CURVE = Ref{Any}(nothing)
"""
Trace the closed curve {F = 0} of the beta variant along gradF1 x gradF2 (arclength steps h with projection
onto F = 0), starting on the positive x-axis side. Returns Fourier coefficients (modes -M..M) of the curve as a
function of the arclength fraction in [0, 1), and the length.
"""
function _trace_beta_curve(; h=1e-3, M=400)
    # start: a point of {F = 0} found by projecting (1, 0.5, 0) (any point near the curve would do)
    p = _project_F0([1.0, 0.5, 0.0]; iters=60)
    dir(q) = (r = knot_parts(q...); normalize(cross([r[3], r[4], r[5]], [r[6], r[7], r[8]])))
    P = [p]; len = 0.0
    while true
        k1 = dir(p); k2 = dir(p + h/2*k1); k3 = dir(p + h/2*k2); k4 = dir(p + h*k3)
        q = _project_F0(p + h/6*(k1 + 2k2 + 2k3 + k4); iters=2)
        len += norm(q - p); p = q
        (len > 1 && norm(p - P[1]) < 0.6h) && break
        push!(P, p); len > 100 && error("curve tracing did not close")
    end
    len += norm(P[1] - P[end])
    # resample at equal arclength
    cum = [0.0; cumsum([norm(P[mod1(k+1, length(P))] - P[k]) for k in 1:length(P)])]
    N = 4096; S = [len*(j-1)/N for j in 1:N]; Q = Vector{Vector{Float64}}(undef, N)
    k = 1
    for j in 1:N
        while cum[k+1] < S[j]; k += 1; end
        tt = (S[j] - cum[k]) / (cum[k+1] - cum[k])
        Q[j] = (1 - tt)*P[k] + tt*P[mod1(k+1, length(P))]
    end
    coef = [sum(Q[j] .* cis(-2pi*m*(j-1)/N) for j in 1:N) / N for m in -M:M]
    return (coef=coef, M=M, len=len)
end

"Point of the beta-variant curve for phi in [0, 2pi) (arclength fraction phi/2pi), projected onto {F = 0}."
function knot_point_beta(phi; R=KR, L=KL)
    _BETA_CURVE[] === nothing && (_BETA_CURVE[] = _trace_beta_curve())
    c = _BETA_CURVE[]
    x = real(sum(c.coef[m + c.M + 1] .* cis(m*phi) for m in -c.M:c.M))
    return _project_F0(x; iters=3)
end

knot_tangent(phi) = ForwardDiff.derivative(knot_point, phi)

"Closed polygon of n knot points (first point not repeated)."
knot_polygon(n) = [knot_point(2pi*(k-1)/n) for k in 1:n]

"Rotation-minimizing frame along the knot, with the holonomy removed."
function knot_frame(n)
    P = knot_polygon(n)
    Tg = [normalize(knot_tangent(2pi*(k-1)/n)) for k in 1:n]
    a = [0.0, 0.0, 1.0]; N1 = Vector{Vector{Float64}}(undef, n)
    N1[1] = normalize(a - dot(a, Tg[1])*Tg[1])
    for k in 2:n
        v = N1[k-1] - dot(N1[k-1], Tg[k])*Tg[k]
        N1[k] = normalize(v)
    end
    # holonomy angle between transported N1[n] -> 1 and N1[1]
    v = N1[n] - dot(N1[n], Tg[1])*Tg[1]; v = normalize(v)
    ang = atan(dot(cross(v, N1[1]), Tg[1]), dot(v, N1[1]))
    N1r = similar(N1); N2r = similar(N1)
    for k in 1:n
        th = ang*(k-1)/n
        b = cross(Tg[k], N1[k])
        N1r[k] = cos(th)*N1[k] + sin(th)*b
        N2r[k] = cross(Tg[k], N1r[k])
    end
    return P, Tg, N1r, N2r
end

"Closed tube of radius r around the knot (nu sections, nv points per section)."
function knot_tube(r, nu, nv)
    P, Tg, N1, N2 = knot_frame(nu)
    V = Vector{Vector{Float64}}(); Tr = Vector{Vector{Int}}()
    for i in 0:nu-1, j in 0:nv-1
        th = 2pi*j/nv
        push!(V, P[i+1] + r*(cos(th)*N1[i+1] + sin(th)*N2[i+1]))
    end
    id(i, j) = 1 + mod(j, nv) + mod(i, nu)*nv
    for i in 0:nu-1, j in 0:nv-1
        push!(Tr, [id(i,j), id(i+1,j), id(i+1,j+1)])
        push!(Tr, [id(i,j), id(i+1,j+1), id(i,j+1)])
    end
    return V, Tr
end

##############################  equilibria  ##############################

knot_J(p) = ForwardDiff.jacobian(knot_vf, p)

function _newton(p)
    for _ in 1:60
        fp = knot_vf(p); norm(fp) < 1e-13 && return p, true
        p = p - knot_J(p) \ fp
        (norm(p) > 10 || any(isnan, p)) && return p, false
    end
    return p, norm(knot_vf(p)) < 1e-10
end

"The equilibria off the orbit (7 for the trefoil, 3 for (2,1)), sorted by Morse index (rows: point, index)."
function knot_equilibria()
    if KQ == 1 && KVARIANT != ""
        # (2,1) variant: Newton from a 13^3 grid in [-2.2,2.2]^3, keep the equilibria off {F = 0}
        g = range(-2.2, 2.2, length=13); seeds = Vector{Vector{Float64}}()
        for x in g, y in g, z in g
            p, ok = _newton([x, y, z])
            (ok && sqrt(2knot_V(p)) > 1e-3) || continue
            any(q -> norm(q - p) < 1e-6, seeds) || push!(seeds, p)
        end
    elseif KQ == 1
        # (2,1) curve at R = 1, L = 2: three equilibria on the x-axis (analysis/torus21_prelim.jl)
        seeds = [[-0.8376, 0.0, 0.0], [-0.2696, 0.0, 0.0], [1.1072, 0.0, 0.0]]
    else
        a1 = 0.693; a2 = 1.443
        seeds = [[0.0,0,0]]
        for k in 0:2
            th = 2pi*k/3
            push!(seeds, [-a1*cos(th), -a1*sin(th), 0.0])
            push!(seeds, [a2*cos(th), a2*sin(th), 0.0])
        end
    end
    eqs = [first(_newton(s)) for s in seeds]
    idx = [count(e -> real(e) > 0, eigvals(knot_J(p))) for p in eqs]
    perm = sortperm(collect(zip(idx, [knot_V(p) for p in eqs])))
    return eqs[perm], idx[perm]
end

##############################  meshing  ##############################

"""
Build the TetGen mesh of the cube [-a,a]^3.
  balls: list of (center, radius, maxvol) refinement balls
  tube:  nothing or (radius, maxvol, nu, nv) refinement tube around the knot
"""
function knot_mesh(; a=2.5, maxvol=0.01, balls=[], tube=nothing, minratio=1.414,
                   nodes=Vector{Vector{Float64}}())
    dom = tetgen_domain_box([-a,-a,-a], [a,a,a])
    attr = 1
    if !isnothing(tube)
        r, mv, nu, nv = tube
        V, T = knot_tube(r, nu, nv)
        dom = tetgen_domain_add_surface(dom, V, T; region=(attr, mv)); attr += 1
    end
    for (c, r, mv) in balls
        V, T = trisurface_sphere(c, r, 2)
        dom = tetgen_domain_add_surface(dom, V, T; region=(attr, mv)); attr += 1
    end
    isempty(nodes) || (dom = tetgen_domain_add_nodes(dom, nodes))
    res = tetgen_mesh(dom; maxvolume=maxvol, minratio=minratio)
    return res, tetgen_to_simplicial(res)
end

##############################  analysis  ##############################

"Barycentric containment test of point q in tetrahedron with vertices P."
function _in_tet(q, P; tol=1e-12)
    A = hcat(P[2]-P[1], P[3]-P[1], P[4]-P[1])
    l = A \ (q - P[1])
    return all(l .>= -tol) && (sum(l) <= 1 + tol)
end

"Indices of the tetrahedra containing the points qs (0 if none)."
function locate_points(ec, qs)
    tets = findall(==(3), ec.dimensions)
    out = zeros(Int, length(qs))
    Threads.@threads for i in eachindex(qs)
        q = qs[i]
        for t in tets
            P = ec.coords[t]
            all(minimum(p[k] for p in P) <= q[k] <= maximum(p[k] for p in P) for k in 1:3) || continue
            if _in_tet(q, P)
                out[i] = t; break
            end
        end
    end
    return out
end

"""
Flow-induced mvf + Morse sets + Conley indices; returns a NamedTuple and
prints a report to io. With strong=true, the finest strongly accumulating
multivector field (create_strong_mvf, forward and backward transitions with
the same npts samples) is used instead of the accumulating one.
"""
function knot_analyze(ec; io=stdout, nknot=400, eqs=nothing, idx=nothing, fast=true,
                      strong=false, npts=3)
    if eqs === nothing
        eqs, idx = knot_equilibria()
    end
    ntet = count(==(3), ec.dimensions)
    @printf(io, "complex: %d cells, %d tetrahedra\n", ec.ncells, ntet)
    t0 = time()
    dual = nothing
    if strong
        fwd = spatial_transitions(ec, knot_vf64; npts=npts)
        bwd = spatial_transitions(ec, z -> -knot_vf64(z); npts=npts)
        tt = time()
        mvf, dual, sinfo = create_strong_mvf(ec, fwd, bwd; details=true)
        tstrong = time() - tt
        isempty(sinfo["exit cells"]) || error("the domain has exit cells")
        ok, rep = mvf_is_strongly_accumulating(ec, mvf, dual, fwd, bwd; details=true)
        nacc = length(create_mvf_hull(ec, fwd))
        _, _, rounds = ConleyDynamics.strong_mvf_reference(ec, fwd, bwd)
        @printf(io, "strongly accumulating mvf (npts = %d): %d multivectors (accumulating: %d), %d dual multivectors; exit cells %d, entrance cells %d; %d couplings; rounds K = %d; all conditions verified: %s; disconnected multivectors: %d (transitions %.1f s, strong mvf %.1f s)\n",
                npts, length(mvf), nacc, length(dual), length(sinfo["exit cells"]), length(sinfo["entrance cells"]),
                sinfo["couplings"], rounds, ok, length(rep["disconnected"]), tt - t0, tstrong)
    elseif npts != 3
        mvf = create_spatial_mvf(ec, knot_vf64; npts=npts)
    else
        # fast=true: worklist hull (fast_spatial_mvf, identical result, see analysis/test_fast_hull.jl)
        mvf = fast ? fast_spatial_mvf(ec, knot_vf64) : create_spatial_mvf(ec, knot_vf64)
    end
    t1 = time()
    lens = [count(c -> ec.dimensions[c] == 3, mv) for mv in mvf]
    @printf(io, "mvf: %d multivectors, max tets per mv %d (%.1f s)\n",
            length(mvf), maximum(lens), t1-t0)
    ms = morse_sets(ec, mvf)
    t2 = time()
    ci = [conley_index(ec, m) for m in ms]
    t3 = time()
    @printf(io, "Morse sets: %d (%.1f s), Conley indices (%.1f s)\n",
            length(ms), t2-t1, t3-t2)
    cell2ms = zeros(Int, ec.ncells)
    for (k, m) in enumerate(ms), c in m
        cell2ms[c] = k
    end
    cell2mv = zeros(Int, ec.ncells)
    for (k, m) in enumerate(mvf), c in m
        cell2mv[c] = k
    end
    teq = locate_points(ec, eqs)
    kpts = [knot_point(2pi*(k-1)/nknot) for k in 1:nknot]
    tkn = locate_points(ec, kpts)
    kms = [t == 0 ? -1 : cell2ms[t] for t in tkn]
    for (k, m) in enumerate(ms)
        nt = count(c -> ec.dimensions[c] == 3, m)
        eqin = [i for i in eachindex(eqs) if teq[i] > 0 && cell2ms[teq[i]] == k]
        nk = count(==(k), kms)
        @printf(io, "  M%-3d tets=%-7d CI=%-14s eqs=%-12s (index %s) knot pts %d/%d\n",
                k, nt, string(ci[k]), string(eqin), string(idx[eqin]), nk, nknot)
    end
    @printf(io, "  knot points outside all Morse sets: %d/%d\n", count(==(0), kms), nknot)
    for i in eachindex(eqs)
        mv = cell2mv[teq[i]]
        @printf(io, "  eq %d (index %d): Morse set %d, its mv has %d tets\n",
                i, idx[i], cell2ms[teq[i]], lens[mv])
    end
    return (mvf=mvf, ms=ms, ci=ci, cell2ms=cell2ms, cell2mv=cell2mv,
            teq=teq, kms=kms, eqs=eqs, idx=idx, dual=dual)
end

##############################  saddle blocks  ##############################

"""
Real eigen-basis Q (columns, unit length) of the linearization at an
equilibrium p: column 1 = the one-dimensional direction (unstable for Morse
index 1, stable for Morse index 2), columns 2:3 = the complementary plane
(real and imaginary part for a complex pair).
"""
function block_basis(p)
    A = knot_J(p); E = eigen(A); λ = E.values; Vv = E.vectors
    nun = count(e -> real(e) > 0, λ)
    one = nun == 1 ? findfirst(e -> real(e) > 0, λ) : findfirst(e -> real(e) < 0, λ)
    v1 = normalize(real.(Vv[:, one]))
    rest = setdiff(1:3, [one])
    if abs(imag(λ[rest[1]])) > 1e-12
        v2 = real.(Vv[:, rest[1]]); v3 = imag.(Vv[:, rest[1]])
    else
        v2 = real.(Vv[:, rest[1]]); v3 = real.(Vv[:, rest[2]])
    end
    v2 = normalize(v2); v3 = normalize(v3)
    return hcat(v1, v2, v3), nun
end

"""
Cylinder block {|xi1| <= a, xi2^2 + xi3^2 <= b^2} with x = p + Q xi.
Returns a closed oriented triangulated surface (V, T): two caps (polar grids
with nr rings) and the side (nz intervals), nth points around.
"""
function block_surface(p, Q, a, b; nth=24, nr=4, nz=8)
    V = Vector{Vector{Float64}}(); T = Vector{Vector{Int}}()
    X(x1, r, th) = p + Q*[x1, r*cos(th), r*sin(th)]
    # side rings j = 0..nz at xi1 = -a + 2a j/nz
    side = zeros(Int, nz+1, nth)
    for j in 0:nz, k in 1:nth
        push!(V, X(-a + 2a*j/nz, b, 2pi*(k-1)/nth)); side[j+1, k] = length(V)
    end
    for j in 1:nz, k in 1:nth
        k2 = mod1(k+1, nth)
        push!(T, [side[j,k], side[j,k2], side[j+1,k2]])
        push!(T, [side[j,k], side[j+1,k2], side[j+1,k]])
    end
    # caps: rings at radius b*i/nr, i = 1..nr-1, center point; ring nr = side ring
    for (x1, ring) in ((-a, side[1, :]), (a, side[nz+1, :]))
        push!(V, X(x1, 0.0, 0.0)); c = length(V)
        rings = Vector{Vector{Int}}()
        for i in 1:nr-1
            r = Int[]
            for k in 1:nth
                push!(V, X(x1, b*i/nr, 2pi*(k-1)/nth)); push!(r, length(V))
            end
            push!(rings, r)
        end
        push!(rings, collect(ring))
        flip = x1 > 0
        for k in 1:nth
            k2 = mod1(k+1, nth)
            t = [c, rings[1][k], rings[1][k2]]
            push!(T, flip ? t : reverse(t))
        end
        for i in 1:nr-1, k in 1:nth
            k2 = mod1(k+1, nth); r0 = rings[i]; r1 = rings[i+1]
            t1 = [r0[k], r1[k], r1[k2]]; t2 = [r0[k], r1[k2], r0[k2]]
            push!(T, flip ? t1 : reverse(t1)); push!(T, flip ? t2 : reverse(t2))
        end
    end
    return V, T
end

"""
Continuous transversality margins of the cylinder block: cosines of the angle
between f and the outward normal on caps and side (exit > 0, entrance < 0).
Returns (capmin, sidemax) for index 1 (caps exit, side entrance), or
(sidemin, capmax) for index 2. Positive first / negative second = transverse.
"""
function block_margins(p, Q, a, b; n=40)
    Qi = inv(Q)
    caps = Float64[]; sides = Float64[]
    for s in (-1, 1), i in 0:n, k in 0:2n
        r = b*i/n; th = 2pi*k/(2n)
        x = p + Q*[s*a, r*cos(th), r*sin(th)]
        nv = normalize(Qi' * [s, 0, 0]); fx = knot_vf(x)
        push!(caps, dot(fx, nv)/norm(fx))
    end
    for i in 0:n, k in 0:2n
        x1 = -a + 2a*i/n; th = 2pi*k/(2n)
        x = p + Q*[x1, b*cos(th), b*sin(th)]
        nv = normalize(Qi' * [0, cos(th), sin(th)]); fx = knot_vf(x)
        push!(sides, dot(fx, nv)/norm(fx))
    end
    return caps, sides
end

##############################  knot tube  ##############################

"Solve F(P + w1 N1 + w2 N2) = target by damped Newton, starting at w."
function _tube_solve(P, N1, N2, target, w)
    G(w) = collect(knot_F(P + w[1]*N1 + w[2]*N2))
    for _ in 1:60
        r = G(w) - target
        norm(r) < 1e-13 && break
        dw = ForwardDiff.jacobian(G, w) \ r
        s = 1.0
        while norm(G(w - s*dw) - target) > norm(r) && s > 1e-4; s /= 2; end
        w = w - s*dw
    end
    return w
end

"""
Level-set tube {|F| = eps}: vertex (i, j) is the point in the normal plane
of knot_point(2pi i/nu) with F = eps e^{2 pi i j/nv}. Returns (V, T),
consistently oriented (outward normals, i.e. along grad V).
"""
function knot_level_tube(eps, nu, nv)
    P, Tg, N1, N2 = knot_frame(nu)
    W = [zeros(2) for _ in 1:nu, _ in 1:nv]
    Threads.@threads for i in 1:nu
        for j in 1:nv
            th = 2pi*(j-1)/nv; w = [0.0, 0.0]
            for e in range(eps/6, eps, length=6)
                w = _tube_solve(P[i], N1[i], N2[i], [e*cos(th), e*sin(th)], w)
            end
            W[i, j] = w
        end
    end
    V = [P[i] + W[i,j][1]*N1[i] + W[i,j][2]*N2[i] for j in 1:nv for i in 1:nu]
    id(i, j) = 1 + mod(i-1, nu) + mod(j-1, nv)*nu
    T = Vector{Vector{Int}}()
    for i in 1:nu, j in 1:nv
        push!(T, [id(i,j), id(i+1,j), id(i+1,j+1)])
        push!(T, [id(i,j), id(i+1,j+1), id(i,j+1)])
    end
    # orient outward: normal should point along grad V
    t = T[1]; n = cross(V[t[2]]-V[t[1]], V[t[3]]-V[t[1]])
    g = ForwardDiff.gradient(knot_V, (V[t[1]]+V[t[2]]+V[t[3]])/3)
    if dot(n, g) < 0
        T = [reverse(t) for t in T]
    end
    return V, T
end

"""
Discrete transversality of a triangulated surface: for every triangle the
min and max over sample points (barycentric grid of order m, including
vertices and edges) of cos(f, n_T), with n_T the unit triangle normal.
"""
function surface_margins(V, T; m=4)
    mins = zeros(length(T)); maxs = zeros(length(T))
    Threads.@threads for k in eachindex(T)
        a, b, c = V[T[k][1]], V[T[k][2]], V[T[k][3]]
        n = normalize(cross(b - a, c - a))
        lo = Inf; hi = -Inf
        for i in 0:m, j in 0:m-i
            q = a + (i/m)*(b - a) + (j/m)*(c - a)
            fq = knot_vf(q); v = dot(fq, n)/norm(fq)
            lo = min(lo, v); hi = max(hi, v)
        end
        mins[k] = lo; maxs[k] = hi
    end
    return mins, maxs
end

##############################  barrier domain  ##############################

const BLOCK_SIZES = Dict(:index1 => (0.04, 0.10), :origin => (0.15, 0.15), :outer2 => (0.02, 0.08))

"""
TetDomain: cube [-2.5,2.5]^3 with the level-set tube (region 1, maxvol tubevol)
and the 7 cylinder blocks (regions 2..8, maxvol blockvol). The remaining part
of the cube gets attribute 9 from TetGen. Also returns a log of the
discrete margins.
"""
function knot_barrier_domain(eqs; eps=0.5, nu=800, nv=32, tubevol=-1.0,
                             blockvol=2e-5, nth=48, sizes=BLOCK_SIZES, blocks=true,
                             ballr=0.15)
    lines = String[]
    dom = tetgen_domain_box([-2.5,-2.5,-2.5], [2.5,2.5,2.5])
    Vt, Tt = knot_level_tube(eps, nu, nv)
    _, maxs = surface_margins(Vt, Tt)
    push!(lines, @sprintf("tube eps=%.2f nu=%d nv=%d: %d triangles, max cos(f,n) = %.4f",
                          eps, nu, nv, length(Tt), maximum(maxs)))
    dom = tetgen_domain_add_surface(dom, Vt, Tt; region=(1, tubevol))
    for (i, p) in enumerate(eqs)
        if !blocks
            # refinement ball only (its surface is NOT a barrier)
            Vb, Tb = trisurface_sphere(p, ballr, 2)
            dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(i+1, blockvol))
            push!(lines, @sprintf("ball %d: radius %.2f, maxvol %.1e", i, ballr, blockvol))
            continue
        end
        Q, nun = block_basis(p)
        a, b = nun == 1 ? sizes[:index1] : (norm(p) < 1e-8 ? sizes[:origin] : sizes[:outer2])
        Vb, Tb = block_surface(p, Q, a, b; nth=nth, nr=max(3, round(Int, nth/8)),
                               nz=max(4, round(Int, nth*a/b/3)))
        mn, mx = surface_margins(Vb, Tb)
        bad = count(k -> mn[k] < 0 < mx[k], eachindex(Tb))
        push!(lines, @sprintf("block %d (index %d) a=%.2f b=%.2f: %d tris, mixed %d, min |cos| %.3f",
                              i, nun, a, b, length(Tb), bad, minimum(max.(mn, -mx))))
        dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(i+1, blockvol))
    end
    return dom, lines
end

"Region attribute of every cell of ec (0 for cells of dimension < 3)."
function tet_attributes(res, ec)
    labels = ConleyDynamics._tetgen_point_labels(res)
    tetattr = zeros(Int, ec.ncells)
    for (t, at) in zip(res.tetrahedra, res.tetattributes)
        tetattr[ec.indices[join(sort(labels[t]))]] = at
    end
    return tetattr
end

##############################  theta-sectioned tube  ##############################

e_r(th) = [cos(th), sin(th), 0.0]
const E_Z = [0.0, 0.0, 1.0]

"""
Level-set tube {|F| = eps} with sections in the half-planes {theta = 2 phi_i},
phi_i = 2 pi (i-1)/nu: vertex (i, j) solves F = eps e^{2 pi i j/nv} in the
half-plane through knot_point(phi_i). Since the knot is theta-monotone, the
tube meets every half-plane {theta = 2 phi_i} exactly in the section rings.
Returns (V, T, rings) where rings[i] are the vertex indices of section i.
"""
function _ring_point(P, th, eps, ps)
    w = [0.0, 0.0]
    for e in range(eps/6, eps, length=6)
        w = _tube_solve(P, e_r(th), E_Z, [e*cos(ps), e*sin(ps)], w)
    end
    return w
end

function knot_theta_tube(eps, nu, nv; arclength=false, nfine=8nv)
    W = [zeros(2) for _ in 1:nu, _ in 1:nv]
    P = [knot_point(2pi*(i-1)/nu) for i in 1:nu]
    Threads.@threads for i in 1:nu
        th = 4pi*(i-1)/nu
        if arclength
            # fine ring, then nv points equidistributed in arc length; the
            # first point stays at arg F = 0 so that sections match up
            pf = [2pi*(j-1)/nfine for j in 1:nfine+1]
            wf = [_ring_point(P[i], th, eps, ps) for ps in pf]
            s = cumsum([0.0; [norm(wf[j+1] - wf[j]) for j in 1:nfine]])
            for j in 1:nv
                st = s[end]*(j-1)/nv
                k = clamp(searchsortedlast(s, st), 1, nfine)
                ps = pf[k] + (pf[k+1] - pf[k])*(st - s[k])/(s[k+1] - s[k])
                W[i, j] = _ring_point(P[i], th, eps, ps)
            end
        else
            for j in 1:nv
                W[i, j] = _ring_point(P[i], th, eps, 2pi*(j-1)/nv)
            end
        end
    end
    V = [P[i] + W[i,j][1]*e_r(4pi*(i-1)/nu) + W[i,j][2]*E_Z for j in 1:nv for i in 1:nu]
    id(i, j) = 1 + mod(i-1, nu) + mod(j-1, nv)*nu
    T = Vector{Vector{Int}}()
    for i in 1:nu, j in 1:nv
        push!(T, [id(i,j), id(i+1,j), id(i+1,j+1)])
        push!(T, [id(i,j), id(i+1,j+1), id(i,j+1)])
    end
    t = T[1]; n = cross(V[t[2]]-V[t[1]], V[t[3]]-V[t[1]])
    g = ForwardDiff.gradient(knot_V, (V[t[1]]+V[t[2]]+V[t[3]])/3)
    dot(n, g) < 0 && (T = [reverse(t) for t in T])
    rings = [[id(i, j) for j in 1:nv] for i in 1:nu]
    return V, T, rings
end

##############################  meridional (azimuthal) dams  ##############################

"""
Dam annulus in the half-plane of tube section i: points with F = rho e^{i psi_j},
rho from eps (the tube ring, vertices taken from V) to c in m steps.
Returns (Vd, Td) with the ring vertices identical to V[rings[i]].
"""
function knot_dam(V, rings, i, nu, nv, eps, c; m=8)
    P = knot_point(2pi*(i-1)/nu); th = 4pi*(i-1)/nu
    Vd = [copy(V[k]) for k in rings[i]]          # k = 0 layer
    W = [ (Vd[j] - P)  for j in 1:nv ]
    w = [[dot(W[j], e_r(th)), W[j][3]] for j in 1:nv]
    idx = zeros(Int, m+1, nv); idx[1, :] = 1:nv
    for k in 1:m
        rho = eps + (c - eps)*k/m
        for j in 1:nv
            ps = 2pi*(j-1)/nv
            for e in range(eps + (c-eps)*(k-1)/m, rho, length=4)[2:end]
                w[j] = _tube_solve(P, e_r(th), E_Z, [e*cos(ps), e*sin(ps)], w[j])
            end
            push!(Vd, P + w[j][1]*e_r(th) + w[j][2]*E_Z); idx[k+1, j] = length(Vd)
        end
    end
    Td = Vector{Vector{Int}}()
    for k in 1:m, j in 1:nv
        j2 = mod1(j+1, nv)
        push!(Td, [idx[k,j], idx[k+1,j], idx[k+1,j2]])
        push!(Td, [idx[k,j], idx[k+1,j2], idx[k,j2]])
    end
    return Vd, Td
end

"""
Domain v2: cube, theta-sectioned tube (region 1), dams in the half-planes
of the sections `damsecs` (constraint surfaces, no region), refinement balls
around the equilibria (regions 2..8). Rest of the cube: region 9.
"""
function knot_dam_domain(eqs; eps=0.5, nu=600, nv=64, c=0.8, m=8,
                         damsecs=[1, 101, 201, 301, 401, 501],
                         ballr=0.15, ballvol=2e-5, tubevol=-1.0,
                         blockfor=Int[], nth=48, sizes=BLOCK_SIZES, blocksize=Dict{Int,Tuple{Float64,Float64}}())
    lines = String[]
    dom = tetgen_domain_box([-2.5,-2.5,-2.5], [2.5,2.5,2.5])
    V, T, rings = knot_theta_tube(eps, nu, nv)
    _, maxs = surface_margins(V, T)
    push!(lines, @sprintf("theta tube eps=%.2f nu=%d nv=%d: %d triangles, max cos(f,n) = %.4f",
                          eps, nu, nv, length(T), maximum(maxs)))
    dom = tetgen_domain_add_surface(dom, V, T; region=(1, tubevol))
    dams = []
    for i in damsecs
        Vd, Td = knot_dam(V, rings, i, nu, nv, eps, c; m=m)
        mn, mx = surface_margins(Vd, Td)
        Fo = maximum(abs(hypot(knot_F(v)...) - c) for v in Vd[end-nv+1:end])
        push!(lines, @sprintf("dam at section %d (theta=%.1f deg): %d tris, cos range [%.3f, %.3f], outer |F| err %.1e",
                              i, mod(720*(i-1)/nu, 360), length(Td), minimum(mn), maximum(mx), Fo))
        dom = tetgen_domain_add_surface(dom, Vd, Td)
        push!(dams, (Vd, Td))
    end
    for (k, p) in enumerate(eqs)
        if k in blockfor
            Q, nun = block_basis(p)
            a, b = nun == 1 ? sizes[:index1] : (norm(p) < 1e-8 ? sizes[:origin] : sizes[:outer2])
            haskey(blocksize, k) && ((a, b) = blocksize[k])   # per-equilibrium override
            Vb, Tb = block_surface(p, Q, a, b; nth=nth, nr=max(3, round(Int, nth/8)),
                                   nz=max(4, round(Int, nth*a/b/3)))
            mn, mx = surface_margins(Vb, Tb)
            push!(lines, @sprintf("block %d (index %d) a=%.2f b=%.2f: mixed tris %d, min |cos| %.3f",
                  k, nun, a, b, count(j -> mn[j] < 0 < mx[j], eachindex(Tb)), minimum(max.(mn, -mx))))
        else
            Vb, Tb = trisurface_sphere(p, ballr, 2)
        end
        dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(k+1, ballvol))
    end
    return dom, lines, dams
end

# Instrumented copy of ConleyDynamics.create_spatial_mvf (v0.8.0) for timing: region maps (threaded) and
# the merge passes of create_mvf_hull separately. Same result as create_spatial_mvf(ec, vf).
function profile_spatial_mvf(ec, vf; label="")
    CD = ConleyDynamics
    lc = CD.euclidean_to_lefschetz(ec)
    coords = [Vector{Float64}() for _ in 1:ec.ncells]
    for k in 1:ec.ncells
        ec.dimensions[k] == 0 && (coords[k] = ec.coords[k][1])
    end
    t0 = time()
    base = Vector{Vector{Int}}()
    for (d, f) in ((0, CD.spatial_mvf_vertex2region), (1, CD.spatial_mvf_edge2region), (2, CD.spatial_mvf_face2region))
        ci = findall(==(d), lc.dimensions)
        r = [Int[] for _ in ci]
        Threads.@threads for k in eachindex(ci)
            r[k] = f(ci[k], lc, coords, vf)
        end
        for k in eachindex(ci)
            isempty(r[k]) || push!(base, vcat([ci[k]], r[k]))
        end
    end
    t1 = time()
    hulls = [CD.lefschetz_lchull(lc, s) for s in base if length(s) > 1]
    passes = Float64[]; keep = true
    while keep
        tp = time()
        g = SimpleGraph(lc.ncells)
        for h in hulls, m in 1:length(h)-1
            add_edge!(g, h[m], h[m+1])
        end
        hulls = Vector{Vector{Int}}(); keep = false
        for s in connected_components(g)
            length(s) > 1 || continue
            h = CD.lefschetz_lchull(lc, s); push!(hulls, h)
            length(h) > length(s) && (keep = true)
        end
        push!(passes, time() - tp)
    end
    t2 = time()
    ntet = [count(c -> lc.dimensions[c] == 3, h) for h in hulls]
    @sprintf("%s | maps %.1f s | %d passes, %s s, hull %.1f s | %d mv, max %d, >100: %d",
             label, t1 - t0, length(passes), join([@sprintf("%.1f", p) for p in passes], "/"), t2 - t1,
             length(hulls), isempty(ntet) ? 0 : maximum(ntet), count(>(100), ntet))
end

# Base sets of ConleyDynamics.create_spatial_mvf (v0.8.0): [cell; regions entered from it] for vertices, edges,
# faces (threaded). Returns (lc, base). Same code path as create_spatial_mvf(ec, vf) before create_mvf_hull.
function spatial_mvf_base(ec, vf)
    CD = ConleyDynamics
    lc = CD.euclidean_to_lefschetz(ec)
    coords = [Vector{Float64}() for _ in 1:ec.ncells]
    for k in 1:ec.ncells
        ec.dimensions[k] == 0 && (coords[k] = ec.coords[k][1])
    end
    base = Vector{Vector{Int}}()
    for (d, f) in ((0, CD.spatial_mvf_vertex2region), (1, CD.spatial_mvf_edge2region), (2, CD.spatial_mvf_face2region))
        ci = findall(==(d), lc.dimensions)
        r = [Int[] for _ in ci]
        Threads.@threads for k in eachindex(ci)
            r[k] = f(ci[k], lc, coords, vf)
        end
        for k in eachindex(ci)
            isempty(r[k]) || push!(base, vcat([ci[k]], r[k]))
        end
    end
    return lc, base
end

# Worklist version of ConleyDynamics.create_mvf_hull. Same least fixed point: the finest partition in which every
# base set lies in one block and every block is locally closed (each merge below is forced, because lchull(B) is
# the smallest locally closed superset of B). Union-find over cells; only blocks that grew are re-hulled, instead
# of a global pass over all multivectors per round. Returns the blocks with > 1 cell, each sorted (like the
# original; cells in no block are critical singletons).
function fast_mvf_hull(lc, base::Vector{Vector{Int}})
    n = lc.ncells
    parent = collect(1:n)
    members = [Int[] for _ in 1:n]
    inblock = falses(n)
    find(x) = (while parent[x] != x; parent[x] = parent[parent[x]]; x = parent[x]; end; x)
    function unite!(a, b)
        a, b = find(a), find(b)
        a == b && return a
        length(members[a]) < length(members[b]) && ((a, b) = (b, a))
        parent[b] = a; append!(members[a], members[b]); empty!(members[b])
        return a
    end
    function absorb!(h)   # put all cells of h into one block, return its root
        r = find(h[1])
        for c in h
            if !inblock[c]
                inblock[c] = true; members[c] = [c]
            end
            r = unite!(r, c)
        end
        return r
    end
    for s in base
        length(s) > 1 && absorb!(ConleyDynamics.lefschetz_lchull(lc, s))
    end
    # every block is re-hulled once now, and again only after it grew (dirty flag on the root, no duplicates)
    work = [r for r in 1:n if inblock[r] && find(r) == r]
    dirty = falses(n); dirty[work] .= true
    nhull = 0
    while !isempty(work)
        r = find(pop!(work))
        dirty[r] || continue
        dirty[r] = false
        h = ConleyDynamics.lefschetz_lchull(lc, members[r]); nhull += 1
        if length(h) > length(members[r])
            r2 = absorb!(h)
            dirty[r2] || (dirty[r2] = true; push!(work, r2))
        end
    end
    blocks = [sort(members[r]) for r in 1:n if inblock[r] && find(r) == r && length(members[r]) > 1]
    return blocks, nhull
end

# create_spatial_mvf(ec, vf) with the worklist hull. Returns the mvf (and timings in a named tuple if timing=true).
function fast_spatial_mvf(ec, vf; timing=false)
    t0 = time(); lc, base = spatial_mvf_base(ec, vf); t1 = time()
    mvf, nhull = fast_mvf_hull(lc, base); t2 = time()
    return timing ? (mvf=mvf, maps=t1 - t0, hull=t2 - t1, nhull=nhull) : mvf
end

# compare two mvfs as sets of sorted cell lists
same_mvf(a, b) = Set(sort.(a)) == Set(sort.(b))
