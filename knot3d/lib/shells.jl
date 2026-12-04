# Level shells {|F| = c}: marching tetrahedra on a grid, projection onto the
using StaticArrays, LinearAlgebra
# level set, tangential smoothing. Triangles are oriented with the normal
# pointing to increasing |F| (outward of the sublevel set).
# Include after knotlib.jl.

"G(p) = |F|^2 - c^2 and its gradient."
function shell_G(p, c)
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts(p[1], p[2], p[3])
    return F1^2 + F2^2 - c^2, 2 .* SVector(F1*a1 + F2*b1, F1*a2 + F2*b2, F1*a3 + F2*b3)
end

function shell_project(p, c; iters=30)
    q = SVector{3,Float64}(p)
    for _ in 1:iters
        g, dg = shell_G(q, c)
        q -= (g / dot(dg, dg)) * dg
        abs(g) < 1e-13 && break
    end
    return q
end

# Kuhn subdivision of the unit cube into 6 tetrahedra (consistent across cubes)
const _KUHN = let
    corners = [(0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1)]
    cid(t) = findfirst(==(t), corners)
    tets = Vector{NTuple{4,Int}}()
    for perm in ((1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1))
        v = [0,0,0]; path = [cid(Tuple(v))]
        for ax in perm; v[ax] = 1; push!(path, cid(Tuple(v))); end
        push!(tets, Tuple(path))
    end
    (corners, tets)
end

"""
    level_shell(c; h=0.04, a=2.5, smooth=10) -> (V, T, info)

Closed triangulated surface {|F| = c} inside the cube [-a,a]^3.
"""
function level_shell(c; h=0.04, a=2.5, smooth=10)
    n = round(Int, 2a/h); xs = range(-a, a, length=n+1)
    g = Array{Float64}(undef, n+1, n+1, n+1)
    Threads.@threads for k in 1:n+1
        for j in 1:n+1, i in 1:n+1
            F1, F2 = knot_F(SVector(xs[i], xs[j], xs[k]))
            g[i,j,k] = F1^2 + F2^2 - c^2
        end
    end
    if any(g[[1,end],:,:] .<= 0) || any(g[:,[1,end],:] .<= 0) || any(g[:,:,[1,end]] .<= 0)
        @warn "sublevel set touches the grid boundary"
    end
    corners, tets = _KUHN
    lin(i,j,k) = i + (n+1)*((j-1) + (n+1)*(k-1))
    pt(l) = (k = div(l-1, (n+1)^2); r = (l-1) % (n+1)^2; SVector(xs[r % (n+1) + 1], xs[div(r, n+1) + 1], xs[k+1]))
    edgev = Dict{Tuple{Int,Int},Int}(); V = SVector{3,Float64}[]; T = Vector{Vector{Int}}()
    function ev(l1, l2, g1, g2)
        key = l1 < l2 ? (l1, l2) : (l2, l1)
        get!(edgev, key) do
            t = g1 / (g1 - g2); push!(V, pt(l1) + t*(pt(l2) - pt(l1))); length(V)
        end
    end
    for k in 1:n, j in 1:n, i in 1:n
        gs = (g[i,j,k], g[i+1,j,k], g[i,j+1,k], g[i+1,j+1,k], g[i,j,k+1], g[i+1,j,k+1], g[i,j+1,k+1], g[i+1,j+1,k+1])
        (all(>(0), gs) || all(<=(0), gs)) && continue
        ls = [lin(i+cc[1], j+cc[2], k+cc[3]) for cc in corners]
        for tt in tets
            neg = [v for v in tt if gs[v] <= 0]; pos = [v for v in tt if gs[v] > 0]
            (isempty(neg) || isempty(pos)) && continue
            E(u, w) = ev(ls[u], ls[w], gs[u], gs[w])
            if length(neg) == 1 || length(pos) == 1
                s = length(neg) == 1 ? neg[1] : pos[1]; o = length(neg) == 1 ? pos : neg
                push!(T, [E(s, o[1]), E(s, o[2]), E(s, o[3])])
            else
                a1, a2 = neg; b1, b2 = pos
                push!(T, [E(a1, b1), E(a1, b2), E(a2, b2)]); push!(T, [E(a1, b1), E(a2, b2), E(a2, b1)])
            end
        end
    end
    # remove degenerate triangles (repeated vertices cannot occur with edge vertices; area ~0 can)
    # project, smooth, reproject
    V = [shell_project(p, c) for p in V]
    nb = [Int[] for _ in V]
    for t in T, (u, w) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
        push!(nb[u], w); push!(nb[w], u)
    end
    nb = unique.(nb)
    for _ in 1:smooth
        W = similar(V)
        Threads.@threads for i in eachindex(V)
            m = sum(V[nb[i]]) / length(nb[i])
            _, dg = shell_G(V[i], c); nn = dg / norm(dg)
            d = m - V[i]; d -= dot(d, nn) * nn
            W[i] = shell_project(V[i] + 0.5d, c)
        end
        V = W
    end
    # orient: normal along grad G
    for t in T
        A, B, C = V[t[1]], V[t[2]], V[t[3]]
        _, dg = shell_G((A + B + C) / 3, c)
        dot(cross(B - A, C - A), dg) < 0 && ((t[2], t[3]) = (t[3], t[2]))
    end
    return [Vector(p) for p in V], T
end

"Edge counts, Euler characteristic, components, min angle (deg), bbox."
function shell_info(V, T)
    ec = Dict{Tuple{Int,Int},Int}()
    for t in T, (u, w) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
        k = u < w ? (u, w) : (w, u); ec[k] = get(ec, k, 0) + 1
    end
    closed = all(==(2), values(ec))
    # components (union-find over triangles via vertices)
    par = collect(eachindex(V)); fnd(x) = (while par[x] != x; par[x] = par[par[x]]; x = par[x]; end; x)
    for t in T; par[fnd(t[2])] = fnd(t[1]); par[fnd(t[3])] = fnd(t[1]); end
    used = unique(vcat(T...)); ncomp = length(unique(fnd.(used)))
    ang = Float64[]
    for t in T
        P = V[t]
        for i in 1:3
            u = P[mod1(i+1,3)] - P[i]; w = P[mod1(i+2,3)] - P[i]
            push!(ang, acosd(clamp(dot(u, w)/(norm(u)*norm(w)), -1, 1)))
        end
    end
    lo = [minimum(p[k] for p in V[used]) for k in 1:3]; hi = [maximum(p[k] for p in V[used]) for k in 1:3]
    return (ntri=length(T), nv=length(used), closed=closed, euler=length(used) - length(ec) + length(T),
            ncomp=ncomp, minang=minimum(ang), ang_lt5=count(<(5), ang), lo=lo, hi=hi)
end

"""
    refine_shell(V, T, c; tol=-0.01, maxit=10) -> (V, T, log)

Split all edges of triangles whose max cos(f, n) exceeds tol (midpoints are
projected onto {|F| = c}); conforming 1/2/3-edge templates. Repeat.
"""
function refine_shell(V, T, c; tol=-0.01, maxit=10, m=4, protect=Set{Tuple{Int,Int}}())
    V = [Vector{Float64}(v) for v in V]; T = [copy(t) for t in T]; lines = String[]; nbad_prev = typemax(Int)
    for it in 1:maxit
        _, mx = surface_margins(V, T; m=m)
        bad = findall(>(tol), mx)
        push!(lines, @sprintf("  it %d: %d tris, %d with max cos > %.3f (worst %.4f)", it, length(T), length(bad), tol, maximum(mx)))
        isempty(bad) && break
        it > 2 && length(bad) > 2*nbad_prev && (push!(lines, "  refinement diverges, stopped"); break)
        nbad_prev = length(bad)
        mid = Dict{Tuple{Int,Int},Int}()
        key(u, w) = u < w ? (u, w) : (w, u)
        for k in bad, (u, w) in ((T[k][1],T[k][2]),(T[k][2],T[k][3]),(T[k][3],T[k][1]))
            key(u, w) in protect && continue
            get!(mid, key(u, w)) do
                push!(V, Vector(shell_project((V[u] + V[w]) / 2, c))); length(V)
            end
        end
        NT = Vector{Vector{Int}}()
        for t in T
            a, b, cc = t
            ms = [get(mid, key(a, b), 0), get(mid, key(b, cc), 0), get(mid, key(cc, a), 0)]
            nm = count(>(0), ms)
            if nm == 0
                push!(NT, t)
            elseif nm == 3
                ab, bc, ca = ms
                append!(NT, [[a, ab, ca], [ab, b, bc], [ca, bc, cc], [ab, bc, ca]])
            else
                # rotate so that the first marked edge is (p, q)
                vs = [a, b, cc]; r = findfirst(>(0), ms)
                if nm == 2 && ms[mod1(r+2, 3)] > 0 && ms[mod1(r+1, 3)] == 0; r = mod1(r+2, 3); end
                p, q, s = vs[r], vs[mod1(r+1,3)], vs[mod1(r+2,3)]
                mpq = ms[r]; mqs = ms[mod1(r+1,3)]
                if nm == 1
                    append!(NT, [[p, mpq, s], [mpq, q, s]])
                else  # edges (p,q) and (q,s) marked
                    append!(NT, [[p, mpq, s], [mpq, q, mqs], [mpq, mqs, s]])
                end
            end
        end
        T = NT
    end
    return V, T, lines
end

############################  cylindrical-grid shells  ############################

"Nodes in [a, b], N+1 of them, dense (spacing ~hmin) within w of the centers."
function _graded_nodes(a, b, centers, N; hmin=0.006, hmax=0.04, w=0.12, w2=0.15)
    xs = range(a, b, length=4000)
    hh(x) = (d = minimum(abs(x - q) for q in centers); hmin + (hmax - hmin)*clamp((d - w)/w2, 0, 1))
    s = cumsum([0.0; [(xs[k+1] - xs[k]) * 0.5*(1/hh(xs[k]) + 1/hh(xs[k+1])) for k in 1:length(xs)-1]])
    s ./= s[end]
    out = zeros(N+1)
    for j in 0:N
        t = j/N; k = clamp(searchsortedlast(s, t), 1, length(xs)-1)
        out[j+1] = xs[k] + (xs[k+1] - xs[k])*(t - s[k])/(s[k+1] - s[k] + eps())
    end
    out[1] = a; out[end] = b
    return out
end

"Newton projection onto {|F| = c} inside the half-plane theta = th."
function shell_project_plane(p, c, th; iters=30)
    q = SVector{3,Float64}(p); et = SVector(-sin(th), cos(th), 0.0)
    for _ in 1:iters
        g, dg = shell_G(q, c); dg -= dot(dg, et)*et
        q -= (g / dot(dg, dg)) * dg
        abs(g) < 1e-13 && break
    end
    return q
end

"""
    level_shell_cyl(c; nth=600, nr=160, nz=130, rlim=(0.05, 2.2), zlim=(-0.95, 0.95), kw...)
        -> (V, T, vplane)

{|F| = c} by marching tetrahedra on a curvilinear grid (theta, r, z); the r and
z nodes of each half-plane theta_k = 2 pi (k-1)/nth are graded toward the two
knot points in that half-plane. vplane[v] = k if vertex v lies on the
half-plane theta_k (it was created on an edge inside that plane), else 0.
Requires that the sublevel set avoids the z-axis (c < 1).
"""
function level_shell_cyl(c; nth=600, nr=160, nz=130, rlim=(0.05, 2.2), zlim=(-0.95, 0.95),
                         hmin=0.006, hmax=0.04, w=0.12, w2=0.15)
    ths = [2pi*(k-1)/nth for k in 1:nth]
    R = Vector{Vector{Float64}}(undef, nth); Z = similar(R)
    Threads.@threads for k in 1:nth
        P = [knot_point(ths[k]/2), knot_point(ths[k]/2 + pi)]
        R[k] = _graded_nodes(rlim..., [hypot(p[1], p[2]) for p in P], nr; hmin=hmin, hmax=hmax, w=w, w2=w2)
        Z[k] = _graded_nodes(zlim..., [p[3] for p in P], nz; hmin=hmin, hmax=hmax, w=w, w2=w2)
    end
    X(k, i, j) = SVector(R[k][i]*cos(ths[k]), R[k][i]*sin(ths[k]), Z[k][j])
    g = Array{Float64}(undef, nth, nr+1, nz+1)
    Threads.@threads for k in 1:nth
        for j in 1:nz+1, i in 1:nr+1
            F1, F2 = knot_F(X(k, i, j)); g[k,i,j] = F1^2 + F2^2 - c^2
        end
    end
    (any(g[:,[1,end],:] .<= 0) || any(g[:,:,[1,end]] .<= 0)) && @warn "sublevel set touches the r/z grid boundary"
    corners, tets = _KUHN
    lin(k, i, j) = k + nth*((i-1) + (nr+1)*(j-1))
    edgev = Dict{Tuple{Int,Int},Int}(); V = SVector{3,Float64}[]; vplane = Int[]; T = Vector{Vector{Int}}()
    for j in 1:nz, i in 1:nr, k in 1:nth
        k2 = k == nth ? 1 : k+1
        idx = [(cc[1] == 0 ? k : k2, i + cc[2], j + cc[3]) for cc in corners]
        gs = [g[t...] for t in idx]
        (all(>(0), gs) || all(<=(0), gs)) && continue
        ls = [lin(t...) for t in idx]
        function E(u, w)
            key = ls[u] < ls[w] ? (ls[u], ls[w]) : (ls[w], ls[u])
            get!(edgev, key) do
                t = gs[u] / (gs[u] - gs[w]); A = X(idx[u]...); B = X(idx[w]...)
                inpl = idx[u][1] == idx[w][1]
                q = inpl ? shell_project_plane(A + t*(B - A), c, ths[idx[u][1]]) : shell_project(A + t*(B - A), c)
                push!(V, q); push!(vplane, inpl ? idx[u][1] : 0); length(V)
            end
        end
        for tt in tets
            neg = [v for v in tt if gs[v] <= 0]; pos = [v for v in tt if gs[v] > 0]
            (isempty(neg) || isempty(pos)) && continue
            if length(neg) == 1 || length(pos) == 1
                s = length(neg) == 1 ? neg[1] : pos[1]; o = length(neg) == 1 ? pos : neg
                push!(T, [E(s, o[1]), E(s, o[2]), E(s, o[3])])
            else
                a1, a2 = neg; b1, b2 = pos
                push!(T, [E(a1, b1), E(a1, b2), E(a2, b2)]); push!(T, [E(a1, b1), E(a2, b2), E(a2, b1)])
            end
        end
    end
    for t in T
        A, B, C = V[t[1]], V[t[2]], V[t[3]]
        _, dg = shell_G((A + B + C) / 3, c)
        dot(cross(B - A, C - A), dg) < 0 && ((t[2], t[3]) = (t[3], t[2]))
    end
    return [Vector(p) for p in V], T, vplane, ths
end

############################  sectional shell (for c in (0.603, 1))  ############################
#
# {|F| = c} built from closed curves in the half-planes theta = const:
# F-polar rings near the dam planes (exactly the dam outer rings in the dam
# planes), 2D contours elsewhere; consecutive sections are zipped, the
# merging of two curves into one is triangulated by a pants patch.

_rz(p) = SVector(hypot(p[1], p[2]), p[3])
_X(th, r, z) = SVector(r*cos(th), r*sin(th), z)

function _signed_area_rz(P)
    s = 0.0
    for k in eachindex(P)
        a = _rz(P[k]); b = _rz(P[mod1(k+1, length(P))]); s += a[1]*b[2] - a[2]*b[1]
    end
    return s/2
end

"Closed curves of {|F| = c} in the half-plane th (marching squares + in-plane projection), CCW in (r,z)."
function section_loops(th, c; h=0.002, rlim=(0.05, 2.15), zlim=(-0.9, 0.9))
    rs = collect(range(rlim..., step=h)); zs = collect(range(zlim..., step=h))
    nr, nz = length(rs), length(zs)
    g = Array{Float64}(undef, nr, nz)
    Threads.@threads for j in 1:nz
        for i in 1:nr
            F1, F2 = knot_F(_X(th, rs[i], zs[j])); g[i,j] = F1^2 + F2^2 - c^2
        end
    end
    # edge keys: (1,i,j) horizontal (i,j)-(i+1,j); (2,i,j) vertical (i,j)-(i,j+1)
    epos(k) = k[1] == 1 ? (t = g[k[2],k[3]]/(g[k[2],k[3]] - g[k[2]+1,k[3]]); SVector(rs[k[2]] + t*h, zs[k[3]])) :
                          (t = g[k[2],k[3]]/(g[k[2],k[3]] - g[k[2],k[3]+1]); SVector(rs[k[2]], zs[k[3]] + t*h))
    nbr = Dict{NTuple{3,Int},Vector{NTuple{3,Int}}}()
    link(a, b) = (push!(get!(nbr, a, NTuple{3,Int}[]), b); push!(get!(nbr, b, NTuple{3,Int}[]), a))
    for j in 1:nz-1, i in 1:nr-1
        s = (g[i,j] <= 0, g[i+1,j] <= 0, g[i+1,j+1] <= 0, g[i,j+1] <= 0)
        E = ((1,i,j), (2,i+1,j), (1,i,j+1), (2,i,j))   # bottom, right, top, left
        cut = [s[k] != s[mod1(k+1,4)] for k in 1:4]     # edge k between corner k and k+1
        ce = findall(cut)
        if length(ce) == 2
            link(E[ce[1]], E[ce[2]])
        elseif length(ce) == 4
            ctr = (g[i,j] + g[i+1,j] + g[i+1,j+1] + g[i,j+1]) / 4 <= 0
            if ctr == s[1]   # corner 1 connected to corner 3 through the center
                link(E[1], E[2]); link(E[3], E[4])
            else
                link(E[4], E[1]); link(E[2], E[3])
            end
        end
    end
    seen = Set{NTuple{3,Int}}(); loops = Vector{Vector{SVector{3,Float64}}}()
    for k0 in keys(nbr)
        k0 in seen && continue
        loop = [k0]; push!(seen, k0); prev = k0; cur = nbr[k0][1]
        while cur != k0
            push!(loop, cur); push!(seen, cur)
            nx = nbr[cur][1] == prev ? nbr[cur][2] : nbr[cur][1]
            prev, cur = cur, nx
        end
        P = [shell_project_plane(_X(th, epos(k)...), c, th) for k in loop]
        _signed_area_rz(P) < 0 && reverse!(P)
        push!(loops, P)
    end
    return loops
end

"Subsample a dense closed curve: a new point whenever the tangent turned by beta or the length reached smax."
function resample_loop(P; beta=4.0, smax=0.03, smin=0.0015, fixstart=false,
                       center=nothing, radius=0.0, beta_c=beta, smax_c=smax, tanarc=0.006)
    # drop near-duplicate dense points (marching squares near grid corners)
    Q = [P[1]]
    for p in P[2:end]; norm(p - Q[end]) > 2e-4 && push!(Q, p); end
    norm(Q[end] - Q[1]) <= 2e-4 && pop!(Q)
    P = Q; n = length(P)
    # tangent over an arc of about +-tanarc (robust against marching-squares jaggedness)
    sp = sum(norm(P[mod1(k+1, n)] - P[k]) for k in 1:n) / n
    kk = max(2, round(Int, tanarc / sp))
    tang(k) = normalize(P[mod1(k+kk, n)] - P[mod1(k-kk, n)])
    isnear(k) = center !== nothing && norm(P[k] - center) <= radius
    k0 = fixstart ? 1 : argmax([p[1]^2 + p[2]^2 for p in P])     # deterministic start: max r
    idx = [k0]; t0 = tang(k0); L = 0.0; k = k0
    for s in 1:n-1
        k2 = mod1(k0 + s, n); L += norm(P[k2] - P[mod1(k2-1, n)])
        b_, s_ = isnear(k2) ? (beta_c, smax_c) : (beta, smax)
        if L >= s_ || (L >= smin && acosd(clamp(dot(tang(k2), t0), -1, 1)) >= b_)
            push!(idx, k2); t0 = tang(k2); L = 0.0
        end
    end
    # drop a last point too close to the first
    length(idx) > 3 && norm(P[idx[end]] - P[idx[1]]) < 0.3*norm(P[idx[end]] - P[idx[end-1]]) && pop!(idx)
    return P[idx]
end

"Point-in-polygon in (r,z)."
function _inside_rz(q, P)
    x, y = _rz(q); ins = false; n = length(P)
    for k in 1:n
        a = _rz(P[k]); b = _rz(P[mod1(k+1, n)])
        ((a[2] > y) != (b[2] > y)) && (x < a[1] + (y - a[2])*(b[1] - a[1])/(b[2] - a[2])) && (ins = !ins)
    end
    return ins
end

"Greedy zipper between two closed vertex loops (indices into V), same orientation."
function zipper(V, P, Q)
    n, m = length(P), length(Q)
    j0 = argmin([norm(V[Q[j]] - V[P[1]]) for j in 1:m]); Q = circshift(Q, 1 - j0)
    T = Vector{Vector{Int}}(); i = 0; j = 0
    p(i) = P[mod1(i+1, n)]; q(j) = Q[mod1(j+1, m)]
    while i < n || j < m
        if i == n || (j < m && norm(V[q(j+1)] - V[p(i)]) <= norm(V[p(i+1)] - V[q(j)]))
            push!(T, [p(i), q(j), q(j+1)]); j += 1
        else
            push!(T, [p(i), q(j), p(i+1)]); i += 1
        end
    end
    return T
end


_argF(v) = (F = knot_F(v); atan(F[2], F[1]))
_wrap(a) = mod(a + pi, 2pi) - pi

"Unwrapped arg F along a closed loop, normalized to [0,1); nothing if not monotone."
function _argF_param(V, L)
    a = [_argF(V[v]) for v in L]; n = length(a)
    d = [_wrap(a[mod1(k+1, n)] - a[k]) for k in 1:n]
    (all(>(0), d) || all(<(0), d)) || return nothing
    tot = sum(d); u = [0.0; cumsum(d[1:end-1])] ./ tot
    return u, round(Int, tot/(2pi))
end

"Normalized arc-length parameter in [0,1) along a closed loop."
function _arc_param(V, L)
    n = length(L); d = [norm(V[L[mod1(k+1, n)]] - V[L[k]]) for k in 1:n]
    return [0.0; cumsum(d[1:end-1])] ./ sum(d)
end

"Point at parameter u on the closed loop L with parameters uL."
function _loop_at(V, L, uL, u)
    n = length(L); k = clamp(searchsortedlast(uL, u), 1, n); u2 = k < n ? uL[k+1] : 1.0
    t = (u - uL[k]) / (u2 - uL[k]); return (1 - t)*V[L[k]] + t*V[L[mod1(k+1, n)]]
end

"Loft between two closed loops (same orientation) by normalized arc length, with the cyclic shift of Q
that minimizes the summed distance of corresponding points (robust replacement of the greedy zipper)."
function zipper_arc(V, P, Q)
    n, m = length(P), length(Q)
    up = _arc_param(V, P)
    best = (Inf, 1)
    for j0 in 1:m
        Qs = circshift(Q, 1 - j0); uq = _arc_param(V, Qs)
        cost = sum(norm(V[P[i]] - _loop_at(V, Qs, uq, up[i])) for i in 1:n)
        cost < best[1] && (best = (cost, j0))
    end
    Q = circshift(Q, 1 - best[2]); uq = _arc_param(V, Q)
    p(i) = P[mod1(i+1, n)]; q(j) = Q[mod1(j+1, m)]
    upn(i) = i + 1 <= n - 1 ? up[i+2] : 1.0; uqn(j) = j + 1 <= m - 1 ? uq[j+2] : 1.0
    T = Vector{Vector{Int}}(); i = 0; j = 0
    while i < n || j < m
        if i == n || (j < m && uqn(j) <= upn(i))
            push!(T, [p(i), q(j), q(j+1)]); j += 1
        else
            push!(T, [p(i), q(j), p(i+1)]); i += 1
        end
    end
    return T
end

# ZIPFALLBACK = :greedy (old behaviour, default) or :arc (zipper_arc; then also used for the figure-8 joins)
ZIPFALLBACK = Ref(:greedy)
_zp(V, P, Q) = ZIPFALLBACK[] == :arc ? zipper_arc(V, P, Q) : zipper(V, P, Q)

"Zipper matching the two loops by arg F (index strips for F-polar rings); fallback greedy or arc-length loft."
function zipper_f(V, P, Q)
    pp = _argF_param(V, P); pq = _argF_param(V, Q)
    (pp === nothing || pq === nothing || pp[2] != pq[2]) &&
        return (ZIPFALLBACK[] == :arc ? zipper_arc(V, P, Q) : zipper(V, P, Q)), false
    a0 = _argF(V[P[1]])
    cand = [j for j in eachindex(Q) if abs(_wrap(_argF(V[Q[j]]) - a0)) < pi/length(Q) + 1e-12]
    isempty(cand) && (cand = collect(eachindex(Q)))
    j0 = cand[argmin([norm(V[Q[j]] - V[P[1]]) for j in cand])]
    Q = circshift(Q, 1 - j0); uq = _argF_param(V, Q)[1]; up = pp[1]
    n, m = length(P), length(Q)
    p(i) = P[mod1(i+1, n)]; q(j) = Q[mod1(j+1, m)]
    upn(i) = i + 1 <= n - 1 ? up[i+2] : 1.0; uqn(j) = j + 1 <= m - 1 ? uq[j+2] : 1.0
    T = Vector{Vector{Int}}(); i = 0; j = 0
    while i < n || j < m
        if i == n || (j < m && uqn(j) <= upn(i))
            push!(T, [p(i), q(j), q(j+1)]); j += 1
        else
            push!(T, [p(i), q(j), p(i+1)]); i += 1
        end
    end
    return T, true
end

"""
Pants between legs A, B (loops at one section) and waist C (loop at the next
section). Vertices of C are assigned to the nearer leg; X is the crotch
vertex (index into V). Returns triangles.
"""
function pants(V, A, B, C, X)
    dA(v) = minimum(norm(_rz(V[v]) - _rz(V[a])) for a in A)
    dB(v) = minimum(norm(_rz(V[v]) - _rz(V[b])) for b in B)
    lab = [dA(v) <= dB(v) for v in C]           # true = A side
    nsw = count(k -> lab[k] != lab[mod1(k+1, length(C))], eachindex(C))
    nsw == 2 || error("pants: $nsw switches on the waist")
    s = findfirst(k -> lab[k] && !lab[mod1(k+1, length(C))], eachindex(C))   # last A vertex
    Cr = circshift(C, -s); labr = circshift(lab, -s)   # now starts with B run
    nb = findfirst(identity, labr) - 1
    Brun = Cr[1:nb]; Arun = Cr[nb+1:end]
    T = Vector{Vector{Int}}()
    push!(T, [Arun[end], Brun[1], X]); push!(T, [Brun[end], Arun[1], X])
    append!(T, zipper(V, A, [Arun; X]))
    append!(T, zipper(V, B, [Brun; X]))
    return T
end


"""
Critical point of |F|^2 restricted to half-planes on the level set: solve
d/dr G = d/dz G = G = 0 for (r, z, theta). Returns (X, theta).
"""
function section_saddle(c, r0, z0, th0)
    Gf(y) = (F = knot_F(_X(y[3], y[1], y[2])); F[1]^2 + F[2]^2 - c^2)
    H(y) = (g = ForwardDiff.gradient(Gf, y); [g[1], g[2], Gf(y)])
    y = [r0, z0, th0]
    for _ in 1:50
        h = H(y); norm(h) < 1e-13 && break
        y -= ForwardDiff.jacobian(H, y) \ h
    end
    norm(H(y)) < 1e-10 || error("section_saddle: no convergence ($(norm(H(y))))")
    return _X(y[3], y[1], y[2]), y[3]
end

"Two dense loops touching (almost) at Xc: rotate each to start at Xc, drop points within rho0."
function _lobes(loops, Xc; rho0=0.002)
    out = Vector{Vector{SVector{3,Float64}}}()
    for P in loops
        k = argmin([norm(p - Xc) for p in P]); P = circshift(P, 1 - k)
        Q = [SVector{3,Float64}(Xc)]; append!(Q, [p for p in P[2:end] if norm(p - Xc) > rho0])
        push!(out, Q)
    end
    return out
end

"""
    sectional_shell(c, damrings; nplanes=300, nv=64, fwin=24, beta=4, smax=0.03, h=0.002, fine=0.2, finewin=1.5)
        -> (V, T, info)

damrings: Dict(theta_index => Dict(strand => vertex list)) of dam outer rings to
be used verbatim (strand 1: phi = theta/2, strand 2: phi = theta/2 + pi).
Planes theta_p = 2 pi (p-1)/nplanes; F-polar rings within fwin degrees of the
dam azimuths 0, 120, 240; contours elsewhere, with extra planes (spacing
`fine` deg) within finewin deg of each change of the number of curves.
"""
function sectional_shell(c, damrings; nplanes=300, nv=64, fwin=24.0, beta=4.0, smax=0.03, h=0.002,
                         fine=0.2, finewin=1.5, beta_t=beta, smax_t=smax, rsad=0.05, sadwin=3.0, nearlocal=false)
    dth = 360/nplanes
    angd(th) = minimum(abs(mod(th - a + 180, 360) - 180) for a in (0, 120, 240))
    base = [dth*(p-1) for p in 1:nplanes]
    # number of curves on the contour planes, to locate transitions
    ncur(thd) = length(section_loops(deg2rad(thd), c; h=h))
    cont = [t for t in base if angd(t) > fwin]
    nc = Dict(t => ncur(t) for t in cont)
    extra = Float64[]; tstar = Float64[]; trans = []; lines = String[]
    for k in 1:length(cont)-1
        t1, t2 = cont[k], cont[k+1]
        (t2 - t1 < 1.5dth && nc[t1] != nc[t2]) || continue
        a, b = t1, t2
        for _ in 1:30; m = (a+b)/2; ncur(m) == nc[t1] ? (a = m) : (b = m); end
        ts = (a + b)/2; push!(tstar, ts)
        t2l = nc[t1] == 2 ? a : b                 # plane on the two-curve side, next to the saddle
        L2 = section_loops(deg2rad(t2l), c; h=h); length(L2) == 2 || error("transition plane without two loops")
        best = (Inf, L2[1][1], L2[2][1])
        for x in L2[1], y in L2[2]; d = norm(x - y); d < best[1] && (best = (d, x, y)); end
        m = (best[2] + best[3])/2
        Xc, thX = section_saddle(c, hypot(m[1], m[2]), m[3], deg2rad(t2l))
        push!(trans, (t2l, Xc, L2))
        push!(lines, @sprintf("  saddle of section at theta %.6f deg (plane %.6f): (r,z) = (%.4f, %.4f), loop gap %.2e",
                              rad2deg(thX), t2l, hypot(Xc[1], Xc[2]), Xc[3], best[1]))
        append!(extra, [ts + fine*(k + 0.5) for k in -ceil(Int, finewin/fine):ceil(Int, finewin/fine)-1])
    end
    keepb = [t for t in base if all(abs(t - ts) > finewin + fine for ts in tstar)]
    planes = sort(vcat(keepb, extra, [t[1] for t in trans]))
    V = SVector{3,Float64}[]; addv(p) = (push!(V, SVector{3,Float64}(p)); length(V))
    secs = Vector{Vector{Tuple{Symbol,Vector{Int}}}}()     # per plane: (label, loop)
    for thd in planes
        th = deg2rad(thd); kp = [knot_point(th/2), knot_point(th/2 + pi)]
        S = Tuple{Symbol,Vector{Int}}[]
        pidx = findfirst(p -> abs(base[p] - thd) < 1e-9, eachindex(base))
        tr = findfirst(t -> t[1] == thd, trans)
        if tr !== nothing
            _, Xc, L2 = trans[tr]; iX = addv(Xc)
            for P in _lobes(L2, Xc; rho0=h)
                Q = resample_loop(P; beta=beta, smax=smax, fixstart=true, center=Xc, radius=rsad, beta_c=beta_t, smax_c=smax_t)
                lab = _inside_rz(kp[1], Q) ? :f1 : _inside_rz(kp[2], Q) ? :f2 : :none
                lab == :none && error("lobe without knot point at theta $thd")
                push!(S, (lab, [iX; [addv(q) for q in Q[2:end]]]))
            end
        elseif pidx !== nothing && haskey(damrings, pidx)
            for s in 1:2
                L = [addv(p) for p in damrings[pidx][s]]
                _signed_area_rz(V[L]) < 0 && reverse!(L)
                push!(S, (s == 1 ? :s1 : :s2, L))
            end
        elseif angd(thd) <= fwin
            for s in 1:2
                P = kp[s]
                L = [addv(P + (w = _ring_point(P, th, c, 2pi*(j-1)/nv); w[1]*e_r(th) + w[2]*E_Z)) for j in 1:nv]
                _signed_area_rz(V[L]) < 0 && reverse!(L)
                push!(S, (s == 1 ? :s1 : :s2, L))
            end
        else
            loops = section_loops(th, c; h=h)
            for P in loops
                near = any(abs(thd - ts) <= finewin + fine for ts in tstar)
                jt = isempty(trans) ? 0 : argmin([abs(thd - t[1]) for t in trans])
                Q = (near && !(nearlocal && jt > 0)) ? resample_loop(P; beta=beta_t, smax=smax_t) :
                    (near && nearlocal) ?
                        resample_loop(P; beta=beta, smax=smax, center=trans[jt][2], radius=rsad, beta_c=beta_t, smax_c=smax_t) :
                    (jt > 0 && abs(thd - trans[jt][1]) <= sadwin) ?
                        resample_loop(P; beta=beta, smax=smax, center=trans[jt][2], radius=rsad, beta_c=beta_t, smax_c=smax_t) :
                        resample_loop(P; beta=beta, smax=smax)
                in1 = _inside_rz(kp[1], Q); in2 = _inside_rz(kp[2], Q)
                lab = in1 && in2 ? :m : in1 ? :s1 : in2 ? :s2 : :none
                lab == :none && error("loop without knot point at theta $thd")
                push!(S, (lab, [addv(q) for q in Q]))
            end
        end
        push!(secs, S)
    end
    T = Vector{Vector{Int}}(); npants = 0; ngreedy = 0; greedyat = Float64[]
    get1(S, l) = (k = findfirst(x -> x[1] == l, S); k === nothing ? nothing : S[k][2])
    for k in eachindex(planes)
        S1 = secs[k]; S2 = secs[k == length(planes) ? 1 : k+1]
        wrap = k == length(planes)
        l1 = Set(x[1] for x in S1); l2 = Set(x[1] for x in S2)
        fig8(S) = [get1(S, :f1); get1(S, :f2)]
        if :f1 in l1 || :f1 in l2
            F8, other = :f1 in l1 ? (S1, S2) : (S2, S1)
            lo = Set(x[1] for x in other)
            mid(L, n) = circshift(L, -(n ÷ 2))     # start the zipper away from the saddle vertex
            if :m in lo
                append!(T, _zp(V, mid(fig8(F8), length(get1(F8, :f1))), get1(other, :m)))
            else
                append!(T, _zp(V, mid(get1(F8, :f1), length(get1(F8, :f1))), get1(other, :s1)))
                append!(T, _zp(V, mid(get1(F8, :f2), length(get1(F8, :f2))), get1(other, :s2)))
            end
            npants += 1
        elseif :m in l1 && :m in l2
            Tz, ok = zipper_f(V, get1(S1, :m), get1(S2, :m)); append!(T, Tz); ok || (ngreedy += 1; push!(greedyat, planes[k]))
        elseif :m in l2 || :m in l1
            error("two-curve section next to a merged one without a saddle section")
            legs, waist = :m in l2 ? (S1, get1(S2, :m)) : (S2, get1(S1, :m))
            A = get1(legs, :s1); B = get1(legs, :s2)
            # crotch: closest pair between the legs, midpoint projected onto the level set
            best = (Inf, 0, 0)
            for a in A, b in B
                d = norm(V[a] - V[b]); d < best[1] && (best = (d, a, b))
            end
            X = addv(shell_project((V[best[2]] + V[best[3]])/2, c))
            append!(T, pants(V, A, B, waist, X)); npants += 1
        else
            for s in (:s1, :s2)
                s2 = wrap ? (s == :s1 ? :s2 : :s1) : s
                Tz, ok = zipper_f(V, get1(S1, s), get1(S2, s2)); append!(T, Tz); ok || (ngreedy += 1; push!(greedyat, planes[k]))
            end
        end
    end
    for t in T
        A, B, C = V[t[1]], V[t[2]], V[t[3]]
        _, dg = shell_G((A + B + C)/3, c)
        dot(cross(B - A, C - A), dg) < 0 && ((t[2], t[3]) = (t[3], t[2]))
    end
    push!(lines, "transitions at theta (deg): " * string(round.(tstar, digits=3)) * ", greedy zippers: $ngreedy, theta range(s) " * string(round.(unique(round.(greedyat)), digits=0)))
    push!(lines, @sprintf("sectional shell c=%.2f: %d planes (%d extra), %d saddle joins, %d vertices, %d triangles",
                          c, length(planes), length(extra), npants, length(V), length(T)))
    return [Vector(p) for p in V], T, lines
end

"""
    dam_shell(c=0.8; eps=0.5, nu=600, nv=64, fwin=22, beta_t=1.5, smax_t=0.01, kw...) -> (V, T, lines)

Sectional shell {|F| = c} whose rings in the dam planes are exactly the outer
rings of the dams built by knot_dam (as in knot_dam_domain with the same
eps, nu, nv, c), locally refined (dam ring edges protected).
"""
function dam_shell(c=0.8; eps=0.5, nu=600, nv=64, fwin=22.0, beta_t=1.5, smax_t=0.01, tol=-0.005, flips=false,
                   finewin=0.0, rsad=0.1, sadwin=3.0, nvring=nv, npl=nu ÷ 2, kw...)
    # npl = number of section planes (a multiple of 3 so that the dam planes 0/120/240 are planes)
    npl % 3 == 0 || error("dam_shell: npl must be a multiple of 3")
    Vt, Tt, rings = knot_theta_tube(eps, nu, nv)
    damrings = Dict{Int,Dict{Int,Vector{Vector{Float64}}}}()
    for i in (1 + j*div(nu, 6) for j in 0:5)
        Vd, _ = knot_dam(Vt, rings, i, nu, nv, eps, c)
        p = 1 + round(Int, mod(720*(i-1)/nu, 360) / (360/npl))
        get!(damrings, p, Dict{Int,Vector{Vector{Float64}}}())[(i - 1) < nu ÷ 2 ? 1 : 2] = Vd[end-nv+1:end]
    end
    V, T, lines = sectional_shell(c, damrings; nplanes=npl, nv=nvring, fwin=fwin, beta_t=beta_t, smax_t=smax_t,
                                  finewin=finewin, rsad=rsad, sadwin=sadwin, kw...)
    damset = Set(Tuple(p) for D in values(damrings) for R in values(D) for p in R)
    isdam = [Tuple(v) in damset for v in V]
    prot = Set{Tuple{Int,Int}}()
    for t in T, (u, w) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
        isdam[u] && isdam[w] && push!(prot, u < w ? (u, w) : (w, u))
    end
    T, nf0 = flip_fix(V, T, c; tol=tol, protect=prot)
    V, T, Lr = refine_shell(V, T, c; tol=tol, protect=prot)
    T, nf1 = flip_fix(V, T, c; tol=tol, protect=prot)
    push!(lines, "  margin flips before/after refinement: $nf0 / $nf1")
    isdam = [Tuple(v) in damset for v in V]
    a0 = angle_stats(V, T)
    flips && ((T, nf) = flip_improve(V, T; tol=tol, protect=prot); a1 = angle_stats(V, T);
              push!(lines, "  flips: $nf; triangles with min angle < 1/3/10 deg: $(a0.lt1)/$(a0.lt3)/$(a0.lt10) -> $(a1.lt1)/$(a1.lt3)/$(a1.lt10)"))
    push!(lines, "  dam ring vertices shared: $(count(isdam)) (expected $(6nv)); refinement: " * strip(Lr[end]))
    return V, T, lines
end

"Segment-triangle intersection (Moller-Trumbore), excluding endpoints-touching within tol."
function _seg_tri(p, q, a, b, c; tol=1e-12)
    d = q - p; e1 = b - a; e2 = c - a; h = cross(d, e2); det_ = dot(e1, h)
    abs(det_) < 1e-18 && return false
    f = 1/det_; s = p - a; u = f*dot(s, h); (u < tol || u > 1 - tol) && return false
    qv = cross(s, e1); v = f*dot(d, qv); (v < tol || u + v > 1 - tol) && return false
    t = f*dot(e2, qv); return tol < t < 1 - tol
end

"""
    self_intersections(V, T; cell=0.02, maxreport=20) -> list of (edge, triangle)

Edges that pierce a triangle not sharing a vertex with them. Spatial hashing
of the triangles by their bounding boxes.
"""
function self_intersections(V, T; cell=0.02, maxreport=20, others=nothing)
    VS = [SVector{3,Float64}(v) for v in V]
    key(p) = (floor(Int, p[1]/cell), floor(Int, p[2]/cell), floor(Int, p[3]/cell))
    grid = Dict{NTuple{3,Int},Vector{Int}}()
    for (k, t) in enumerate(T)
        lo = key(min.(VS[t[1]], VS[t[2]], VS[t[3]])); hi = key(max.(VS[t[1]], VS[t[2]], VS[t[3]]))
        for i in lo[1]:hi[1], j in lo[2]:hi[2], l in lo[3]:hi[3]
            push!(get!(grid, (i, j, l), Int[]), k)
        end
    end
    edges = Set{Tuple{Int,Int}}()
    for t in T, (u, w) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1])); push!(edges, u < w ? (u, w) : (w, u)); end
    el = collect(edges); hits = Vector{Tuple{Tuple{Int,Int},Int}}()
    lk = ReentrantLock()
    Threads.@threads for (u, w) in el
        p, q = VS[u], VS[w]
        lo = key(min.(p, q)); hi = key(max.(p, q)); seen = Set{Int}()
        for i in lo[1]:hi[1], j in lo[2]:hi[2], l in lo[3]:hi[3]
            for k in get(grid, (i, j, l), Int[])
                k in seen && continue; push!(seen, k)
                t = T[k]; (u in t || w in t) && continue
                if _seg_tri(p, q, VS[t[1]], VS[t[2]], VS[t[3]])
                    lock(lk) do; push!(hits, ((u, w), k)); end
                end
            end
        end
    end
    return hits
end

"""
    flip_improve(V, T; tol=-0.005, maxpass=20, protect=Set(), mindot=0.98) -> (T, nflips)

Surface edge flips that make the opposite-angle sum <= 180 deg (intrinsic
Delaunay-like), only when the two new triangles are nearly coplanar with the
old ones (normals dot >= mindot), keep max cos(f, n) <= tol, and the new edge
does not exist yet. Protected edges are never flipped. Orientation is kept.
"""
function flip_improve(V, T; tol=-0.005, maxpass=20, protect=Set{Tuple{Int,Int}}(), mindot=0.98)
    T = [copy(t) for t in T]; VS = [SVector{3,Float64}(v) for v in V]
    key(u, w) = u < w ? (u, w) : (w, u)
    nrm(t) = (n = cross(VS[t[2]] - VS[t[1]], VS[t[3]] - VS[t[1]]); n / norm(n))
    ang(a, u, w) = acos(clamp(dot(normalize(VS[u] - VS[a]), normalize(VS[w] - VS[a])), -1, 1))
    total = 0
    for pass in 1:maxpass
        e2t = Dict{Tuple{Int,Int},Vector{Int}}()
        for (k, t) in enumerate(T), i in 1:3
            push!(get!(e2t, key(t[i], t[mod1(i+1,3)]), Int[]), k)
        end
        touched = falses(length(T)); nf = 0
        for (e, ks) in e2t
            length(ks) == 2 || continue
            e in protect && continue
            k1, k2 = ks; (touched[k1] || touched[k2]) && continue
            t1 = T[k1]; t2 = T[k2]
            # rotate t1 so that it reads [u, w, a] and t2 reads [w, u, b]
            i1 = findfirst(i -> key(t1[i], t1[mod1(i+1,3)]) == e, 1:3)
            u, w, a = t1[i1], t1[mod1(i1+1,3)], t1[mod1(i1+2,3)]
            b = first(x for x in t2 if x != u && x != w)
            (t2[findfirst(==(w), t2)] == w && t2[mod1(findfirst(==(w), t2)+1, 3)] == u) || continue
            ang(a, u, w) + ang(b, w, u) > pi + 1e-9 || continue
            haskey(e2t, key(a, b)) && continue
            n1 = [u, b, a]; n2 = [b, w, a]
            nn1 = nrm(n1); nn2 = nrm(n2); o1 = nrm(t1); o2 = nrm(t2)
            (all(isfinite, nn1) && all(isfinite, nn2)) || continue
            min(dot(nn1, o1), dot(nn1, o2), dot(nn2, o1), dot(nn2, o2)) >= mindot || continue
            # new min angle must be larger
            mina(t) = minimum(ang(t[i], t[mod1(i+1,3)], t[mod1(i+2,3)]) for i in 1:3)
            min(mina(n1), mina(n2)) > min(mina(t1), mina(t2)) || continue
            _, mx = surface_margins([V[v] for v in (u, w, a, b)], [[1, 4, 3], [4, 2, 3]])
            maximum(mx) <= tol || continue
            T[k1] = n1; T[k2] = n2; touched[k1] = touched[k2] = true; nf += 1
        end
        total += nf
        nf == 0 && break
    end
    return T, total
end

"Fraction of triangles by min angle."
function angle_stats(V, T)
    VS = [SVector{3,Float64}(v) for v in V]
    mins = [minimum(acosd(clamp(dot(normalize(VS[t[mod1(i+1,3)]] - VS[t[i]]), normalize(VS[t[mod1(i+2,3)]] - VS[t[i]])), -1, 1)) for i in 1:3) for t in T]
    return (lt1=count(<(1), mins), lt3=count(<(3), mins), lt10=count(<(10), mins), min=minimum(mins))
end

"""
    flip_fix(V, T, c; tol=-0.005, maxpass=30, protect=Set()) -> (T, nflips)

Flip edges of triangles with max cos(f, n) > tol when this lowers the larger
max cos of the two triangles; the new triangles must be oriented along grad G.
"""
function flip_fix(V, T, c; tol=-0.005, maxpass=30, protect=Set{Tuple{Int,Int}}())
    T = [copy(t) for t in T]; total = 0
    key(u, w) = u < w ? (u, w) : (w, u)
    margin(tris) = maximum(surface_margins(V, tris; m=8)[2])
    function oriented(t)
        A, B, C = V[t[1]], V[t[2]], V[t[3]]; n = cross(B - A, C - A)
        return dot(n, shell_G((A + B + C)/3, c)[2]) > 0 && norm(n) > 1e-14
    end
    for pass in 1:maxpass
        _, mx = surface_margins(V, T; m=8)
        bad = findall(>(tol), mx); isempty(bad) && break
        e2t = Dict{Tuple{Int,Int},Vector{Int}}()
        for (k, t) in enumerate(T), i in 1:3; push!(get!(e2t, key(t[i], t[mod1(i+1,3)]), Int[]), k); end
        touched = falses(length(T)); nf = 0
        for k1 in bad
            touched[k1] && continue
            best = (max(mx[k1], 0.0) + 1.0, 0, nothing, nothing)   # (score, k2, n1, n2)
            for i in 1:3
                t1 = T[k1]; u, w, a = t1[i], t1[mod1(i+1,3)], t1[mod1(i+2,3)]
                e = key(u, w); e in protect && continue
                ks = e2t[e]; length(ks) == 2 || continue
                k2 = ks[1] == k1 ? ks[2] : ks[1]; touched[k2] && continue
                b = first(x for x in T[k2] if x != u && x != w)
                haskey(e2t, key(a, b)) && continue
                n1 = [u, b, a]; n2 = [b, w, a]
                (oriented(n1) && oriented(n2)) || continue
                old = max(mx[k1], mx[k2]); new = margin([n1, n2])
                new < old && new < best[1] && (best = (new, k2, n1, n2))
            end
            if best[2] > 0
                T[k1] = best[3]; T[best[2]] = best[4]; touched[k1] = touched[best[2]] = true; nf += 1
            end
        end
        total += nf; nf == 0 && break
    end
    return T, total
end
