#
# surfaces.jl
#
# The constraint surfaces of the tetrahedral meshes of the knot example,
# i.e., closed triangulated surfaces which are crossed by the flow in one
# direction only, and which therefore act as barriers in the multivector
# field:
#
#   * knot_level_tube: the tube {|F| = eps} around the periodic orbit,
#   * level_shell, refine_shell: the level sets {|F| = c} of the Lyapunov
#     function,
#   * block_basis, block_surface: the isolating blocks at the equilibria,
#   * surface_margins: the check that the flow crosses a surface in one
#     direction.
#
# All surfaces are oriented with the normal pointing outward, i.e., in the
# direction of increasing |F| for the tube and the level sets. Include this
# file after knotlib.jl.
#

using StaticArrays

"""
    mins, maxs = surface_margins(V, T; m=4)

Check the transversality of the vector field to a triangulated surface.

For every triangle of the surface with the vertices `V` and the triangles
`T`, the function computes the cosine of the angle between the vector
field and the unit normal of the triangle at the points of a barycentric
grid of order `m`, including the vertices and the edges. It returns the
smallest and the largest value for every triangle. The flow leaves through
the surface (in the direction of the normal) if all values are positive,
and it enters if all values are negative, at the sample points.
"""
function surface_margins(V, T; m=4)
    mins = zeros(length(T))
    maxs = zeros(length(T))
    Threads.@threads for k in eachindex(T)
        a, b, c = V[T[k][1]], V[T[k][2]], V[T[k][3]]
        n = normalize(cross(b - a, c - a))
        lo = Inf
        hi = -Inf
        for i in 0:m, j in 0:m-i
            q = a + (i/m)*(b - a) + (j/m)*(c - a)
            fq = knot_vf(q)
            v = dot(fq, n)/norm(fq)
            lo = min(lo, v)
            hi = max(hi, v)
        end
        mins[k] = lo
        maxs[k] = hi
    end
    return mins, maxs
end

# -----------------------------------------------------------------------------
# The tube around the periodic orbit
# -----------------------------------------------------------------------------

"""
    P, Tg, N1, N2 = knot_frame(n)

Compute an orthonormal frame along the periodic orbit at `n` points.

The points `P` are equally spaced in the parameter of `knot_point`, and
`Tg` are the unit tangent vectors. The normal vectors `N1` are transported
along the orbit with minimal rotation, starting from the projection of the
z-axis, and `N2 = Tg x N1`. The holonomy, i.e., the angle by which the
transported vector differs from the first one after a full turn, is
distributed evenly over the points, so that the frame closes up.
"""
function knot_frame(n)
    #
    # A closed frame along the periodic orbit
    #

    P = knot_polygon(n)
    Tg = [normalize(knot_tangent(2pi*(k-1)/n)) for k in 1:n]

    # Transport the first normal vector along the orbit

    a = [0.0, 0.0, 1.0]
    N1 = Vector{Vector{Float64}}(undef, n)
    N1[1] = normalize(a - dot(a, Tg[1])*Tg[1])
    for k in 2:n
        v = N1[k-1] - dot(N1[k-1], Tg[k])*Tg[k]
        N1[k] = normalize(v)
    end

    # Remove the holonomy

    v = N1[n] - dot(N1[n], Tg[1])*Tg[1]
    v = normalize(v)
    ang = atan(dot(cross(v, N1[1]), Tg[1]), dot(v, N1[1]))
    N1r = similar(N1)
    N2r = similar(N1)
    for k in 1:n
        th = ang*(k-1)/n
        b = cross(Tg[k], N1[k])
        N1r[k] = cos(th)*N1[k] + sin(th)*b
        N2r[k] = cross(Tg[k], N1r[k])
    end
    return P, Tg, N1r, N2r
end

"""
    w = solve_in_normal_plane(P, N1, N2, target, w)

Solve `F(P + w[1] N1 + w[2] N2) = target` by the damped Newton method,
starting at `w`.
"""
function solve_in_normal_plane(P, N1, N2, target, w)
    G(w) = collect(knot_F(P + w[1]*N1 + w[2]*N2))
    for _ in 1:60
        r = G(w) - target
        norm(r) < 1e-13 && break
        dw = ForwardDiff.jacobian(G, w) \ r
        s = 1.0
        while (norm(G(w - s*dw) - target) > norm(r)) && (s > 1e-4)
            s /= 2
        end
        w = w - s*dw
    end
    return w
end

"""
    V, T = knot_level_tube(eps, nu, nv)

Triangulate the tube `{|F| = eps}` around the periodic orbit.

The tube has `nu` sections, which lie in the normal planes of the orbit at
the points of `knot_frame(nu)`. The `j`-th vertex of the `i`-th section is
the point of the normal plane at which `F = eps e^{2 pi i (j-1)/nv}`. It is
found by continuation in `|F|` from the orbit. The triangles are oriented
with the normal pointing outward, i.e., along the gradient of `|F|`.
"""
function knot_level_tube(eps, nu, nv)
    #
    # The level tube around the periodic orbit
    #

    # Compute the vertices in the normal planes

    P, Tg, N1, N2 = knot_frame(nu)
    W = [zeros(2) for _ in 1:nu, _ in 1:nv]
    Threads.@threads for i in 1:nu
        for j in 1:nv
            th = 2pi*(j-1)/nv
            w = [0.0, 0.0]
            for e in range(eps/6, eps, length=6)
                w = solve_in_normal_plane(P[i], N1[i], N2[i], [e*cos(th), e*sin(th)], w)
            end
            W[i, j] = w
        end
    end
    V = [P[i] + W[i,j][1]*N1[i] + W[i,j][2]*N2[i] for j in 1:nv for i in 1:nu]

    # Connect consecutive sections by triangles

    id(i, j) = 1 + mod(i-1, nu) + mod(j-1, nv)*nu
    T = Vector{Vector{Int}}()
    for i in 1:nu, j in 1:nv
        push!(T, [id(i,j), id(i+1,j), id(i+1,j+1)])
        push!(T, [id(i,j), id(i+1,j+1), id(i,j+1)])
    end

    # Orient the triangles outward, i.e., along the gradient of V

    t = T[1]
    n = cross(V[t[2]]-V[t[1]], V[t[3]]-V[t[1]])
    g = ForwardDiff.gradient(knot_V, (V[t[1]]+V[t[2]]+V[t[3]])/3)
    if dot(n, g) < 0
        T = [reverse(t) for t in T]
    end
    return V, T
end

# -----------------------------------------------------------------------------
# Level sets of the Lyapunov function
# -----------------------------------------------------------------------------

"""
    g, dg = shell_G(p, c)

Evaluate `G(p) = |F(p)|^2 - c^2` and its gradient.
"""
function shell_G(p, c)
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts(p[1], p[2], p[3])
    return F1^2 + F2^2 - c^2, 2 .* SVector(F1*a1 + F2*b1, F1*a2 + F2*b2, F1*a3 + F2*b3)
end

"""
    q = shell_project(p, c; iters=30)

Project the point `p` onto the level set `{|F| = c}` by gradient steps of
Newton type.
"""
function shell_project(p, c; iters=30)
    q = SVector{3,Float64}(p)
    for _ in 1:iters
        g, dg = shell_G(q, c)
        q -= (g / dot(dg, dg)) * dg
        abs(g) < 1e-13 && break
    end
    return q
end

# The Kuhn subdivision of the unit cube into six tetrahedra, which is
# consistent across neighboring cubes: the corners, and the tetrahedra as
# lists of corner indices
const KUHN = let
    corners = [(0,0,0), (1,0,0), (0,1,0), (1,1,0), (0,0,1), (1,0,1), (0,1,1), (1,1,1)]
    cid(t) = findfirst(==(t), corners)
    tets = Vector{NTuple{4,Int}}()
    for perm in ((1,2,3), (1,3,2), (2,1,3), (2,3,1), (3,1,2), (3,2,1))
        v = [0, 0, 0]
        path = [cid(Tuple(v))]
        for ax in perm
            v[ax] = 1
            push!(path, cid(Tuple(v)))
        end
        push!(tets, Tuple(path))
    end
    (corners, tets)
end

"""
    V, T = level_shell(c; h=0.04, a=2.5, smooth=10)

Triangulate the level set `{|F| = c}` in the cube `[-a, a]^3`.

The surface is computed by marching tetrahedra on the Kuhn subdivision of
a grid with spacing `h`: Every edge of the subdivision on which
`G = |F|^2 - c^2` changes sign contributes a vertex, obtained by linear
interpolation, and every tetrahedron contributes one or two triangles. The
vertices are then projected onto the level set, and smoothed `smooth`
times by moving every vertex halfway towards the mean of its neighbors in
the tangent plane, followed by another projection. The triangles are
oriented with the normal along the gradient of `G`.
"""
function level_shell(c; h=0.04, a=2.5, smooth=10)
    #
    # The level set {|F| = c}
    #

    # Evaluate G on the grid

    n = round(Int, 2a/h)
    xs = range(-a, a, length=n+1)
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

    # Marching tetrahedra: The vertex on the edge between the grid points
    # with the linear indices l1 and l2 is created only once

    corners, tets = KUHN
    lin(i,j,k) = i + (n+1)*((j-1) + (n+1)*(k-1))
    function pt(l)
        k = div(l-1, (n+1)^2)
        r = (l-1) % (n+1)^2
        return SVector(xs[r % (n+1) + 1], xs[div(r, n+1) + 1], xs[k+1])
    end
    edgev = Dict{Tuple{Int,Int},Int}()
    V = SVector{3,Float64}[]
    T = Vector{Vector{Int}}()
    function ev(l1, l2, g1, g2)
        key = l1 < l2 ? (l1, l2) : (l2, l1)
        get!(edgev, key) do
            t = g1 / (g1 - g2)
            push!(V, pt(l1) + t*(pt(l2) - pt(l1)))
            length(V)
        end
    end

    for k in 1:n, j in 1:n, i in 1:n
        gs = (g[i,j,k], g[i+1,j,k], g[i,j+1,k], g[i+1,j+1,k],
              g[i,j,k+1], g[i+1,j,k+1], g[i,j+1,k+1], g[i+1,j+1,k+1])
        (all(>(0), gs) || all(<=(0), gs)) && continue
        ls = [lin(i+cc[1], j+cc[2], k+cc[3]) for cc in corners]
        for tt in tets
            neg = [v for v in tt if gs[v] <= 0]
            pos = [v for v in tt if gs[v] > 0]
            (isempty(neg) || isempty(pos)) && continue
            E(u, w) = ev(ls[u], ls[w], gs[u], gs[w])
            if (length(neg) == 1) || (length(pos) == 1)
                # One corner on one side: one triangle
                s = length(neg) == 1 ? neg[1] : pos[1]
                o = length(neg) == 1 ? pos : neg
                push!(T, [E(s, o[1]), E(s, o[2]), E(s, o[3])])
            else
                # Two corners on each side: a quadrilateral
                a1, a2 = neg
                b1, b2 = pos
                push!(T, [E(a1, b1), E(a1, b2), E(a2, b2)])
                push!(T, [E(a1, b1), E(a2, b2), E(a2, b1)])
            end
        end
    end

    # Project the vertices onto the level set, and smooth them

    V = [shell_project(p, c) for p in V]
    nb = [Int[] for _ in V]
    for t in T, (u, w) in ((t[1],t[2]), (t[2],t[3]), (t[3],t[1]))
        push!(nb[u], w)
        push!(nb[w], u)
    end
    nb = unique.(nb)
    for _ in 1:smooth
        W = similar(V)
        Threads.@threads for i in eachindex(V)
            m = sum(V[nb[i]]) / length(nb[i])
            _, dg = shell_G(V[i], c)
            nn = dg / norm(dg)
            d = m - V[i]
            d -= dot(d, nn) * nn
            W[i] = shell_project(V[i] + 0.5d, c)
        end
        V = W
    end

    # Orient the triangles along the gradient of G

    for t in T
        A, B, C = V[t[1]], V[t[2]], V[t[3]]
        _, dg = shell_G((A + B + C) / 3, c)
        if dot(cross(B - A, C - A), dg) < 0
            (t[2], t[3]) = (t[3], t[2])
        end
    end
    return [Vector(p) for p in V], T
end

"""
    V, T = refine_shell(V, T, c; tol=-0.01, maxit=10)

Refine a triangulation of the level set `{|F| = c}` until the vector field
crosses it inward at all sample points.

In every iteration, the function finds the triangles on which the largest
value of `surface_margins` exceeds `tol`, and splits all their edges at the
midpoints, which are projected onto the level set. The neighboring
triangles are split conformingly, according to the number of their split
edges. The refinement stops when no such triangle is left, after `maxit`
iterations, or when the number of such triangles more than doubles.
"""
function refine_shell(V, T, c; tol=-0.01, maxit=10)
    #
    # Refine a level set until it is transverse
    #

    V = [Vector{Float64}(v) for v in V]
    T = [copy(t) for t in T]
    nbad_prev = typemax(Int)
    key(u, w) = u < w ? (u, w) : (w, u)
    for it in 1:maxit

        # Find the triangles which are not transverse

        _, mx = surface_margins(V, T)
        bad = findall(>(tol), mx)
        isempty(bad) && break
        (it > 2) && (length(bad) > 2*nbad_prev) && break
        nbad_prev = length(bad)

        # Split their edges

        mid = Dict{Tuple{Int,Int},Int}()
        for k in bad, (u, w) in ((T[k][1],T[k][2]), (T[k][2],T[k][3]), (T[k][3],T[k][1]))
            get!(mid, key(u, w)) do
                push!(V, Vector(shell_project((V[u] + V[w]) / 2, c)))
                length(V)
            end
        end

        # Split all triangles with split edges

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
                # Rotate the triangle (p, q, s) such that the edge (p, q)
                # is split, and for two split edges also the edge (q, s)
                vs = [a, b, cc]
                r = findfirst(>(0), ms)
                if (nm == 2) && (ms[mod1(r+2, 3)] > 0) && (ms[mod1(r+1, 3)] == 0)
                    r = mod1(r+2, 3)
                end
                p, q, s = vs[r], vs[mod1(r+1,3)], vs[mod1(r+2,3)]
                mpq = ms[r]
                mqs = ms[mod1(r+1,3)]
                if nm == 1
                    append!(NT, [[p, mpq, s], [mpq, q, s]])
                else
                    append!(NT, [[p, mpq, s], [mpq, q, mqs], [mpq, mqs, s]])
                end
            end
        end
        T = NT
    end
    return V, T
end

# -----------------------------------------------------------------------------
# Isolating blocks at the equilibria
# -----------------------------------------------------------------------------

"""
    Q, nun = block_basis(p)

Compute a real eigenbasis of the linearization at the equilibrium `p`.

The columns of `Q` have unit length. The first column spans the
one-dimensional eigenspace, which is unstable for Morse index one and
stable for Morse index two. The other two columns span the complementary
invariant plane, and for a complex pair of eigenvalues they are the real
and the imaginary part of an eigenvector. The function also returns the
Morse index `nun`.
"""
function block_basis(p)
    A = knot_jacobian(p)
    E = eigen(A)
    λ = E.values
    Vv = E.vectors
    nun = count(e -> real(e) > 0, λ)
    if nun == 1
        k1 = findfirst(e -> real(e) > 0, λ)
    else
        k1 = findfirst(e -> real(e) < 0, λ)
    end
    v1 = normalize(real.(Vv[:, k1]))
    rest = setdiff(1:3, [k1])
    if abs(imag(λ[rest[1]])) > 1e-12
        v2 = real.(Vv[:, rest[1]])
        v3 = imag.(Vv[:, rest[1]])
    else
        v2 = real.(Vv[:, rest[1]])
        v3 = real.(Vv[:, rest[2]])
    end
    v2 = normalize(v2)
    v3 = normalize(v3)
    return hcat(v1, v2, v3), nun
end

"""
    V, T = block_surface(p, Q, a, b; nth=24, nr=4, nz=8)

Triangulate the boundary of a cylindrical isolating block at the
equilibrium `p`.

The block is the set of points `x = p + Q xi` with `|xi_1| <= a` and
`xi_2^2 + xi_3^2 <= b^2`, where `Q` is the basis of `block_basis`. Its
boundary consists of the side, with `nz` intervals along its axis, and the
two caps, which are polar grids with `nr` rings. Every ring has `nth`
points. The triangles are oriented with the normal pointing outward.
"""
function block_surface(p, Q, a, b; nth=24, nr=4, nz=8)
    #
    # The boundary of a cylindrical block
    #

    V = Vector{Vector{Float64}}()
    T = Vector{Vector{Int}}()
    X(x1, r, th) = p + Q*[x1, r*cos(th), r*sin(th)]

    # The side, with the rings j = 0, ..., nz at xi_1 = -a + 2a j/nz

    side = zeros(Int, nz+1, nth)
    for j in 0:nz, k in 1:nth
        push!(V, X(-a + 2a*j/nz, b, 2pi*(k-1)/nth))
        side[j+1, k] = length(V)
    end
    for j in 1:nz, k in 1:nth
        k2 = mod1(k+1, nth)
        push!(T, [side[j,k], side[j,k2], side[j+1,k2]])
        push!(T, [side[j,k], side[j+1,k2], side[j+1,k]])
    end

    # The caps, with the center, the rings at the radii b i/nr for
    # i = 1, ..., nr-1, and the last ring of the side

    for (x1, ring) in ((-a, side[1, :]), (a, side[nz+1, :]))
        push!(V, X(x1, 0.0, 0.0))
        c = length(V)
        rings = Vector{Vector{Int}}()
        for i in 1:nr-1
            r = Int[]
            for k in 1:nth
                push!(V, X(x1, b*i/nr, 2pi*(k-1)/nth))
                push!(r, length(V))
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
            k2 = mod1(k+1, nth)
            r0 = rings[i]
            r1 = rings[i+1]
            t1 = [r0[k], r1[k], r1[k2]]
            t2 = [r0[k], r1[k2], r0[k2]]
            push!(T, flip ? t1 : reverse(t1))
            push!(T, flip ? t2 : reverse(t2))
        end
    end
    return V, T
end
