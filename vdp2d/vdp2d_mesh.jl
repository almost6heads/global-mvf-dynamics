#
# vdp2d_mesh.jl
#
# The triangulation of Section 2.2 and its checks:
#
#   * Mesh2: planar triangle mesh (vertices, counterclockwise triangles,
#     edges with their adjacent triangles),
#   * domain_delaunay: quality constrained Delaunay triangulation
#     (DelaunayTriangulation.jl) of a polygonal domain, with closed
#     constraint polygons (firewalls) and open constraint polylines (dams),
#     which may share vertices; the boundary polygon is not split,
#   * to_complex: the ConleyDynamics simplicial complex and the coordinates
#     of its vertices, for create_planar_mvf,
#   * cell transitions with the rules of create_planar_mvf (ConleyDynamics
#     0.7.25): a vertex v enters every triangle whose corner at v contains
#     v + f(v); an edge enters the adjacent triangles on the side(s) where
#     the normal component of f, sampled at 10 interior points, is positive
#     (both sides if it changes sign or vanishes),
#   * checks of the boundary of X (strong entrance), of the firewalls, and
#     of the dams on the mesh, using these rules,
#   * Locator: point location.
#

using DelaunayTriangulation, Random, LinearAlgebra
using ConleyDynamics

struct Mesh2
    P::Matrix{Float64}      # 2 x nv vertex coordinates
    T::Matrix{Int}          # 3 x nt vertices of the triangles (counterclockwise)
    E::Matrix{Int}          # 2 x ne vertices of the edges (sorted)
    ET::Matrix{Int}         # 2 x ne adjacent triangles (0 = none)
    VT::Vector{Vector{Int}} # triangles at each vertex
end

nverts(m::Mesh2) = size(m.P, 2)
ntris(m::Mesh2) = size(m.T, 2)
tri_centroid(m::Mesh2, k) = (m.P[:, m.T[1, k]] + m.P[:, m.T[2, k]] + m.P[:, m.T[3, k]]) / 3

function Mesh2(P::AbstractMatrix, T::AbstractMatrix{<:Integer})
    P = Matrix{Float64}(P); T = Matrix{Int}(T)
    nv, nt = size(P, 2), size(T, 2)
    for k in 1:nt
        a, b, c = T[:, k]
        if (P[1, b] - P[1, a]) * (P[2, c] - P[2, a]) - (P[1, c] - P[1, a]) * (P[2, b] - P[2, a]) < 0
            T[2, k], T[3, k] = c, b
        end
    end
    edict = Dict{Tuple{Int,Int},Int}(); E = Tuple{Int,Int}[]; ET = Vector{Int}[]
    for k in 1:nt, i in 1:3
        key = minmax(T[i, k], T[mod1(i + 1, 3), k])
        j = get!(edict, key) do
            push!(E, key); push!(ET, Int[]); length(E)
        end
        push!(ET[j], k)
    end
    Em = zeros(Int, 2, length(E)); ETm = zeros(Int, 2, length(E))
    for j in eachindex(E)
        Em[:, j] .= E[j]
        for (i, k) in enumerate(ET[j]); ETm[i, j] = k; end
    end
    VT = [Int[] for _ in 1:nv]
    for k in 1:nt, i in 1:3; push!(VT[T[i, k]], k); end
    return Mesh2(P, T, Em, ETm, VT)
end

###############################################################################
# Constrained Delaunay triangulation
###############################################################################

_pid!(points, pdict, p) = get!(pdict, p) do
    push!(points, p); length(points)
end

"""
    domain_delaunay(bpoly; maxarea, min_angle=25.0, areafun=nothing, polys=[], paths=[], seed=1)

Quality triangulation of the polygon `bpoly` (counterclockwise vector of
tuples, first == last). The closed polygons `polys` (first == last) and the
open polylines `paths` become unions of edges; curves may share vertices
(identical coordinates). `areafun(x)` is a local bound for the area of a
triangle with centroid x. The random number generator is seeded, so the
mesh is reproducible.
"""
function domain_delaunay(bpoly; maxarea, min_angle=25.0, areafun=nothing, polys=[], paths=[], seed=1,
                         max_points=5_000_000)
    nb = length(bpoly) - 1
    points = bpoly[1:end-1]
    bnd = [collect(1:nb); 1]
    segs = Set{NTuple{2,Int}}()
    pdict = Dict(p => i for (i, p) in enumerate(points))
    for P in polys
        ids = [_pid!(points, pdict, P[k]) for k in 1:length(P)-1]
        for k in eachindex(ids); push!(segs, (ids[k], ids[mod1(k + 1, length(ids))])); end
    end
    for Q in paths
        ids = [_pid!(points, pdict, p) for p in Q]
        for k in 1:length(ids)-1; push!(segs, (ids[k], ids[k+1])); end
    end
    filter!(s -> !(s[1] <= nb && s[2] <= nb && (abs(s[1] - s[2]) == 1 || abs(s[1] - s[2]) == nb - 1)), segs)
    rng = Xoshiro(seed)
    tri = isempty(segs) ? triangulate(points; boundary_nodes=bnd, rng=rng) :
          triangulate(points; boundary_nodes=bnd, segments=segs, rng=rng)
    cc = if areafun === nothing
        (t, T) -> false
    else
        function (t, T)
            i, j, k = triangle_vertices(T)
            p, q, r = get_point(t, i), get_point(t, j), get_point(t, k)
            a = abs((getx(q) - getx(p)) * (gety(r) - gety(p)) - (getx(r) - getx(p)) * (gety(q) - gety(p))) / 2
            c = [(getx(p) + getx(q) + getx(r)) / 3, (gety(p) + gety(q) + gety(r)) / 3]
            return a > areafun(c)
        end
    end
    refine!(tri; min_angle=min_angle, max_area=maxarea, custom_constraint=cc, max_points=max_points, rng=rng)
    used = Dict{Int,Int}(); Pv = Vector{Vector{Float64}}(); Tv = Vector{NTuple{3,Int}}()
    id(i) = get!(used, i) do
        p = get_point(tri, i); push!(Pv, [getx(p), gety(p)]); length(Pv)
    end
    for t in each_solid_triangle(tri)
        i, j, k = triangle_vertices(t)
        push!(Tv, (id(i), id(j), id(k)))
    end
    return Mesh2(reduce(hcat, Pv), reduce(hcat, [collect(t) for t in Tv]))
end

"""
    to_complex(m; p=2)

The ConleyDynamics simplicial complex of the mesh over GF(p) (p = 0: the
rationals), the vertex coordinates in the format of create_planar_mvf, and
the map triangle => cell index.
"""
function to_complex(m::Mesh2; p::Int=2)
    nd = ndigits(nverts(m))
    labels = [lpad(string(i), nd, '0') for i in 1:nverts(m)]
    lc = create_simplicial_complex(labels, [Vector{Int}(m.T[:, k]) for k in 1:ntris(m)]; p=p)
    coords = [m.P[:, i] for i in 1:nverts(m)]
    vcell = [lc.indices[labels[v]] for v in 1:nverts(m)]
    key2cell = Dict{Vector{Int},Int}()
    for c in 1:lc.ncells
        lc.dimensions[c] == 2 || continue
        key2cell[sort([parse(Int, lc.labels[w]) for w in lefschetz_skeleton(lc, [c], 0)])] = c
    end
    tcell = [key2cell[sort(m.T[:, k])] for k in 1:ntris(m)]
    return lc, coords, tcell, vcell
end

###############################################################################
# Transitions of single cells (rules of create_planar_mvf)
###############################################################################

function _bary(p, p1, p2, p3)
    x, y = p; x1, y1 = p1; x2, y2 = p2; x3, y3 = p3
    d = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
    a = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / d
    b = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / d
    return a, b
end

"""
    vertex_targets(m, v, vf)

Triangles entered from the vertex v.
"""
function vertex_targets(m::Mesh2, v, vf)
    c0 = m.P[:, v]; tc0 = c0 + vf(c0); out = Int[]
    for k in m.VT[v]
        p1, p2 = [m.T[i, k] for i in 1:3 if m.T[i, k] != v]
        a, b = _bary(tc0, m.P[:, p1], m.P[:, p2], c0)
        (a >= 0.0 && b >= 0.0) && push!(out, k)
    end
    return out
end

"""
    edge_targets(m, j, vf; npts=10)

Triangles entered from the edge j, and whether the edge is one-sided.
"""
function edge_targets(m::Mesh2, j, vf; npts::Int=10)
    v1, v2 = m.E[1, j], m.E[2, j]
    p0 = m.P[:, v1]; pvec = m.P[:, v2] - p0; nvec = [-pvec[2], pvec[1]]
    pos = neg = zer = false
    for k in 1:npts
        f = vf(p0 + (k / (npts + 1)) * pvec); d = f[1] * nvec[1] + f[2] * nvec[2]
        d > 0 ? (pos = true) : d < 0 ? (neg = true) : (zer = true)
    end
    mid = p0 + pvec / 2; out = Int[]
    for k in m.ET[:, j]
        k == 0 && continue
        s = dot(tri_centroid(m, k) - mid, nvec)
        ((s > 0 && (pos || zer)) || (s < 0 && (neg || zer))) && push!(out, k)
    end
    return out, !((pos && neg) || zer)
end

###############################################################################
# Checks on the mesh
###############################################################################

_onseg(x, a, b) = (t = dot(x - a, b - a) / dot(b - a, b - a);
                   -1e-9 <= t <= 1 + 1e-9 && abs(_cross(b - a, x - a)) <= 1e-9 * norm(b - a)^2)

"""
    curve_edges(m, C; closed)

Mesh edges which lie on the polygon (closed = true) or polyline C, each with
the index of the segment of C which contains it.
"""
function curve_edges(m::Mesh2, C; closed::Bool)
    ns = closed ? length(C) : length(C) - 1
    lo = [minimum(p[1] for p in C), minimum(p[2] for p in C)] .- 1e-6
    hi = [maximum(p[1] for p in C), maximum(p[2] for p in C)] .+ 1e-6
    near(v) = all(lo .<= m.P[:, v] .<= hi)
    res = Tuple{Int,Int}[]
    for j in 1:size(m.E, 2)
        a, b = m.E[1, j], m.E[2, j]
        (near(a) && near(b)) || continue
        for i in 1:ns
            p, q = C[i], C[mod1(i + 1, length(C))]
            (_onseg(m.P[:, a], p, q) && _onseg(m.P[:, b], p, q)) && (push!(res, (j, i)); break)
        end
    end
    return res
end

"""
    boundary_check(m, vf, B)

The boundary of the mesh: number of boundary edges, whether all boundary
vertices lie on the polygon B, the smallest entrance margins of the
boundary edges (50 samples) and vertices, and the number of boundary edges
whose transition is not one-sided. Positive margins mean that every
boundary point is a strong entrance point (at the sample points).
"""
function boundary_check(m::Mesh2, vf, B)
    bedges = [j for j in 1:size(m.E, 2) if m.ET[2, j] == 0]
    nbr = Dict{Int,Vector{Int}}()
    for j in bedges, (a, b) in ((m.E[1, j], m.E[2, j]), (m.E[2, j], m.E[1, j]))
        push!(get!(nbr, a, Int[]), b)
    end
    loop = [first(keys(nbr))]
    while length(loop) < length(nbr)
        push!(loop, first(w for w in nbr[loop[end]] if length(loop) < 2 || w != loop[end-1]))
    end
    L = [m.P[:, v] for v in loop]
    A = sum(L[i][1] * L[mod1(i + 1, end)][2] - L[mod1(i + 1, end)][1] * L[i][2] for i in eachindex(L))
    A < 0 && (reverse!(loop); reverse!(L))
    onB = all(x -> any(i -> _onseg(x, B[i], B[mod1(i + 1, length(B))]), eachindex(B)), L)
    mg = polygon_margins(L, vf, :entrance; npts=50)
    twosided = count(j -> !edge_targets(m, j, vf)[2], bedges)
    return (edges=length(bedges), onB=onB, edge=mg.edge, vertex=mg.vertex, twosided=twosided, loop=loop)
end

"""
    firewall_check(m, vf, P, side)

Violations of the firewall property of the closed polygon P on the mesh:
edges on P whose transition is two-sided or enters a triangle on the wrong
side, and vertices on P which enter a triangle on the wrong side. The
correct side is the outside of P for side = :exit and the inside for
:entrance.
"""
function firewall_check(m::Mesh2, vf, P, side)
    good(k) = point_in_poly(tri_centroid(m, k), P) == (side == :entrance)
    ce = curve_edges(m, P; closed=true)
    ebad = count(((j, _),) -> (t = edge_targets(m, j, vf); !t[2] || !all(good, t[1])), ce)
    verts = unique(vcat([m.E[:, j] for (j, _) in ce]...))
    vbad = count(v -> !all(good, vertex_targets(m, v, vf)), verts)
    return (edges=length(ce), ebad=ebad, vbad=vbad)
end

"""
    dam_check(m, vf, D, side)

Violations of the firewall property of the dam D on the mesh: edges on D
whose transition is two-sided or enters a triangle on the wrong side of D,
and interior vertices of D which enter a triangle on the wrong side
(:exit = right of the direction of D, :entrance = left).
"""
function dam_check(m::Mesh2, vf, D, side)
    sg = side == :exit ? -1 : 1
    ce = curve_edges(m, D; closed=false)
    ebad = 0; dverts = Dict{Int,Int}()
    for (j, i) in ce
        t = edge_targets(m, j, vf); mid = (m.P[:, m.E[1, j]] + m.P[:, m.E[2, j]]) / 2; d = D[i+1] - D[i]
        (t[2] && all(k -> sg * _cross(d, tri_centroid(m, k) - mid) > 0, t[1])) || (ebad += 1)
        for v in m.E[:, j]; dverts[v] = i; end
    end
    # side of the point c at the vertex x of D: at an interior point of a
    # segment, the side of the segment; at a vertex D[i] of the polyline,
    # the side of the corner formed by D[i-1], D[i], D[i+1]
    ang(w) = mod(atan(w[2], w[1]), 2pi)
    function onside(x, i, c)
        k = findfirst(l -> norm(x - D[l]) < 1e-12, (i, i + 1))
        k === nothing && return sg * _cross(D[i+1] - D[i], c - x) > 0
        l = (i, i + 1)[k]
        (l == 1 || l == length(D)) && return sg * _cross(D[i+1] - D[i], c - x) > 0
        b = ang(D[l+1] - x); a = ang(D[l-1] - x); t = ang(c - x)
        left = mod(t - b, 2pi) < mod(a - b, 2pi)              # counterclockwise from forward to backward
        return sg > 0 ? left : !left
    end
    vbad = 0
    for (v, i) in dverts
        x = m.P[:, v]
        (norm(x - D[1]) < 1e-12 || norm(x - D[end]) < 1e-12) && continue
        all(k -> onside(x, i, tri_centroid(m, k)), vertex_targets(m, v, vf)) || (vbad += 1)
    end
    return (edges=length(ce), ebad=ebad, vbad=vbad)
end

###############################################################################
# Point location
###############################################################################

struct Locator
    m::Mesh2
    lo::Vector{Float64}
    h::Vector{Float64}
    n::Int
    b::Dict{NTuple{2,Int},Vector{Int}}
end

function Locator(m::Mesh2)
    lo = vec(minimum(m.P; dims=2)); hi = vec(maximum(m.P; dims=2))
    n = max(1, round(Int, sqrt(ntris(m) / 2))); h = (hi - lo) ./ n .* (1 + 1e-12)
    key(x) = Tuple(clamp.(floor.(Int, (x - lo) ./ h), 0, n - 1))
    b = Dict{NTuple{2,Int},Vector{Int}}()
    for k in 1:ntris(m)
        Q = m.P[:, m.T[:, k]]
        k1 = key(vec(minimum(Q; dims=2))); k2 = key(vec(maximum(Q; dims=2)))
        for i in k1[1]:k2[1], j in k1[2]:k2[2]; push!(get!(b, (i, j), Int[]), k); end
    end
    return Locator(m, lo, h, n, b)
end

"""
    locate(L, x)

Index of a triangle containing x, or 0.
"""
function locate(L::Locator, x; tol=1e-12)
    key = Tuple(clamp.(floor.(Int, (x - L.lo) ./ L.h), 0, L.n - 1))
    m = L.m
    for k in get(L.b, key, Int[])
        p0 = m.P[:, m.T[1, k]]; p1 = m.P[:, m.T[2, k]]; p2 = m.P[:, m.T[3, k]]
        c = hcat(p1 - p0, p2 - p0) \ (x - p0)
        (all(c .>= -tol) && sum(c) <= 1 + tol) && return k
    end
    return 0
end
