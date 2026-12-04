#
# vdp2d_model.jl
#
# The van der Pol oscillator (eq:vdp) and the curves of Section 2.2:
#
#   * vdp_vf, vdp_jac, vdp_cycle: vector field, Jacobian (central
#     differences), and the limit cycle (forward integration),
#   * rotated vector fields f_alpha = R_alpha f: periodic orbits Gamma_alpha
#     on a ray from the equilibrium, found by scanning and bisection of the
#     return map (rotated_orbit), and their polygons (cycle_polygon),
#   * margins of polygons and polylines: the angle between f and the curve
#     at sample points of every edge and at every vertex (edge_margin,
#     vertex_margin, polygon_side, polyline_side),
#   * dams: arcs of orbits of f_beta between two firewalls (make_dam), and
#     the dam which spirals into the equilibrium (make_inner_dam).
#
# All orbits are traced in arc length, i.e., along f_alpha / |f_alpha|, with
# the classical Runge-Kutta method.
#

using LinearAlgebra

vdp_vf(z, mu) = [z[2], mu * (1 - z[1]^2) * z[2] - z[1]]

function vdp_jac(f, x)
    n = length(x); J = zeros(n, n)
    for j in 1:n
        d = 1e-7 * max(1.0, abs(x[j])); e = zeros(n); e[j] = d
        J[:, j] = (f(x + e) - f(x - e)) / (2d)
    end
    return J
end

"""
    vdp_cycle(mu; dt=1e-3, n=400)

`n` points on the limit cycle (forward RK4 from (2, 0) until it has
converged, then one period between two upward crossings of y = 0) and the
period.
"""
function vdp_cycle(mu; dt=1e-3, n::Int=400)
    f(z) = vdp_vf(z, mu)
    step(x) = (k1 = f(x); k2 = f(x + dt / 2 * k1); k3 = f(x + dt / 2 * k2); k4 = f(x + dt * k3);
               x + dt / 6 * (k1 + 2k2 + 2k3 + k4))
    x = [2.0, 0.0]
    for _ in 1:round(Int, 60 / dt); x = step(x); end
    while !(x[2] < 0 && step(x)[2] >= 0); x = step(x); end
    x = step(x); X = [copy(x)]
    while true
        xn = step(x)
        (x[2] < 0 && xn[2] >= 0 && length(X) > 10) && break
        push!(X, xn); x = xn
    end
    T = length(X) * dt
    idx = round.(Int, range(1, length(X); length=n + 1))[1:end-1]
    return X[idx], T
end

###############################################################################
# Rotated vector fields
###############################################################################

rot2(a) = [cos(a) -sin(a); sin(a) cos(a)]

function _rk4_unit(g, x, ds)
    k1 = g(x); k2 = g(x + ds / 2 * k1); k3 = g(x + ds / 2 * k2); k4 = g(x + ds * k3)
    return x + ds / 6 * (k1 + 2k2 + 2k3 + k4)
end

"""
    trace_return(vf, alpha, seed, u, s; ds, maxlen, inside)

Start at seed + s u (u a unit vector) and follow f_alpha in arc length with
steps `ds` until the half-line {seed + t u, t > 0} is crossed again in the
same direction. Returns (s', polyline), or (NaN, polyline) if the curve
leaves the domain (`inside(x)` false) or exceeds the length `maxlen`.
"""
function trace_return(vf, alpha, seed, u, s; ds, maxlen, inside=x -> true)
    Rm = rot2(alpha)
    g(x) = (f = Rm * vf(x); nf = norm(f); nf > 0 ? f / nf : f)
    nrm = [-u[2], u[1]]
    x = seed + s * u
    dir0 = sign(dot(g(x), nrm)); dir0 == 0 && return NaN, [x]
    pts = [copy(x)]; len = 0.0
    side(y) = dot(y - seed, nrm)
    while len < maxlen
        xn = _rk4_unit(g, x, ds); len += ds
        (inside(xn) && all(isfinite, xn)) || return NaN, pts
        if len > 4ds && side(x) * dir0 < 0 && side(xn) * dir0 >= 0
            a = side(x); b = side(xn); lam = a / (a - b)
            xc = x + lam * (xn - x); tc = dot(xc - seed, u)
            if tc > 0
                push!(pts, xc); return tc, pts
            end
        end
        push!(pts, xn); x = xn
    end
    return NaN, pts
end

"""
    rotated_orbits(vf, alpha, seed, u; smin, smax, n, ds, maxlen, inside)

Periodic orbits of f_alpha crossing the ray seed + s u with s in
[smin, smax]: sign changes of P(s) - s on a logarithmic grid of `n` values,
refined by bisection. Returns a vector of (s, polyline).
"""
function rotated_orbits(vf, alpha, seed, u; smin, smax, n::Int=120, ds, maxlen, inside=x -> true, tol=1e-10)
    ss = exp.(range(log(smin), log(smax); length=n))
    gs = [first(trace_return(vf, alpha, seed, u, s; ds=ds, maxlen=maxlen, inside=inside)) - s for s in ss]
    res = []
    for i in 1:n-1
        (isfinite(gs[i]) && isfinite(gs[i+1]) && gs[i] * gs[i+1] < 0) || continue
        a, b, ga = ss[i], ss[i+1], gs[i]
        for _ in 1:60
            c = (a + b) / 2
            gc = first(trace_return(vf, alpha, seed, u, c; ds=ds, maxlen=maxlen, inside=inside)) - c
            isfinite(gc) || break
            (gc * ga < 0) ? (b = c) : (a = c; ga = gc)
            b - a < tol * max(1.0, b) && break
        end
        s = (a + b) / 2
        _, pts = trace_return(vf, alpha, seed, u, s; ds=ds, maxlen=maxlen, inside=inside)
        push!(res, (s=s, pts=pts))
    end
    return res
end

"""
    resample_closed(P, K)

K points equally spaced in arc length along the closed polygon P.
"""
function resample_closed(P, K)
    n = length(P); L = [norm(P[mod1(i + 1, n)] - P[i]) for i in 1:n]; tot = sum(L)
    Q = Vector{Vector{Float64}}(); i = 1; acc = 0.0
    for k in 0:K-1
        t = k * tot / K
        while acc + L[i] < t
            acc += L[i]; i += 1
        end
        lam = (t - acc) / L[i]
        push!(Q, P[i] + lam * (P[mod1(i + 1, n)] - P[i]))
    end
    return Q
end

"""
    resample_open(pts, h)

Polyline through the first and the last point of `pts` with interior points
equally spaced in arc length, spacing about `h`.
"""
function resample_open(pts, h)
    L = [0.0; cumsum([norm(pts[i+1] - pts[i]) for i in 1:length(pts)-1])]
    n = max(1, round(Int, L[end] / h)); Q = [copy(pts[1])]; i = 1
    for k in 1:n-1
        t = k * L[end] / n
        while L[i+1] < t; i += 1; end
        lam = (t - L[i]) / (L[i+1] - L[i]); push!(Q, pts[i] + lam * (pts[i+1] - pts[i]))
    end
    push!(Q, copy(pts[end]))
    return Q
end

"""
    cycle_polygon(pts, h)

Counterclockwise polygon with vertices spaced about `h` in arc length along
the closed polyline `pts` (whose last point is close to the first).
"""
function cycle_polygon(pts, h)
    P = resample_closed(pts[1:end-1], max(8, round(Int, sum(norm(pts[i+1] - pts[i]) for i in 1:length(pts)-1) / h)))
    A = sum(P[i][1] * P[mod1(i + 1, length(P))][2] - P[mod1(i + 1, length(P))][1] * P[i][2] for i in eachindex(P))
    return A < 0 ? reverse(P) : P
end

###############################################################################
# Margins
###############################################################################

# Edge from p to q: smallest value of s * (f . n) / |f| at npts interior
# sample points, where n is the right normal and s = 1 for :exit (f points
# to the right, i.e., out of a counterclockwise polygon), s = -1 for
# :entrance.
function edge_margin(p, q, vf, side; npts::Int=10)
    t = q - p; nt = norm(t); nt == 0 && return -1.0
    nr = [t[2], -t[1]] / nt; sgn = side == :exit ? 1.0 : -1.0
    mn = Inf
    for k in 1:npts
        f = vf(p + (k / (npts + 1)) * t); nf = norm(f)
        mn = min(mn, sgn * dot(f, nr) / (nf > 0 ? nf : 1.0))
    end
    return mn
end

# Vertex v with neighbors u (before) and w (after): angular distance of f(v)
# from the boundary of the admissible wedge (negative if outside).
function vertex_margin(u, v, w, vf, side)
    f = vf(v)
    ang(x) = mod(atan(x[2], x[1]), 2pi)
    au = ang(u - v); aw = ang(w - v); af = ang(f)
    lo, hi = side == :exit ? (au, aw) : (aw, au)
    width = mod(hi - lo, 2pi); x = mod(af - lo, 2pi)
    return x < width ? min(x, width - x) : -min(x - width, 2pi - x)
end

function poly_simple(P)
    n = length(P)
    for i in 1:n, j in i+2:n
        (i == 1 && j == n) && continue
        _seg_intersect(P[i], P[mod1(i + 1, n)], P[j], P[mod1(j + 1, n)]) === nothing || return false
    end
    return true
end

"""
    polygon_margins(P, vf, side; npts=50)

Smallest edge margin (`npts` samples per edge) and vertex margin of the
closed polygon P for the given side.
"""
polygon_margins(P, vf, side; npts::Int=50) =
    (edge=minimum(edge_margin(P[i], P[mod1(i + 1, length(P))], vf, side; npts=npts) for i in eachindex(P)),
     vertex=minimum(vertex_margin(P[mod1(i - 1, length(P))], P[i], P[mod1(i + 1, length(P))], vf, side) for i in eachindex(P)))

"""
    polygon_side(P, vf; npts=50)

:exit or :entrance if f crosses the simple polygon P in this direction at
all `npts` sample points of every edge and at every vertex, :none otherwise.
"""
function polygon_side(P, vf; npts::Int=50)
    poly_simple(P) || return :none
    for side in (:exit, :entrance)
        m = polygon_margins(P, vf, side; npts=npts)
        (m.edge > 0 && m.vertex > 0) && return side
    end
    return :none
end

"""
    point_in_poly(x, P)

Even-odd test for the closed polygon `P` (vector of points, not repeated).
"""
function point_in_poly(x, P)
    inside = false; n = length(P)
    for k in 1:n
        p, q = P[k], P[mod1(k + 1, n)]
        if (p[2] > x[2]) != (q[2] > x[2])
            xc = p[1] + (x[2] - p[2]) * (q[1] - p[1]) / (q[2] - p[2]); x[1] < xc && (inside = !inside)
        end
    end
    return inside
end

###############################################################################
# Dams
###############################################################################

_cross(a, b) = a[1] * b[2] - a[2] * b[1]

function _seg_intersect(p, q, a, b)
    d = _cross(q - p, b - a); d == 0 && return nothing
    t = _cross(a - p, b - a) / d; s = _cross(a - p, q - p) / d
    (0 <= t <= 1 && 0 <= s <= 1) ? (t, s) : nothing
end

"""
    make_dam(vf, beta, Pup, Pdown, i0, h; hp=h, ds=h/8, maxlen=100.0)

Trace the orbit of f_beta (arc length, RK4) from the vertex `Pup[i0]` of the
upstream firewall until it crosses the downstream firewall `Pdown`. The
crossing point is inserted into `Pdown` (a vertex closer than hp/4 is
replaced; hp = spacing of Pdown), so that the dam ends on a vertex of the
returned polygon. Returns (dam polyline with spacing about h, new Pdown),
or nothing.
"""
function make_dam(vf, beta, Pup, Pdown, i0, h; hp=h, ds=h / 8, maxlen=100.0)
    Rm = rot2(beta)
    g(x) = (f = Rm * vf(x); f / norm(f))
    x = copy(Pup[i0]); pts = [copy(x)]; ins0 = point_in_poly(x, Pdown); len = 0.0; n = length(Pdown)
    while len < maxlen
        xn = _rk4_unit(g, x, ds); len += ds
        if point_in_poly(xn, Pdown) != ins0
            for i in 1:n
                r = _seg_intersect(x, xn, Pdown[i], Pdown[mod1(i + 1, n)]); r === nothing && continue
                xc = x + r[1] * (xn - x)
                push!(pts, xc)
                D = resample_open(pts, h); D[end] = xc
                P = [copy(p) for p in Pdown]; j = mod1(i + 1, n)
                if norm(P[j] - xc) < hp / 4
                    P[j] = xc
                elseif norm(P[i] - xc) < hp / 4
                    P[i] = xc
                else
                    insert!(P, i + 1, xc)
                end
                return D, P
            end
            return nothing
        end
        push!(pts, xn); x = xn
    end
    return nothing
end

"""
    make_inner_dam(vf, beta, P, i0, h; seed, r0, ds=h/8, maxlen=100.0)

Dam inside the innermost exit firewall P around the equilibrium `seed`: the
orbit of f_beta traced backward from the vertex P[i0] until it is within
`r0` of the seed. For |beta| below the angle at which the trace of the
linearization of f_beta at the seed vanishes, the seed is still an unstable
focus of f_beta, and the backward orbit spirals into it. Returns the
polyline from its free end to P[i0], or nothing.
"""
function make_inner_dam(vf, beta, P, i0, h; seed, r0, ds=h / 8, maxlen=100.0)
    Rm = rot2(beta)
    g(x) = (f = Rm * vf(x); -f / norm(f))
    x = copy(P[i0]); pts = [copy(x)]; len = 0.0
    while len < maxlen
        x = _rk4_unit(g, x, ds); len += ds; push!(pts, x)
        point_in_poly(x, P) || return nothing
        norm(x - seed) < r0 && return reverse(resample_open(pts, h))
    end
    return nothing
end

"""
    polyline_side(D, vf; npts=50)

Side (:exit = f crosses to the right of the direction of D, :entrance = to
the left, :none) and the smallest edge, interior vertex, and start margins
for that side. The start margin is the one of f at the first point against
the first segment.
"""
function polyline_side(D, vf; npts::Int=50)
    n = length(D)
    for side in (:exit, :entrance)
        em = minimum(edge_margin(D[i], D[i+1], vf, side; npts=npts) for i in 1:n-1)
        vm = n > 2 ? minimum(vertex_margin(D[i-1], D[i], D[i+1], vf, side) for i in 2:n-1) : Inf
        d = D[2] - D[1]; f = vf(D[1])
        st = (side == :exit ? -1 : 1) * _cross(d, f) / (norm(d) * norm(f))
        (em > 0 && vm > 0 && st > 0) && return (side=side, edge=em, vertex=vm, start=st)
    end
    return (side=:none, edge=NaN, vertex=NaN, start=NaN)
end
