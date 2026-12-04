#
# vdp2d_model.jl
#
# The van der Pol oscillator (3) of the paper and the curves of Section 2.2:
#
#   * vdp_vf, vdp_jac, vdp_cycle: the vector field, its Jacobian (central
#     differences), and the limit cycle (forward integration),
#   * rotated vector fields f_alpha = R_alpha f: their periodic orbits
#     Gamma_alpha on a ray from the equilibrium, found by scanning and
#     bisection of the return map (rotated_orbits), and their polygons
#     (cycle_polygon),
#   * margins of polygons and polylines: the angle between f and the curve
#     at sample points of every edge and at every vertex (edge_margin,
#     vertex_margin, polygon_side, polyline_side),
#   * dams: arcs of orbits of f_beta between two firewalls (make_dam), and
#     the dam which spirals into the equilibrium (make_inner_dam).
#
# All orbits are traced in arc length, i.e., along f_alpha / |f_alpha|,
# with the classical Runge-Kutta method.
#

using LinearAlgebra

"""
    f = vdp_vf(z, mu)

Evaluate the van der Pol vector field `(y, mu (1 - x^2) y - x)` at the
point `z = (x, y)`.
"""
vdp_vf(z, mu) = [z[2], mu * (1 - z[1]^2) * z[2] - z[1]]

"""
    J = vdp_jac(f, x)

Approximate the Jacobian matrix of the vector field `f` at `x` by central
differences.
"""
function vdp_jac(f, x)
    n = length(x)
    J = zeros(n, n)
    for j in 1:n
        d = 1e-7 * max(1.0, abs(x[j]))
        e = zeros(n)
        e[j] = d
        J[:, j] = (f(x + e) - f(x - e)) / (2d)
    end
    return J
end

"""
    Z, T = vdp_cycle(mu; dt=1e-3, n=400)

Compute `n` points `Z` on the limit cycle and its period `T`.

The orbit of `(2, 0)` is integrated forward with the classical Runge-Kutta
method with step `dt` until it has converged to the limit cycle. Then one
period between two upward crossings of the x-axis is recorded, and `n`
points are selected from it.
"""
function vdp_cycle(mu; dt=1e-3, n::Int=400)
    #
    # The limit cycle and its period
    #

    f(z) = vdp_vf(z, mu)
    function step(x)
        k1 = f(x)
        k2 = f(x + dt / 2 * k1)
        k3 = f(x + dt / 2 * k2)
        k4 = f(x + dt * k3)
        return x + dt / 6 * (k1 + 2k2 + 2k3 + k4)
    end

    # Converge to the cycle, and stop at an upward crossing of y = 0

    x = [2.0, 0.0]
    for _ in 1:round(Int, 60 / dt)
        x = step(x)
    end
    while !(x[2] < 0 && step(x)[2] >= 0)
        x = step(x)
    end

    # Record one period

    x = step(x)
    X = [copy(x)]
    while true
        xn = step(x)
        if (x[2] < 0) && (xn[2] >= 0) && (length(X) > 10)
            break
        end
        push!(X, xn)
        x = xn
    end
    T = length(X) * dt
    idx = round.(Int, range(1, length(X); length=n + 1))[1:end-1]
    return X[idx], T
end

# -----------------------------------------------------------------------------
# Rotated vector fields
# -----------------------------------------------------------------------------

"""
    R = rot2(a)

Compute the matrix of the rotation by the angle `a`.
"""
rot2(a) = [cos(a) -sin(a); sin(a) cos(a)]

"""
    x = rk4_step(g, x, ds)

Perform one step of the classical Runge-Kutta method with step `ds` for the
vector field `g`.
"""
function rk4_step(g, x, ds)
    k1 = g(x)
    k2 = g(x + ds / 2 * k1)
    k3 = g(x + ds / 2 * k2)
    k4 = g(x + ds * k3)
    return x + ds / 6 * (k1 + 2k2 + 2k3 + k4)
end

"""
    s, pts = trace_return(vf, alpha, seed, u, s; ds, maxlen, inside=x -> true)

Compute the return map of the rotated vector field `f_alpha` on a ray.

The ray is `{seed + t u, t > 0}` for a unit vector `u`. The orbit of
`f_alpha` through `seed + s u` is followed in arc length with steps `ds`
until it crosses the ray again in the same direction. The function returns
the new value of `s` and the polyline `pts` of the orbit. If the orbit
leaves the domain (`inside(x)` is false) or exceeds the length `maxlen`,
the first result is `NaN`.
"""
function trace_return(vf, alpha, seed, u, s; ds, maxlen, inside=x -> true)
    #
    # The return map of f_alpha on a ray
    #

    Rm = rot2(alpha)
    function g(x)
        f = Rm * vf(x)
        nf = norm(f)
        return nf > 0 ? f / nf : f
    end
    nrm = [-u[2], u[1]]
    x = seed + s * u
    dir0 = sign(dot(g(x), nrm))
    dir0 == 0 && return NaN, [x]
    pts = [copy(x)]
    len = 0.0
    side(y) = dot(y - seed, nrm)

    # Follow the orbit until it crosses the ray in the same direction

    while len < maxlen
        xn = rk4_step(g, x, ds)
        len += ds
        (inside(xn) && all(isfinite, xn)) || return NaN, pts
        if (len > 4ds) && (side(x) * dir0 < 0) && (side(xn) * dir0 >= 0)
            a = side(x)
            b = side(xn)
            lam = a / (a - b)
            xc = x + lam * (xn - x)
            tc = dot(xc - seed, u)
            if tc > 0
                push!(pts, xc)
                return tc, pts
            end
        end
        push!(pts, xn)
        x = xn
    end
    return NaN, pts
end

"""
    orbits = rotated_orbits(vf, alpha, seed, u; smin, smax, n=120, ds, maxlen,
                            inside=x -> true, tol=1e-10)

Find the periodic orbits of the rotated vector field `f_alpha` which cross
a ray.

The ray is `{seed + s u}` with `s` in `[smin, smax]`. The function looks
for sign changes of `P(s) - s`, where `P` is the return map of
`trace_return`, on a logarithmic grid of `n` values, and refines them by
bisection up to the relative tolerance `tol`. It returns a vector of named
tuples `(s, pts)` with the crossing `s` and the polyline `pts` of every
periodic orbit.
"""
function rotated_orbits(vf, alpha, seed, u; smin, smax, n::Int=120, ds, maxlen,
                        inside=x -> true, tol=1e-10)
    #
    # Periodic orbits of f_alpha on a ray
    #

    ret(s) = first(trace_return(vf, alpha, seed, u, s; ds=ds, maxlen=maxlen, inside=inside))
    ss = exp.(range(log(smin), log(smax); length=n))
    gs = [ret(s) - s for s in ss]
    res = []
    for i in 1:n-1
        (isfinite(gs[i]) && isfinite(gs[i+1]) && gs[i] * gs[i+1] < 0) || continue

        # Bisection

        a, b, ga = ss[i], ss[i+1], gs[i]
        for _ in 1:60
            c = (a + b) / 2
            gc = ret(c) - c
            isfinite(gc) || break
            if gc * ga < 0
                b = c
            else
                a = c
                ga = gc
            end
            b - a < tol * max(1.0, b) && break
        end
        s = (a + b) / 2
        _, pts = trace_return(vf, alpha, seed, u, s; ds=ds, maxlen=maxlen, inside=inside)
        push!(res, (s=s, pts=pts))
    end
    return res
end

"""
    Q = resample_closed(P, K)

Compute `K` points which are equally spaced in arc length along the closed
polygon `P`, starting at its first point.
"""
function resample_closed(P, K)
    n = length(P)
    L = [norm(P[mod1(i + 1, n)] - P[i]) for i in 1:n]
    tot = sum(L)
    Q = Vector{Vector{Float64}}()
    i = 1
    acc = 0.0
    for k in 0:K-1
        t = k * tot / K
        while acc + L[i] < t
            acc += L[i]
            i += 1
        end
        lam = (t - acc) / L[i]
        push!(Q, P[i] + lam * (P[mod1(i + 1, n)] - P[i]))
    end
    return Q
end

"""
    Q = resample_open(pts, h)

Resample the polyline `pts` with spacing about `h` in arc length.

The result starts at the first and ends at the last point of `pts`, and
its interior points are equally spaced in arc length.
"""
function resample_open(pts, h)
    L = [0.0; cumsum([norm(pts[i+1] - pts[i]) for i in 1:length(pts)-1])]
    n = max(1, round(Int, L[end] / h))
    Q = [copy(pts[1])]
    i = 1
    for k in 1:n-1
        t = k * L[end] / n
        while L[i+1] < t
            i += 1
        end
        lam = (t - L[i]) / (L[i+1] - L[i])
        push!(Q, pts[i] + lam * (pts[i+1] - pts[i]))
    end
    push!(Q, copy(pts[end]))
    return Q
end

"""
    P = cycle_polygon(pts, h)

Convert the closed polyline `pts`, whose last point is close to the first
one, into a counterclockwise polygon with vertices spaced about `h` in arc
length.
"""
function cycle_polygon(pts, h)
    len = sum(norm(pts[i+1] - pts[i]) for i in 1:length(pts)-1)
    P = resample_closed(pts[1:end-1], max(8, round(Int, len / h)))
    n = length(P)
    A = sum(P[i][1] * P[mod1(i + 1, n)][2] - P[mod1(i + 1, n)][1] * P[i][2] for i in eachindex(P))
    return A < 0 ? reverse(P) : P
end

# -----------------------------------------------------------------------------
# Margins
# -----------------------------------------------------------------------------

"""
    m = edge_margin(p, q, vf, side; npts=10)

Compute the margin of the vector field on the edge from `p` to `q`.

The margin is the smallest value of `s (f . n) / |f|` at `npts` interior
sample points, where `n` is the unit normal to the right of the edge, and
`s = 1` for `side = :exit` (`f` points to the right, i.e., out of a
counterclockwise polygon) and `s = -1` for `side = :entrance`.
"""
function edge_margin(p, q, vf, side; npts::Int=10)
    t = q - p
    nt = norm(t)
    nt == 0 && return -1.0
    nr = [t[2], -t[1]] / nt
    sgn = side == :exit ? 1.0 : -1.0
    mn = Inf
    for k in 1:npts
        f = vf(p + (k / (npts + 1)) * t)
        nf = norm(f)
        mn = min(mn, sgn * dot(f, nr) / (nf > 0 ? nf : 1.0))
    end
    return mn
end

"""
    m = vertex_margin(u, v, w, vf, side)

Compute the margin of the vector field at the vertex `v` of a polygon with
the neighbors `u` (before) and `w` (after).

The margin is the angular distance of `f(v)` from the boundary of the wedge
of admissible directions, i.e., the directions which point out of the
polygon for `side = :exit` and into it for `side = :entrance`. It is
negative if `f(v)` lies outside the wedge.
"""
function vertex_margin(u, v, w, vf, side)
    f = vf(v)
    ang(x) = mod(atan(x[2], x[1]), 2pi)
    au = ang(u - v)
    aw = ang(w - v)
    af = ang(f)
    lo, hi = side == :exit ? (au, aw) : (aw, au)
    width = mod(hi - lo, 2pi)
    x = mod(af - lo, 2pi)
    return x < width ? min(x, width - x) : -min(x - width, 2pi - x)
end

"""
    simple = poly_simple(P)

Check whether the closed polygon `P` has no self-intersections.
"""
function poly_simple(P)
    n = length(P)
    for i in 1:n, j in i+2:n
        (i == 1 && j == n) && continue
        if seg_intersect(P[i], P[mod1(i + 1, n)], P[j], P[mod1(j + 1, n)]) !== nothing
            return false
        end
    end
    return true
end

"""
    m = polygon_margins(P, vf, side; npts=50)

Compute the smallest edge margin (with `npts` sample points per edge) and
the smallest vertex margin of the closed polygon `P` for the given side,
as a named tuple `(edge, vertex)`.
"""
function polygon_margins(P, vf, side; npts::Int=50)
    n = length(P)
    edge = minimum(edge_margin(P[i], P[mod1(i + 1, n)], vf, side; npts=npts) for i in eachindex(P))
    vertex = minimum(vertex_margin(P[mod1(i - 1, n)], P[i], P[mod1(i + 1, n)], vf, side)
                     for i in eachindex(P))
    return (edge=edge, vertex=vertex)
end

"""
    side = polygon_side(P, vf; npts=50)

Determine the direction in which the vector field crosses the simple
closed polygon `P`.

The result is `:exit` or `:entrance` if `f` crosses `P` in this direction
at all `npts` sample points of every edge and at every vertex, and `:none`
otherwise.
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
    inside = point_in_poly(x, P)

Check whether the point `x` lies inside the closed polygon `P` (a vector of
points, the first one not repeated), with the even-odd rule.
"""
function point_in_poly(x, P)
    inside = false
    n = length(P)
    for k in 1:n
        p, q = P[k], P[mod1(k + 1, n)]
        if (p[2] > x[2]) != (q[2] > x[2])
            xc = p[1] + (x[2] - p[2]) * (q[1] - p[1]) / (q[2] - p[2])
            if x[1] < xc
                inside = !inside
            end
        end
    end
    return inside
end

# -----------------------------------------------------------------------------
# Dams
# -----------------------------------------------------------------------------

"""
    c = cross2(a, b)

Compute the cross product `a[1] b[2] - a[2] b[1]` of two plane vectors.
"""
cross2(a, b) = a[1] * b[2] - a[2] * b[1]

"""
    ts = seg_intersect(p, q, a, b)

Intersect the segments from `p` to `q` and from `a` to `b`.

The result is the pair `(t, s)` of the parameters of the intersection point
`p + t (q - p) = a + s (b - a)`, or `nothing` if the segments do not
intersect or are parallel.
"""
function seg_intersect(p, q, a, b)
    d = cross2(q - p, b - a)
    d == 0 && return nothing
    t = cross2(a - p, b - a) / d
    s = cross2(a - p, q - p) / d
    return (0 <= t <= 1 && 0 <= s <= 1) ? (t, s) : nothing
end

"""
    D, Pdown = make_dam(vf, beta, Pup, Pdown, i0, h; hp=h, ds=h/8, maxlen=100.0)

Construct a dam between two firewalls from an orbit of the rotated vector
field `f_beta`.

The orbit is traced in arc length with the classical Runge-Kutta method,
starting at the vertex `Pup[i0]` of the upstream firewall, until it crosses
the downstream firewall `Pdown`. The crossing point is inserted into
`Pdown`, or it replaces a vertex closer than `hp/4`, where `hp` is the
spacing of `Pdown`. Hence the dam ends at a vertex of the new downstream
firewall. The function returns the dam as a polyline with spacing about
`h`, and the new downstream firewall, or `nothing` if no crossing is found.
"""
function make_dam(vf, beta, Pup, Pdown, i0, h; hp=h, ds=h / 8, maxlen=100.0)
    #
    # A dam between two firewalls
    #

    Rm = rot2(beta)
    g(x) = (f = Rm * vf(x); f / norm(f))
    x = copy(Pup[i0])
    pts = [copy(x)]
    ins0 = point_in_poly(x, Pdown)
    len = 0.0
    n = length(Pdown)
    while len < maxlen
        xn = rk4_step(g, x, ds)
        len += ds
        if point_in_poly(xn, Pdown) != ins0

            # Find the crossed edge of the downstream firewall, and insert
            # the crossing point

            for i in 1:n
                r = seg_intersect(x, xn, Pdown[i], Pdown[mod1(i + 1, n)])
                r === nothing && continue
                xc = x + r[1] * (xn - x)
                push!(pts, xc)
                D = resample_open(pts, h)
                D[end] = xc
                P = [copy(p) for p in Pdown]
                j = mod1(i + 1, n)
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
        push!(pts, xn)
        x = xn
    end
    return nothing
end

"""
    D = make_inner_dam(vf, beta, P, i0, h; seed, r0, ds=h/8, maxlen=100.0)

Construct the dam inside the innermost exit firewall `P` around the
equilibrium `seed`.

The dam is the orbit of `f_beta`, traced backward from the vertex `P[i0]`
until it is within the distance `r0` of the seed. For `|beta|` below the
angle at which the trace of the linearization of `f_beta` at the seed
vanishes, the seed is still an unstable focus of `f_beta`, and the
backward orbit spirals into it. The function returns the polyline with
spacing about `h` from its free end to `P[i0]`, or `nothing` if the orbit
leaves the firewall or is too long.
"""
function make_inner_dam(vf, beta, P, i0, h; seed, r0, ds=h / 8, maxlen=100.0)
    Rm = rot2(beta)
    g(x) = (f = Rm * vf(x); -f / norm(f))
    x = copy(P[i0])
    pts = [copy(x)]
    len = 0.0
    while len < maxlen
        x = rk4_step(g, x, ds)
        len += ds
        push!(pts, x)
        point_in_poly(x, P) || return nothing
        norm(x - seed) < r0 && return reverse(resample_open(pts, h))
    end
    return nothing
end

"""
    m = polyline_side(D, vf; npts=50)

Determine the direction in which the vector field crosses the polyline `D`.

The result is a named tuple with the side (`:exit` if `f` crosses to the
right of the direction of `D`, `:entrance` if it crosses to the left, and
`:none` otherwise), and the smallest edge margin, interior vertex margin,
and start margin for this side. The start margin is the one of `f` at the
first point against the first segment.
"""
function polyline_side(D, vf; npts::Int=50)
    n = length(D)
    for side in (:exit, :entrance)
        em = minimum(edge_margin(D[i], D[i+1], vf, side; npts=npts) for i in 1:n-1)
        if n > 2
            vm = minimum(vertex_margin(D[i-1], D[i], D[i+1], vf, side) for i in 2:n-1)
        else
            vm = Inf
        end
        d = D[2] - D[1]
        f = vf(D[1])
        st = (side == :exit ? -1 : 1) * cross2(d, f) / (norm(d) * norm(f))
        (em > 0 && vm > 0 && st > 0) && return (side=side, edge=em, vertex=vm, start=st)
    end
    return (side=:none, edge=NaN, vertex=NaN, start=NaN)
end
