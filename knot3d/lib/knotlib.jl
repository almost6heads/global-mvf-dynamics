#
# knotlib.jl
#
# The periodic orbit K, the equilibria, and the Morse decomposition of the
# flow-induced multivector field for the knot example of Section 2.3:
#
#   * knot_point, orbit_polygon: points of the orbit K = {F = 0},
#   * knot_equilibria: the equilibria off the orbit and their Morse indices,
#   * locate_points: the tetrahedra of a mesh which contain given points,
#   * knot_morse_decomposition: the multivector field on a tetrahedral mesh,
#     its Morse sets, and their Conley indices, with a report,
#   * tet_attributes: the TetGen region of every tetrahedron.
#
# The constraint surfaces of the mesh are in surfaces.jl.
#

using LinearAlgebra, ForwardDiff, Printf
using TetGen, ConleyDynamics
include(joinpath(@__DIR__, "..", "model", "knot_model.jl"))

# -----------------------------------------------------------------------------
# The periodic orbit
# -----------------------------------------------------------------------------

"""
    x = knot_point(phi)

Compute the point of the periodic orbit `K` for the parameter `phi`.

For the trefoil, the curve `K` is given by `u = rho^2 e^{2 i phi}` and
`w = rho^3 e^{3 i phi}`, where `rho` is the positive solution of
`rho^4 - cos(3 phi) rho^3 - R^2 = 0`, i.e., of `Re w = s`. Newton's method
for `rho` is started at `1.2`. For the variant, see `variant_point`, the
parameter is proportional to the arc length. In both cases, the parameter
`phi` ranges over `[0, 2pi)`.
"""
function knot_point(phi)
    #
    # A point of the periodic orbit
    #

    KB != 0 && return variant_point(phi)

    c = cos(KQ*phi)
    rho = 1.2
    for _ in 1:60
        h = rho^4 - c*rho^KQ - KR^2
        dh = 4rho^3 - KQ*c*rho^(KQ-1)
        rho -= h/dh
    end
    return [rho^2*cos(2phi), rho^2*sin(2phi), rho^KQ*sin(KQ*phi)/KL]
end

"""
    q = project_to_curve(p; iters=4)

Project a point onto the curve `{F = 0}` by the Gauss-Newton method.

Every step is the minimum-norm solution of the linearized equation
`F(p) + DF(p) d = 0`. The function is generic in the element type, so that
it can be differentiated with ForwardDiff.
"""
function project_to_curve(p; iters=4)
    G(q) = collect(knot_F(q))
    for _ in 1:iters
        J = ForwardDiff.jacobian(G, p)
        p = p - J' * ((J * J') \ G(p))
    end
    return p
end

# The Fourier coefficients of the curve of the variant, computed once
const VARIANT_CURVE = Ref{Any}(nothing)

"""
    curve = trace_variant_curve(; h=1e-3, M=400)

Trace the closed curve `{F = 0}` of the variant and compute its Fourier
coefficients.

The curve is traced along the direction `grad F1 x grad F2` of the flow on
`K`, with steps of length `h` of the classical Runge-Kutta method, each of
which is projected back onto `{F = 0}`. The start point is the projection
of `(1, 0.5, 0)`. The closed polygon is then resampled at 4096 points of
equal arc length. The result is a named tuple with the Fourier coefficients
`coef` of the modes `-M` to `M` of the curve as a function of the arc
length fraction in `[0, 1)`, the number `M`, and the length `len`.
"""
function trace_variant_curve(; h=1e-3, M=400)
    #
    # Trace the curve of the variant
    #

    function direction(q)
        r = knot_parts(q...)
        return normalize(cross([r[3], r[4], r[5]], [r[6], r[7], r[8]]))
    end

    # Follow the curve until it is closed

    p = project_to_curve([1.0, 0.5, 0.0]; iters=60)
    P = [p]
    len = 0.0
    while true
        k1 = direction(p)
        k2 = direction(p + h/2*k1)
        k3 = direction(p + h/2*k2)
        k4 = direction(p + h*k3)
        q = project_to_curve(p + h/6*(k1 + 2k2 + 2k3 + k4); iters=2)
        len += norm(q - p)
        p = q
        if (len > 1) && (norm(p - P[1]) < 0.6h)
            break
        end
        push!(P, p)
        len > 100 && error("trace_variant_curve: the curve did not close")
    end
    len += norm(P[1] - P[end])

    # Resample at equal arc length

    n = length(P)
    cum = [0.0; cumsum([norm(P[mod1(k+1, n)] - P[k]) for k in 1:n])]
    N = 4096
    S = [len*(j-1)/N for j in 1:N]
    Q = Vector{Vector{Float64}}(undef, N)
    k = 1
    for j in 1:N
        while cum[k+1] < S[j]
            k += 1
        end
        tt = (S[j] - cum[k]) / (cum[k+1] - cum[k])
        Q[j] = (1 - tt)*P[k] + tt*P[mod1(k+1, n)]
    end

    # Compute the Fourier coefficients

    coef = [sum(Q[j] .* cis(-2pi*m*(j-1)/N) for j in 1:N) / N for m in -M:M]
    return (coef=coef, M=M, len=len)
end

"""
    x = variant_point(phi)

Compute the point of the periodic orbit of the variant for the parameter
`phi`.

The parameter `phi / 2pi` is the arc length fraction, measured from the
start point of `trace_variant_curve`. The point is evaluated from the
Fourier series of the curve and projected onto `{F = 0}`.
"""
function variant_point(phi)
    if VARIANT_CURVE[] === nothing
        VARIANT_CURVE[] = trace_variant_curve()
    end
    c = VARIANT_CURVE[]
    x = real(sum(c.coef[m + c.M + 1] .* cis(m*phi) for m in -c.M:c.M))
    return project_to_curve(x; iters=3)
end

"""
    t = knot_tangent(phi)

Compute the derivative of `knot_point` with respect to the parameter.
"""
knot_tangent(phi) = ForwardDiff.derivative(knot_point, phi)

"""
    P = knot_polygon(n)

Compute `n` points of the orbit for equally spaced parameters, as a closed
polygon whose first point is not repeated.
"""
knot_polygon(n) = [knot_point(2pi*(k-1)/n) for k in 1:n]

"""
    P = arclength_resample(P, n)

Resample the closed polygon `P` at `n` points of equal arc length, starting
at the first point of `P`.
"""
function arclength_resample(P, n)
    m = length(P)
    cum = [0.0; cumsum([norm(P[mod1(k + 1, m)] - P[k]) for k in 1:m])]
    L = cum[end]
    Q = Vector{Vector{Float64}}(undef, n)
    k = 1
    for j in 1:n
        s = L * (j - 1) / n
        while cum[k + 1] < s
            k += 1
        end
        t = (s - cum[k]) / (cum[k + 1] - cum[k])
        Q[j] = (1 - t) * P[k] + t * P[mod1(k + 1, m)]
    end
    return Q
end

"""
    P, nforward = orbit_polygon(n; arclength=true)

Compute a closed polygon with `n` vertices on the orbit, ordered in the
direction of the flow.

If `arclength=true`, the vertices are equally spaced in arc length (computed
from a polygon with `20n` vertices), otherwise in the parameter of
`knot_point`. The function checks that the vector field points along every
edge of the polygon, either in the direction of increasing parameter or in
the opposite one, and reverses the polygon in the second case. It also
returns the number `nforward` of vertices at which the vector field points
in the direction of increasing parameter, before the reversal.
"""
function orbit_polygon(n; arclength=true)
    #
    # An oriented polygon on the orbit
    #

    if arclength
        P = arclength_resample([knot_point(2pi * (k - 1) / (20 * n)) for k in 1:20n], n)
    else
        P = [knot_point(2pi * (k - 1) / n) for k in 1:n]
    end

    # Orient the polygon in the direction of the flow

    sgn = [dot(knot_vf64(P[k]), P[mod1(k + 1, n)] - P[k]) for k in 1:n]
    forward = all(>(0), sgn)
    backward = all(<(0), sgn)
    if !(forward || backward)
        error("orbit_polygon: the vector field does not point along every edge")
    end
    if backward
        P = reverse(P)
    end
    return P, count(>(0), sgn)
end

"""
    kpts = knot_test_points(n=400)

Compute `n` test points on the orbit for equally spaced parameters.

The test points are used to identify the Morse set of the periodic orbit,
which contains all of them, see `orbit_morse_set`.
"""
knot_test_points(n=400) = [knot_point(2pi * (k - 1) / n) for k in 1:n]

# -----------------------------------------------------------------------------
# Equilibria
# -----------------------------------------------------------------------------

"""
    J = knot_jacobian(p)

Compute the Jacobian matrix of the vector field at the point `p`.
"""
knot_jacobian(p) = ForwardDiff.jacobian(knot_vf, p)

"""
    p, converged = knot_newton(p)

Apply Newton's method to the vector field, starting at the point `p`.
"""
function knot_newton(p)
    for _ in 1:60
        fp = knot_vf(p)
        norm(fp) < 1e-13 && return p, true
        p = p - knot_jacobian(p) \ fp
        if (norm(p) > 10) || any(isnan, p)
            return p, false
        end
    end
    return p, norm(knot_vf(p)) < 1e-10
end

"""
    eqs, idx = knot_equilibria()

Compute the equilibria of the vector field off the periodic orbit,
together with their Morse indices.

For the trefoil, Newton's method is started at the origin and at six
points in the plane `z = 0`, which lie near the seven equilibria. For the
variant, it is started at the points of a `13 x 13 x 13` grid in the cube
`[-2.2, 2.2]^3`, and the solutions off `{F = 0}` are kept. The Morse index
`idx[k]` is the number of eigenvalues with positive real part of the
Jacobian matrix at `eqs[k]`. The equilibria are sorted by their Morse
index, and then by the value of the Lyapunov function.
"""
function knot_equilibria()
    #
    # The equilibria off the periodic orbit
    #

    if KQ == 1
        g = range(-2.2, 2.2, length=13)
        seeds = Vector{Vector{Float64}}()
        for x in g, y in g, z in g
            p, ok = knot_newton([x, y, z])
            (ok && (sqrt(2knot_V(p)) > 1e-3)) || continue
            if !any(q -> norm(q - p) < 1e-6, seeds)
                push!(seeds, p)
            end
        end
    else
        a1 = 0.693
        a2 = 1.443
        seeds = [[0.0, 0, 0]]
        for k in 0:2
            th = 2pi*k/3
            push!(seeds, [-a1*cos(th), -a1*sin(th), 0.0])
            push!(seeds, [a2*cos(th), a2*sin(th), 0.0])
        end
    end

    # Refine the equilibria and sort them

    eqs = [first(knot_newton(s)) for s in seeds]
    idx = [count(e -> real(e) > 0, eigvals(knot_jacobian(p))) for p in eqs]
    perm = sortperm(collect(zip(idx, [knot_V(p) for p in eqs])))
    return eqs[perm], idx[perm]
end

# -----------------------------------------------------------------------------
# Point location
# -----------------------------------------------------------------------------

"""
    inside = in_tetrahedron(q, P; tol=1e-12)

Check whether the point `q` lies in the closed tetrahedron with the
vertices `P`, using barycentric coordinates.
"""
function in_tetrahedron(q, P; tol=1e-12)
    A = hcat(P[2]-P[1], P[3]-P[1], P[4]-P[1])
    l = A \ (q - P[1])
    return all(l .>= -tol) && (sum(l) <= 1 + tol)
end

"""
    cells = locate_points(ec, qs)

Find a tetrahedron of the complex `ec` which contains each of the points
`qs`.

The result contains the cell index of the first such tetrahedron for every
point, and zero if there is none.
"""
function locate_points(ec, qs)
    tets = findall(==(3), ec.dimensions)
    out = zeros(Int, length(qs))
    Threads.@threads for i in eachindex(qs)
        q = qs[i]
        for t in tets
            P = ec.coords[t]
            inbox = all(minimum(p[k] for p in P) <= q[k] <= maximum(p[k] for p in P)
                        for k in 1:3)
            inbox || continue
            if in_tetrahedron(q, P)
                out[i] = t
                break
            end
        end
    end
    return out
end

"""
    kU = orbit_morse_set(cell2ms, nms, tk)

Find the Morse set of the periodic orbit.

The vector `cell2ms` contains the Morse set of every cell (zero if none),
`nms` is the number of Morse sets, and `tk` contains the tetrahedra which
contain the test points of `knot_test_points`, as computed by
`locate_points`. The result is the index of the Morse set which contains
the largest number of test points.
"""
function orbit_morse_set(cell2ms, nms, tk)
    return argmax([count(t -> (t > 0) && (cell2ms[t] == k), tk) for k in 1:nms])
end

# -----------------------------------------------------------------------------
# The Morse decomposition
# -----------------------------------------------------------------------------

"""
    r = knot_morse_decomposition(ec; out=print, nknot=400, strong=false, npts=3)

Compute the flow-induced multivector field on the tetrahedral mesh `ec`,
its Morse sets, and their Conley indices, and report them.

If `strong=true`, the function computes the finest strongly accumulating
multivector field of `create_strong_mvf` from the forward and the backward
transitions of `spatial_transitions`, with `npts` sample points on every
edge. It checks that the domain has no exit cells, verifies all conditions
independently with `mvf_is_strongly_accumulating`, and reports the number
of rounds of the iteration in the proof of Theorem 4.22 of the paper.
Otherwise, it computes the accumulating multivector field of
`create_spatial_mvf`.

The report is passed line by line to the function `out`. It lists for every
Morse set its tetrahedra, its Conley index, the equilibria and the number
of the `nknot` test points on the orbit which it contains, and for every
equilibrium its Morse set and the size of its multivector. The result is a
named tuple with the multivector field `mvf`, its Morse sets `ms`, their
Conley indices `ci`, the Morse set `cell2ms` and the multivector `cell2mv`
of every cell (zero if none), the cells `teq` which contain the equilibria,
the Morse sets `kms` of the test points (-1 if not located), the equilibria
`eqs` with their indices `idx`, and the dual multivector field `dual`
(`nothing` if `strong=false`).
"""
function knot_morse_decomposition(ec; out=print, nknot=400, strong=false, npts=3)
    #
    # The Morse decomposition of the flow-induced multivector field
    #

    eqs, idx = knot_equilibria()
    ntet = count(==(3), ec.dimensions)
    out(@sprintf("complex: %d cells, %d tetrahedra\n", ec.ncells, ntet))

    # Compute the multivector field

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
        out(@sprintf("strongly accumulating mvf (npts = %d): %d multivectors \
                     (accumulating: %d), %d dual multivectors; exit cells %d, \
                     entrance cells %d; %d couplings; rounds K = %d; all conditions \
                     verified: %s; disconnected multivectors: %d (transitions %.1f s, \
                     strong mvf %.1f s)\n",
                     npts, length(mvf), nacc, length(dual), length(sinfo["exit cells"]),
                     length(sinfo["entrance cells"]), sinfo["couplings"], rounds, ok,
                     length(rep["disconnected"]), tt - t0, tstrong))
    else
        mvf = create_spatial_mvf(ec, knot_vf64; npts=npts)
    end
    t1 = time()
    lens = [count(c -> ec.dimensions[c] == 3, mv) for mv in mvf]
    out(@sprintf("mvf: %d multivectors, max tets per mv %d (%.1f s)\n",
                 length(mvf), maximum(lens), t1-t0))

    # Compute the Morse sets and their Conley indices

    ms = morse_sets(ec, mvf)
    t2 = time()
    ci = [conley_index(ec, m) for m in ms]
    t3 = time()
    out(@sprintf("Morse sets: %d (%.1f s), Conley indices (%.1f s)\n",
                 length(ms), t2-t1, t3-t2))

    # Locate the equilibria and the test points on the orbit

    cell2ms = zeros(Int, ec.ncells)
    for (k, m) in enumerate(ms), c in m
        cell2ms[c] = k
    end
    cell2mv = zeros(Int, ec.ncells)
    for (k, m) in enumerate(mvf), c in m
        cell2mv[c] = k
    end
    teq = locate_points(ec, eqs)
    tkn = locate_points(ec, knot_test_points(nknot))
    kms = [t == 0 ? -1 : cell2ms[t] for t in tkn]

    # Report the Morse sets and the equilibria

    for (k, m) in enumerate(ms)
        nt = count(c -> ec.dimensions[c] == 3, m)
        eqin = [i for i in eachindex(eqs) if (teq[i] > 0) && (cell2ms[teq[i]] == k)]
        nk = count(==(k), kms)
        out(@sprintf("  M%-3d tets=%-7d CI=%-14s eqs=%-12s (index %s) knot pts %d/%d\n",
                     k, nt, string(ci[k]), string(eqin), string(idx[eqin]), nk, nknot))
    end
    out(@sprintf("  knot points outside all Morse sets: %d/%d\n", count(==(0), kms), nknot))
    for i in eachindex(eqs)
        mv = cell2mv[teq[i]]
        out(@sprintf("  eq %d (index %d): Morse set %d, its mv has %d tets\n",
                     i, idx[i], cell2ms[teq[i]], lens[mv]))
    end

    return (mvf=mvf, ms=ms, ci=ci, cell2ms=cell2ms, cell2mv=cell2mv,
            teq=teq, kms=kms, eqs=eqs, idx=idx, dual=dual)
end

"""
    opts = script_options(args)

Convert the command line arguments `args` of the form `key=value` into a
dictionary.
"""
script_options(args) = Dict(String(split(a, "=")[1]) => String(split(a, "=")[2]) for a in args)

"""
    tetattr = tet_attributes(res, ec)

Find the TetGen region of every tetrahedron.

The mesh `res` is the result of `tetgen_mesh`, and `ec` the complex created
from it by `tetgen_to_simplicial`. The result contains the region attribute
of every cell of `ec`, and zero for the cells of dimension less than three.
"""
function tet_attributes(res, ec)
    labels = ConleyDynamics._tetgen_point_labels(res)
    tetattr = zeros(Int, ec.ncells)
    for (t, at) in zip(res.tetrahedra, res.tetattributes)
        tetattr[ec.indices[join(sort(labels[t]))]] = at
    end
    return tetattr
end
