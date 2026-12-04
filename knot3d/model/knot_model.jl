#
# knot_model.jl
#
# The vector field (4) of Section 2.3 of the paper, which has a prescribed
# closed curve K as an attracting periodic orbit.
#
# For a polynomial F = F1 + i F2 with u = x + i y, s = |u|^2 - R^2, and
# w = s + i L z, the vector field is
#
#     f = (grad F1 x grad F2) / (1 + |F|^2) - C (F1 grad F1 + F2 grad F2).
#
# The zero set K = {F = 0} is a periodic orbit, and V = |F|^2 / 2 is a
# Lyapunov function, since dV/dt = -C |F1 grad F1 + F2 grad F2|^2. Two
# polynomials are used:
#
#   * the trefoil:  F = w^2 - u^3, whose zero set is a trefoil knot,
#   * the variant:  F = w^2 - (u + beta u^2), whose zero set winds twice
#                   around the z-axis, a (2,1) torus curve.
#
# The model and its parameters are chosen by environment variables, which
# are read when this file is loaded, so that all functions can use them as
# constants:
#
#   KNOT_PQ    "2,3" for the trefoil (default), "2,1" for the variant
#   KNOT_BETA  the parameter beta of the variant (default 0)
#   KNOT_R     the radius R (default 1)
#   KNOT_L     the vertical scaling L (default 2)
#   KNOT_C     the strength C of the dissipation, called nu in the paper
#              (default 1)
#
# The paper uses KNOT_C=5 for the trefoil, and KNOT_PQ=2,1 KNOT_BETA=-0.6
# KNOT_R=0.8 KNOT_L=1 KNOT_C=10 for the variant.
#

const KR = parse(Float64, get(ENV, "KNOT_R", "1.0"))
const KL = parse(Float64, get(ENV, "KNOT_L", "2.0"))
const KB = parse(Float64, get(ENV, "KNOT_BETA", "0.0"))
const KC = parse(Float64, get(ENV, "KNOT_C", "1.0"))
const KP, KQ = parse.(Int, split(get(ENV, "KNOT_PQ", "2,3"), ","))

(KP, KQ) in ((2, 3), (2, 1)) || error("KNOT_PQ must be 2,3 or 2,1")
if (KQ == 3) && ((KB != 0) || (KR != 1) || (KL != 2))
    error("KNOT_BETA, KNOT_R, and KNOT_L can only be changed for KNOT_PQ=2,1")
end

"""
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts_23(x, y, z; R=KR, L=KL)

Evaluate the trefoil polynomial and its gradient.

The function returns the real part `F1` and the imaginary part `F2` of
`F = w^2 - u^3`, together with the gradients `(a1, a2, a3)` of `F1` and
`(b1, b2, b3)` of `F2`.
"""
@inline function knot_parts_23(x, y, z; R=KR, L=KL)
    s  = x^2 + y^2 - R^2
    F1 = s^2 - L^2*z^2 - x^3 + 3*x*y^2
    F2 = 2*L*z*s - 3*x^2*y + y^3
    a1 = 4*x*s - 3*x^2 + 3*y^2
    a2 = 4*y*s + 6*x*y
    a3 = -2*L^2*z
    b1 = 4*L*x*z - 6*x*y
    b2 = 4*L*y*z - 3*x^2 + 3*y^2
    b3 = 2*L*s
    return F1, F2, a1, a2, a3, b1, b2, b3
end

"""
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts_21(x, y, z; R=KR, L=KL, β=KB)

Evaluate the polynomial of the variant and its gradient.

The function returns the real part `F1` and the imaginary part `F2` of
`F = w^2 - (u + β u^2)`, together with the gradients `(a1, a2, a3)` of
`F1` and `(b1, b2, b3)` of `F2`.
"""
@inline function knot_parts_21(x, y, z; R=KR, L=KL, β=KB)
    s  = x^2 + y^2 - R^2
    F1 = s^2 - L^2*z^2 - x - β*(x^2 - y^2)
    F2 = 2*L*z*s - y - 2*β*x*y
    a1 = 4*x*s - 1 - 2*β*x
    a2 = 4*y*s + 2*β*y
    a3 = -2*L^2*z
    b1 = 4*L*x*z - 2*β*y
    b2 = 4*L*y*z - 1 - 2*β*x
    b3 = 2*L*s
    return F1, F2, a1, a2, a3, b1, b2, b3
end

"""
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts(x, y, z; R=KR, L=KL)

Evaluate the polynomial of the current model and its gradient.
"""
@inline function knot_parts(x, y, z; R=KR, L=KL)
    if KQ == 3
        return knot_parts_23(x, y, z; R=R, L=L)
    else
        return knot_parts_21(x, y, z; R=R, L=L)
    end
end

"""
    f = knot_vf(p::AbstractVector; R=KR, L=KL, C=KC)

Evaluate the vector field of the current model at the point `p`.

The function is generic in the element type of `p`, so that it can be
differentiated with ForwardDiff.
"""
function knot_vf(p::AbstractVector; R=KR, L=KL, C=KC)
    x, y, z = p[1], p[2], p[3]
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts(x, y, z; R=R, L=L)
    D = 1 + F1^2 + F2^2
    return [(a2*b3 - a3*b2)/D - C*(F1*a1 + F2*b1),
            (a3*b1 - a1*b3)/D - C*(F1*a2 + F2*b2),
            (a1*b2 - a2*b1)/D - C*(F1*a3 + F2*b3)]
end

"""
    f = knot_vf64(p::Vector{Float64})

Evaluate the vector field in the form expected by ConleyDynamics, for
example by `spatial_transitions`.
"""
knot_vf64(p::Vector{Float64}) = knot_vf(p)

"""
    V = knot_V(p::AbstractVector; R=KR, L=KL)

Evaluate the Lyapunov function `V = |F|^2 / 2` at the point `p`.
"""
function knot_V(p::AbstractVector; R=KR, L=KL)
    F1, F2 = knot_parts(p[1], p[2], p[3]; R=R, L=L)
    return (F1^2 + F2^2) / 2
end

"""
    F1, F2 = knot_F(p::AbstractVector; R=KR, L=KL)

Evaluate the real and the imaginary part of `F` at the point `p`.
"""
function knot_F(p::AbstractVector; R=KR, L=KL)
    F1, F2 = knot_parts(p[1], p[2], p[3]; R=R, L=L)
    return (F1, F2)
end
