# Knot flow (trefoil, or the (2,1) curve and its beta variant, see KNOT_PQ, KNOT_BETA), from ../python/knot.py.
#
#   F = F1 + i F2 = (s + i L z)^2 - u^3,  u = x + i y,  s = |u|^2 - R^2
#   f = (grad F1 x grad F2) / (1 + |F|^2) - C (F1 grad F1 + F2 grad F2)
#
# The zero set {F = 0} is a trefoil knot, and it is a periodic orbit.
# V = |F|^2 / 2 is a Lyapunov function: dV/dt = -C |F1 grad F1 + F2 grad F2|^2.

const KR = parse(Float64, get(ENV, "KNOT_R", "1.0"))
const KL = parse(Float64, get(ENV, "KNOT_L", "2.0"))
# (2,1) variant F = w^2 - (u + beta u^2), beta from KNOT_BETA (default 0 = the original (2,1) example)
const KB = parse(Float64, get(ENV, "KNOT_BETA", "0.0"))
const KC = parse(Float64, get(ENV, "KNOT_C", "1.0"))   # C from the environment (default 1)
# Torus curve type from the environment: KNOT_PQ=2,3 (trefoil, default) or KNOT_PQ=2,1 (unknot that
# winds twice around the z-axis), F = w^p - u^q with w = s + i L z.
const KP, KQ = parse.(Int, split(get(ENV, "KNOT_PQ", "2,3"), ","))
(KP, KQ) in ((2, 3), (2, 1)) || error("KNOT_PQ must be 2,3 or 2,1")
KQ == 3 && (KB != 0 || KR != 1 || KL != 2) && error("KNOT_BETA, KNOT_R, KNOT_L are only for KNOT_PQ=2,1")
# suffix for result folders and figure names of a (2,1) variant ("" for the original example)
const KVARIANT = (KB == 0 && KR == 1 && KL == 2) ? "" : "_b$(KB)_R$(KR)_L$(KL)"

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
@inline knot_parts(x, y, z; R=KR, L=KL) = KQ == 3 ? knot_parts_23(x, y, z; R=R, L=L) : knot_parts_21(x, y, z; R=R, L=L)

"Knot vector field, generic in the element type (for ForwardDiff)."
function knot_vf(p::AbstractVector; R=KR, L=KL, C=KC)
    x, y, z = p[1], p[2], p[3]
    F1, F2, a1, a2, a3, b1, b2, b3 = knot_parts(x, y, z; R=R, L=L)
    D = 1 + F1^2 + F2^2
    return [(a2*b3 - a3*b2)/D - C*(F1*a1 + F2*b1),
            (a3*b1 - a1*b3)/D - C*(F1*a2 + F2*b2),
            (a1*b2 - a2*b1)/D - C*(F1*a3 + F2*b3)]
end

"Vector field in the form expected by create_spatial_mvf."
knot_vf64(p::Vector{Float64}) = knot_vf(p)

"Lyapunov function V = |F|^2/2."
function knot_V(p::AbstractVector; R=KR, L=KL)
    F1, F2 = knot_parts(p[1], p[2], p[3]; R=R, L=L)
    return (F1^2 + F2^2) / 2
end

"F = (F1, F2)."
function knot_F(p::AbstractVector; R=KR, L=KL)
    F1, F2 = knot_parts(p[1], p[2], p[3]; R=R, L=L)
    return (F1, F2)
end
