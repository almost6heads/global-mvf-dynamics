#
# cyclic.jl
#
# The partition of the Morse set U of the periodic orbit into the
# subcollections C_1, ..., C_p of hypotheses (C1)-(C4) of Theorem 5.10 of the
# paper: C_i consists of the multivectors of U for which the point of the
# orbit K closest to the barycenter of their vertices lies in the i-th of p
# arcs of equal length, numbered in the direction of the flow. The
# multivector digraph and the checks of (C2)-(C4) and (D) are the functions
# mvf_digraph, check_cyclic_conditions, and check_brick_lyapunov of
# ConleyDynamics.
#

using ConleyDynamics, LinearAlgebra

"""
    par, dist = knot_param(lc, mvf, C, P)

Assign a position on the periodic orbit to the multivectors `mvf[C]`.

The closed polygon `P` lies on the orbit and is ordered in the direction of
the flow, see `orbit_polygon`. For every multivector, the function finds
the vertex of `P` closest to the barycenter of the vertices of the
multivector. It returns the position `par` of this vertex in `[0, 1)`,
i.e., its index minus one divided by the length of `P`, and its distance
`dist` from the barycenter.
"""
function knot_param(lc, mvf, C, P)
    n = length(P)
    par = zeros(length(C))
    dist = zeros(length(C))
    Threads.@threads for k in eachindex(C)
        vs = lefschetz_skeleton(lc, mvf[C[k]], 0)
        ctr = sum(lc.coords[v][1] for v in vs) / length(vs)
        j = argmin([sum(abs2, ctr - q) for q in P])
        par[k] = (j - 1) / n
        dist[k] = norm(ctr - P[j])
    end
    return par, dist
end

"""
    labels = knot_partition(par, p)

Divide the orbit into `p` arcs, and assign every multivector the arc which
contains its position `par` (see `knot_param`), as a number between `1` and
`p`.
"""
knot_partition(par, p) = [1 + min(p - 1, floor(Int, t * p)) for t in par]
