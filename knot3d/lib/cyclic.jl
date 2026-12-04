#
# cyclic.jl
#
# The partition of the orbit Morse set M_K for hypotheses (C1)-(C4) of
# Theorem thm:mvfperiodic: C_i = multivectors whose vertex barycenter has its
# nearest point on the orbit K in the i-th of p arc-length pieces, numbered
# in the direction of the flow. The multivector digraph and the checks of
# (C2)-(C4) and (D) are the functions mvf_digraph, check_cyclic_conditions,
# and check_brick_lyapunov of ConleyDynamics.
#
using ConleyDynamics, LinearAlgebra

"""
Orbit parameter of every multivector in C: the polygon P (closed, n points,
ordered in the direction of the flow) is searched for the point nearest to
the vertex barycenter of the multivector. Returns the parameter in [0, 1)
and the distance.
"""
function knot_param(lc, mvf, C, P)
    n = length(P); par = zeros(length(C)); dist = zeros(length(C))
    Threads.@threads for k in eachindex(C)
        vs = lefschetz_skeleton(lc, mvf[C[k]], 0)
        ctr = sum(lc.coords[v][1] for v in vs) / length(vs)
        j = argmin([sum(abs2, ctr - q) for q in P])
        par[k] = (j - 1) / n; dist[k] = norm(ctr - P[j])
    end
    return par, dist
end

"Subcollection labels 1..p: the i-th of p arcs of equal length (in the direction of the flow)."
knot_partition(par, p) = [1 + min(p - 1, floor(Int, t * p)) for t in par]

"Resample a closed polygon P at n points of equal arc length (starting at P[1])."
function arclength_resample(P, n)
    m = length(P); cum = [0.0; cumsum([norm(P[mod1(k + 1, m)] - P[k]) for k in 1:m])]
    L = cum[end]; Q = Vector{Vector{Float64}}(undef, n); k = 1
    for j in 1:n
        s = L * (j - 1) / n
        while cum[k + 1] < s; k += 1; end
        t = (s - cum[k]) / (cum[k + 1] - cum[k]); Q[j] = (1 - t) * P[k] + t * P[mod1(k + 1, m)]
    end
    return Q
end
