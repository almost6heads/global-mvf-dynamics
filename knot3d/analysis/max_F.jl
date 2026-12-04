#
# max_F.jl
#
# The maximum of |F| on the closure of the Morse set U of the periodic
# orbit of a run, and the distance of the equilibria from U. Run from the
# top folder of the repository with
#
#     KNOT_C=5 julia --project=. -t 8 knot3d/analysis/max_F.jl <run>.jld2
#
# and with the environment of the variant for the variant. The maximum is
# taken over the points of a barycentric grid of order 4 on every
# tetrahedron of U, which includes its vertices. The distance is the
# smallest distance of an equilibrium from a vertex of U. The result is
# printed, and the check of load_run is written to stderr.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))

"""
    max_F_run(args)

Compute the maximum of `|F|` on the Morse set of the periodic orbit for a
run with the command line arguments `args`, see the header of this file.
"""
function max_F_run(args)
    #
    # The maximum of |F| on the Morse set of the periodic orbit
    #

    d = load_run(args[1]; io=stderr)
    ec = d.ec
    tk = locate_points(ec, knot_test_points())
    kU = orbit_morse_set(d.cell2ms, length(d.ms), tk)
    T = [c for c in d.ms[kU] if ec.dimensions[c] == 3]

    # The maximum of |F| on a barycentric grid of order o in every tetrahedron

    o = 4
    mx = zeros(length(T))
    Threads.@threads for k in eachindex(T)
        X = ec.coords[T[k]]
        m = 0.0
        for w in Iterators.product(0:o, 0:o, 0:o, 0:o)
            sum(w) == o || continue
            m = max(m, sqrt(2knot_V(sum(w[i] / o * X[i] for i in 1:4))))
        end
        mx[k] = m
    end

    # The distance of the equilibria from the vertices of U

    V = unique(reduce(vcat, [ec.coords[c] for c in T]))
    eqs, _ = knot_equilibria()
    @printf("max |F| on cl M_K (samples) %.4f; min dist equilibria to M_K vertices %.3f\n",
            maximum(mx), minimum(norm(e - v) for e in eqs, v in V))
end

max_F_run(ARGS)
