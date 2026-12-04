#
# model_numbers.jl
#
# The numbers of Section 2.3 of the paper which do not depend on a mesh:
# The equilibria with their Morse indices, eigenvalues, and values of |F|,
# the inflow on the boundary of the cube [-2.5, 2.5]^3, and the length,
# speed, and period of the periodic orbit. Run from the top folder of the
# repository with
#
#     KNOT_C=5 julia --project=. knot3d/analysis/model_numbers.jl
#
# and with the environment of the variant for the variant. The result is
# printed.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))

"""
    model_numbers()

Print the equilibria, the inflow on the cube, and the data of the periodic
orbit for the current model.
"""
function model_numbers()
    #
    # The numbers of the model
    #

    # The equilibria, with their polar coordinates in the (x, y)-plane, and
    # their distance from the orbit

    eqs, idx = knot_equilibria()
    nK = 4000
    K = knot_polygon(nK)
    for (e, i) in zip(eqs, idx)
        ev = eigvals(knot_jacobian(e))
        @printf("eq (%.3f, %.3f, %.3f) r=%.3f az=%.1f index %d |F|=%.3f dist K %.3f eig %s\n",
                e..., hypot(e[1],e[2]), rad2deg(atan(e[2],e[1])), i, sqrt(2knot_V(e)),
                minimum(norm(e-q) for q in K), string(round.(ev; digits=2)))
    end

    # The largest cosine between the vector field and the outward normal on
    # a grid of n x n points on every face of the cube

    a = 2.5
    n = 201
    worst = -Inf
    for f in 1:3, s in (-1, 1), u in range(-a, a; length=n), v in range(-a, a; length=n)
        p = zeros(3)
        p[f] = s*a
        o = setdiff(1:3, f)
        p[o[1]] = u
        p[o[2]] = v
        g = knot_vf(p)
        worst = max(worst, s*g[f]/norm(g))
    end
    @printf("cube [-2.5,2.5]^3: max cos(f, outward normal) = %.4f\n", worst)

    # The length of the orbit, the speed, and the period, as the integral of
    # the inverse speed with the midpoint rule

    L = sum(norm(K[mod1(k+1,nK)] - K[k]) for k in 1:nK)
    sp = [norm(knot_vf(q)) for q in K]
    T = sum(norm(K[mod1(k+1,nK)] - K[k]) / norm(knot_vf((K[k]+K[mod1(k+1,nK)])/2))
            for k in 1:nK)
    @printf("orbit: length %.3f, speed %.2f - %.2f, period %.4f\n", L, extrema(sp)..., T)
end

model_numbers()
