# Numbers for the paper text: equilibria, eigenvalues, cube inflow, orbit data (current ENV model).
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
eqs, idx = knot_equilibria()
K = [knot_point(2pi*(k-1)/4000) for k in 1:4000]
for (e, i) in zip(eqs, idx)
    ev = eigvals(ForwardDiff.jacobian(knot_vf, e))
    @printf("eq (%.3f, %.3f, %.3f) r=%.3f az=%.1f index %d |F|=%.3f dist K %.3f eig %s\n", e..., hypot(e[1],e[2]),
            rad2deg(atan(e[2],e[1])), i, sqrt(2knot_V(e)), minimum(norm(e-q) for q in K), string(round.(ev; digits=2)))
end
a = 2.5; n = 201; worst = -Inf
for f in 1:3, s in (-1, 1), u in range(-a, a; length=n), v in range(-a, a; length=n)
    p = zeros(3); p[f] = s*a; o = setdiff(1:3, f); p[o[1]] = u; p[o[2]] = v
    g = knot_vf(p); global worst = max(worst, s*g[f]/norm(g))
end
@printf("cube [-2.5,2.5]^3: max cos(f, outward normal) = %.4f\n", worst)
L = sum(norm(K[mod1(k+1,4000)] - K[k]) for k in 1:4000)
sp = [norm(knot_vf(q)) for q in K]
T = sum(norm(K[mod1(k+1,4000)] - K[k]) / norm(knot_vf((K[k]+K[mod1(k+1,4000)])/2)) for k in 1:4000)
@printf("orbit: length %.3f, speed %.2f - %.2f, period %.4f\n", L, extrema(sp)..., T)
