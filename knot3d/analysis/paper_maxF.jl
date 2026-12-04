# max |F| over |cl M_K| (vertices and order-4 barycentric samples of its tets) and min distance of equilibria to M_K vertices
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
d = load_run(ARGS[1]; io=stderr); ec = d.ec
kpts = [knot_point(2pi * (k - 1) / 400) for k in 1:400]
tk = locate_points(ec, kpts)
kU = argmax([count(t -> t > 0 && d.cell2ms[t] == k, tk) for k in eachindex(d.ms)])
T = [c for c in d.ms[kU] if ec.dimensions[c] == 3]
o = 4; mx = zeros(Threads.nthreads()*0 + length(T))
Threads.@threads for k in eachindex(T)
    X = ec.coords[T[k]]; m = 0.0
    for w in Iterators.product(0:o, 0:o, 0:o, 0:o)
        sum(w) == o || continue
        m = max(m, sqrt(2knot_V(sum(w[i] / o * X[i] for i in 1:4))))
    end
    mx[k] = m
end
V = unique(reduce(vcat, [ec.coords[c] for c in T]))
eqs, _ = knot_equilibria()
@printf("max |F| on cl M_K (samples) %.4f; min dist equilibria to M_K vertices %.3f\n", maximum(mx), minimum(norm(e - v) for e in eqs, v in V))
