# Connection matrix of the stage-1 Morse decomposition (runs/stage1.jl output).
# Usage: KNOT_C=5 julia --project=. -t 8 analysis/connection_c5.jl <stage1 jld2>
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
t0 = time()
d = load_run(ARGS[1]; io=stderr); ec, mvf, ms = d.ec, d.mvf, d.ms
@printf("loaded %d cells, %d mvs, %d Morse sets (%.0f s)\n", ec.ncells, length(mvf), length(ms), time() - t0)
# names of our Morse sets
teq = locate_points(ec, d.eqs); kp = locate_points(ec, [knot_point(0.3)])[1]
name = Dict{Int,String}()
for (k, m) in enumerate(ms)
    S = Set(m); eqin = [i for i in eachindex(d.eqs) if teq[i] in S]
    name[k] = kp in S ? "knot" : isempty(eqin) ? "M$k" : "eqs " * join(eqin, ",")
end
t1 = time()
cm = connection_matrix(ec, mvf)
@printf("connection matrix: %.0f s\n", time() - t1)
# match the cm Morse sets to ours
lab2ms = Dict{String,Int}(); for (k, m) in enumerate(ms), c in m; lab2ms[ec.labels[c]] = k; end
cmname = [name[lab2ms[first(M)]] for M in cm.morse]
println("Morse sets of cm (poset index -> our name, CI):")
for (j, M) in enumerate(cm.morse); println("   ", j, ": ", cmname[j], "  CI ", cm.conley[j]); end
A = full_from_sparse(cm.matrix)
coln = [cmname[p] * " (dim " * string(ec.dimensions[ec.indices[l]]) * ")" for (p, l) in zip(cm.poset, cm.labels)]
println("columns: ")
for (j, c) in enumerate(coln); println("   ", j, ": ", c); end
println("matrix:")
for i in axes(A, 1); println("   ", join(string.(Int.(A[i, :])), " ")); end
