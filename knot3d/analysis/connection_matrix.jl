#
# connection_matrix.jl
#
# The connection matrix over GF(2) of the Morse decomposition of a run. Run
# from the top folder of the repository with
#
#     KNOT_PQ=2,1 KNOT_BETA=-0.6 KNOT_R=0.8 KNOT_L=1 KNOT_C=10 julia --project=. -t 8 knot3d/analysis/connection_matrix.jl <run>.jld2
#
# The Morse sets are named after their content: "knot" for the Morse set of
# the periodic orbit, "eqs i,j" for a Morse set which contains the
# equilibria i and j, and "M<k>" otherwise. The result is printed, and the
# check of load_run is written to stderr.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))

"""
    connection_matrix_run(args)

Compute and print the connection matrix for a run with the command line
arguments `args`, see the header of this file.
"""
function connection_matrix_run(args)
    #
    # The connection matrix of a run
    #

    t0 = time()
    d = load_run(args[1]; io=stderr)
    ec, mvf, ms = d.ec, d.mvf, d.ms
    @printf("loaded %d cells, %d mvs, %d Morse sets (%.0f s)\n", ec.ncells, length(mvf),
            length(ms), time() - t0)

    # Name the Morse sets after their content

    teq = locate_points(ec, d.eqs)
    kp = locate_points(ec, [knot_point(0.3)])[1]
    name = Dict{Int,String}()
    for (k, m) in enumerate(ms)
        S = Set(m)
        eqin = [i for i in eachindex(d.eqs) if teq[i] in S]
        if kp in S
            name[k] = "knot"
        elseif isempty(eqin)
            name[k] = "M$k"
        else
            name[k] = "eqs " * join(eqin, ",")
        end
    end

    # Compute the connection matrix, and match its Morse sets with ours

    t1 = time()
    cm = connection_matrix(ec, mvf)
    @printf("connection matrix: %.0f s\n", time() - t1)
    lab2ms = Dict{String,Int}()
    for (k, m) in enumerate(ms), c in m
        lab2ms[ec.labels[c]] = k
    end
    cmname = [name[lab2ms[first(M)]] for M in cm.morse]

    # Print the Morse sets, the columns, and the matrix

    println("Morse sets of cm (poset index -> our name, CI):")
    for (j, M) in enumerate(cm.morse)
        println("   ", j, ": ", cmname[j], "  CI ", cm.conley[j])
    end
    A = full_from_sparse(cm.matrix)
    coln = [cmname[p] * " (dim " * string(ec.dimensions[ec.indices[l]]) * ")"
            for (p, l) in zip(cm.poset, cm.labels)]
    println("columns: ")
    for (j, c) in enumerate(coln)
        println("   ", j, ": ", c)
    end
    println("matrix:")
    for i in axes(A, 1)
        println("   ", join(string.(Int.(A[i, :])), " "))
    end
end

connection_matrix_run(ARGS)
