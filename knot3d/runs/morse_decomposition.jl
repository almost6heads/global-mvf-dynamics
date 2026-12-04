#
# morse_decomposition.jl
#
# One run of the knot example: The tetrahedral mesh of the cube [-2.5, 2.5]^3
# with the constraint surfaces, the flow-induced multivector field, its Morse
# sets, and their Conley indices. The model is chosen by the environment
# variables of model/knot_model.jl. Run from the top folder of the
# repository with
#
#     KNOT_C=5 julia --project=. -t 8 knot3d/runs/morse_decomposition.jl name=<name> [key=value ...]
#
# The options are
#
#   name=<name>        the name of the run (required)
#   subdir=<folder>    write the output to knot3d/results/<folder> instead of
#                      knot3d/results
#   eps=0.5            the tube {|F| = eps} around the periodic orbit
#   vol=0.02           the largest volume of a tetrahedron
#   shells=c:h,...     the level sets {|F| = c}, computed on a grid with
#                      spacing h, for example shells=0.85:0.05,1.5:0.08
#   blocks=a:b,...     the isolating blocks at the equilibria, in the order
#                      of knot_equilibria, with the half length a and the
#                      radius b (an empty entry means no block)
#   blockvol=1e-7      the largest volume of a tetrahedron in the blocks
#   strong=0           1 for the finest strongly accumulating multivector
#                      field, 0 for the accumulating one
#   npts=3             the number of sample points of the transitions
#
# Every surface is checked to be crossed by the flow in one direction at
# sample points on all of its triangles. The output is the report
# <name>.txt, which is also printed, and the run <name>.jld2, see
# lib/runio.jl.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "surfaces.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))

# Resolution of the tube, and the shape of the blocks
const TUBE_NU = 150
const TUBE_NV = 16
const BLOCK_NTH = 48

"""
    morse_decomposition_run(args)

Compute and save one run with the command line arguments `args`, see the
header of this file.
"""
function morse_decomposition_run(args)
    #
    # One run of the knot example
    #

    opts = script_options(args)
    haskey(opts, "name") || error("morse_decomposition.jl: the option name is required")
    getp(k, d) = parse(Float64, get(opts, k, string(d)))
    eps = getp("eps", 0.5)
    vol = getp("vol", 0.02)
    strong = getp("strong", 0) > 0
    npts = Int(getp("npts", 3))
    blockvol = getp("blockvol", 1e-7)
    blockspec = get(opts, "blocks", "")
    shellspec = get(opts, "shells", "")
    if isempty(blockspec)
        blocksz = Tuple{Float64,Float64}[]
    else
        blocksz = [isempty(b) ? (0.0, 0.0) : Tuple(parse.(Float64, split(b, ":")))
                   for b in split(blockspec, ",")]
    end
    if isempty(shellspec)
        shells = Tuple{Float64,Float64}[]
    else
        shells = [Tuple(parse.(Float64, split(s, ":"))) for s in split(shellspec, ",")]
    end

    # The report is written to a file and printed

    resdir = mkpath(normpath(joinpath(@__DIR__, "..", "results", get(opts, "subdir", ""))))
    fname = joinpath(resdir, opts["name"])
    report = open(fname * ".txt", "w")
    function out(s)
        print(stdout, s)
        print(report, s)
        flush(report)
        flush(stdout)
    end
    out("Morse decomposition, (p,q) = ($KP,$KQ), C = $KC, " * join(args, " ") * "\n")

    # The tube around the periodic orbit (region 1)

    dom = tetgen_domain_box([-2.5,-2.5,-2.5], [2.5,2.5,2.5])
    Vt, Tt = knot_level_tube(eps, TUBE_NU, TUBE_NV)
    _, maxs = surface_margins(Vt, Tt)
    out(@sprintf("tube eps=%.2f nu=%d nv=%d: %d triangles, max cos(f,n) = %.4f\n",
                 eps, TUBE_NU, TUBE_NV, length(Tt), maximum(maxs)))
    maximum(maxs) < 0 || error("tube not transverse")
    dom = tetgen_domain_add_surface(dom, Vt, Tt; region=(1, -1.0))

    # The isolating blocks at the equilibria (regions 21, 22, ...)

    if !isempty(blocksz)
        eqs, _ = knot_equilibria()
        for (i, p) in enumerate(eqs)
            ((i <= length(blocksz)) && (blocksz[i][1] > 0)) || continue
            a, b = blocksz[i]
            Q, nun = block_basis(p)
            Vb, Tb = block_surface(p, Q, a, b; nth=BLOCK_NTH,
                                   nr=max(3, round(Int, BLOCK_NTH/8)),
                                   nz=max(2, round(Int, BLOCK_NTH*a/b/3)))
            mn, mx = surface_margins(Vb, Tb)
            mixed = count(k -> mn[k] < 0 < mx[k], eachindex(Tb))
            out(@sprintf("block eq %d (x=%.3f, index %d) a=%.3f b=%.3f: %d triangles, \
                         mixed %d, min |cos| %.3f, maxvol %.1e (region %d)\n",
                         i, p[1], nun, a, b, length(Tb), mixed, minimum(max.(mn, -mx)),
                         blockvol, 20 + i))
            dom = tetgen_domain_add_surface(dom, Vb, Tb; region=(20 + i, blockvol))
        end
    end

    # The level sets of |F|, which separate the regions numbered by TetGen

    for (c, h) in shells
        Vs, Ts = level_shell(c; h=h)
        Vs, Ts = refine_shell(Vs, Ts, c; tol=-0.01)
        mn, mx = surface_margins(Vs, Ts)
        out(@sprintf("shell c=%.2f h=%.3f: %d triangles, max cos(f,n) = %.4f\n",
                     c, h, length(Ts), maximum(mx)))
        maximum(mx) < 0 || error("shell $c not transverse")
        dom = tetgen_domain_add_surface(dom, Vs, Ts)
    end

    # The mesh, and the number of tetrahedra between the level sets

    t0 = time()
    res = tetgen_mesh(dom; maxvolume=vol, minratio=2.0)
    ec = tetgen_to_simplicial(res)
    tetattr = tet_attributes(res, ec)
    at = res.tetattributes
    out(@sprintf("mesh: %d tets (tube %d, rest %d), %d cells, %.1f s\n", length(at),
                 count(==(1), at), count(!=(1), at), ec.ncells, time()-t0))
    if !isempty(shells)
        cs = [eps; sort(first.(shells)); Inf]
        Fb = [sqrt(2knot_V(sum(res.points[i] for i in t) / 4)) for t in res.tetrahedra]
        for k in 1:length(cs)-1
            nk = count(i -> (at[i] != 1) && (cs[k] <= Fb[i] < cs[k+1]), eachindex(at))
            out(@sprintf("  exterior tets with barycenter |F| in [%.2f, %.2f): %d\n",
                         cs[k], cs[k+1], nk))
        end
    end

    # The multivector field, its Morse sets, and their Conley indices

    r = knot_morse_decomposition(ec; out=out, nknot=400, strong=strong, npts=npts)

    # Check that no multivector crosses a constraint surface

    viol = count(mv -> length(unique(tetattr[c] for c in mv if ec.dimensions[c] == 3)) > 1,
                 r.mvf)
    out("multivectors with tets in several regions: $viol\n")
    for (k, m) in enumerate(r.ms)
        ats = sort(unique(tetattr[c] for c in m if ec.dimensions[c] == 3))
        Fs = [sqrt(2knot_V(sum(ec.coords[c])/4)) for c in m if ec.dimensions[c] == 3]
        out(@sprintf("  M%d: regions %s, tet barycenter |F| range %s\n", k, string(ats),
                     isempty(Fs) ? "-" : @sprintf("%.3f-%.3f", extrema(Fs)...)))
    end
    close(report)

    # Save the run

    points, tets = mesh_arrays(res)
    save_run(fname * ".jld2"; points=points, tets=tets, ec=ec, mvf=r.mvf,
             cell2ms=r.cell2ms, ci=r.ci, eqs=r.eqs, idx=r.idx, tetattr=tetattr,
             npts=npts, strong=strong, args=join(args, " "))
end

morse_decomposition_run(ARGS)
