#
# vdp2d_figures.jl
#
# Creates the panels of Figures 2 and 3 in Section 2.2 of the paper from the
# saved runs (results/{nodams,final,control}_strong.jld2, written by
# vdp2d_simulations.jl, and with --acc the runs of the accumulating
# multivector field without the suffix). Run from the top folder of the
# repository with
#
#     julia --project=. vdp2d/vdp2d_figures.jl [--plain] [--acc]
#
# Output: results/vdp_{a1,a2,b1,b2}.{pdf,png}. The runs of the accumulating
# multivector field (--acc) are not part of the repository, they are
# computed by vdp2d_simulations.jl accumulating.
#
# What is shown:
#   (a1) Figure 2(a): The region X (boundary: the periodic orbit Gamma_0.2
#        of f_0.2) with the four firewalls and without dams. The Morse sets
#        are the one of the equilibrium (vermillion), the one of the limit
#        cycle (green), and the ones with trivial Conley index (gray).
#   (a2) Figure 2(b): Firewalls and dams (vermillion curves). The Morse set
#        of the limit cycle is colored by the subcollections C_0, ..., C_3
#        of the angular partition with p = 4 (with --plain: green). The Morse
#        set of the equilibrium is too small to be visible.
#   (b1) Figure 3(a): A close-up of the triangulation of (a2) around the
#        equilibrium, with the multivector of the equilibrium (orange) and
#        the multivectors with two triangles (light blue). All other
#        multivectors contain a single triangle.
#   (b2) Figure 3(b): The same window for the triangulation without
#        firewalls and dams, where all of X is a single multivector.
#
# The triangles are rasterized in the PDF files, and the curves are vector
# graphics.
#

using CairoMakie, JLD2, LinearAlgebra
using GeometryBasics: GLTriangleFace

# The Okabe-Ito colors, and the gray of the Morse sets with trivial index
const OI = (blue=colorant"#0072B2", vermillion=colorant"#D55E00", green=colorant"#009E73",
            orange=colorant"#E69F00", purple=colorant"#CC79A7", sky=colorant"#56B4E9")
const GRAY = colorant"#b8b8b2"
const RESULTS = joinpath(@__DIR__, "results")

"""
    pts = closed(Q)

Convert the polygon `Q` into a closed list of points for plotting.
"""
closed(Q) = [Point2f(q...) for q in vcat(Q, [Q[1]])]

"""
    trimesh!(ax, P, T, ks, colfun)

Draw the triangles `ks` of the mesh with the vertices `P` and the triangles
`T`, where the triangle `k` has the color `colfun(k)`.
"""
function trimesh!(ax, P, T, ks, colfun)
    pts = Point2f[]
    fcs = GLTriangleFace[]
    cols = RGBAf[]
    for (n, k) in enumerate(ks)
        c = RGBAf(colfun(k))
        for i in 1:3
            push!(pts, Point2f(P[:, T[i, k]]...))
            push!(cols, c)
        end
        push!(fcs, GLTriangleFace(3n - 2, 3n - 1, 3n))
    end
    mesh!(ax, pts, fcs; color=cols, shading=NoShading, rasterize=4)
end

"""
    edges!(ax, P, T, ks; color=(:gray45, 0.9), linewidth=0.35)

Draw the edges of the triangles `ks` of the mesh.
"""
function edges!(ax, P, T, ks; color=(:gray45, 0.9), linewidth=0.35)
    seg = Point2f[]
    for k in ks, i in 1:3
        push!(seg, Point2f(P[:, T[i, k]]...), Point2f(P[:, T[mod1(i + 1, 3), k]]...))
    end
    linesegments!(ax, seg; color=color, linewidth=linewidth, rasterize=4)
end

"""
    curves!(ax, c; lw=1.2)

Draw the boundary of `X` and the firewalls in black, and the dams in
vermillion.
"""
function curves!(ax, c; lw=1.2)
    lines!(ax, closed(c.B); color=:black, linewidth=1.6lw)
    for (P, _, _) in c.polys
        lines!(ax, closed(P); color=:black, linewidth=lw)
    end
    for (D, _, _) in c.dams
        lines!(ax, [Point2f(p...) for p in D]; color=OI.vermillion, linewidth=lw)
    end
end

"""
    save2(name, fig)

Save the figure as `results/<name>.pdf` and `results/<name>.png`.
"""
function save2(name, fig)
    for ext in ("pdf", "png")
        save(joinpath(RESULTS, "$name.$ext"), fig; px_per_unit=3)
    end
    println("Saved figure to ", relpath(joinpath(RESULTS, "$name.pdf"), joinpath(@__DIR__, "..")))
end

"""
    r = vdp2d_load(file)

Load a run saved by `vdp2d_save` of `vdp2d_simulations.jl`, in the form
used by the panel functions.
"""
function vdp2d_load(file)
    d = load(file)
    cols(M) = [M[:, k] for k in axes(M, 2)]
    split(M, off) = [cols(M[:, off[k]+1:off[k+1]]) for k in 1:length(off)-1]
    curves = (B=cols(d["boundary"]),
              polys=[(P, nothing, nothing) for P in split(d["polys"], d["polys_offsets"])],
              dams=[(D, nothing, nothing) for D in split(d["dams"], d["dams_offsets"])],
              seed=d["seed"])
    return (P=d["P"], T=Int.(d["T"]), curves=curves, tri2mv=Int.(d["tri2mv"]), eqmv=d["eqmv"],
            trims=Int.(d["trims"]), kEq=d["kEq"], kU=d["kU"], Ctri4=Int.(d["Ctri4"]))
end

"""
    morse_panel(r, colfun, name)

Draw the panels (a1) and (a2): The Morse sets on `X`, where the triangle `k`
has the color `colfun(k)`.
"""
function morse_panel(r, colfun, name)
    # A 4:3 panel, the two axes are not at the same scale
    fig = Figure(; size=(480, 375), fontsize=19, figure_padding=(2, 8, 2, 4))
    ax = Axis(fig[1, 1]; aspect=AxisAspect(4 / 3), xlabel=L"x", ylabel=L"y", xlabelsize=25,
              ylabelsize=25, xticks=-3:1:3, yticks=-3:1:3)
    trimesh!(ax, r.P, r.T, [k for k in 1:size(r.T, 2) if r.trims[k] != 0], colfun)
    curves!(ax, r.curves; lw=0.8)
    scatter!(ax, [Point2f(r.curves.seed...)]; color=:black, markersize=5)
    save2(name, fig)
end

# The window of the close-ups (b1) and (b2)
const WINDOW = (-0.3, 0.3, -0.27, 0.27)

"""
    closeup_panel(r, name)

Draw the panels (b1) and (b2): The multivectors near the equilibrium.
"""
function closeup_panel(r, name)
    W = WINDOW
    fig = Figure(; size=(480, 450), fontsize=19, figure_padding=(2, 14, 2, 8))
    ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel=L"x", ylabel=L"y", xlabelsize=25,
              ylabelsize=25, limits=W, xticks=[-0.2, 0, 0.2], yticks=[-0.2, 0, 0.2])

    # The triangles near the window, and the number of triangles of every
    # multivector

    function inW(k)
        c = sum(r.P[:, r.T[i, k]] for i in 1:3) / 3
        return W[1] - 0.1 < c[1] < W[2] + 0.1 && W[3] - 0.1 < c[2] < W[4] + 0.1
    end
    ks = filter(inW, 1:size(r.T, 2))
    cnt = Dict{Int,Int}()
    for k in 1:size(r.T, 2)
        cnt[r.tri2mv[k]] = get(cnt, r.tri2mv[k], 0) + 1
    end
    function tricolor(k)
        if r.tri2mv[k] == r.eqmv
            return OI.orange
        elseif cnt[r.tri2mv[k]] == 2
            return OI.sky
        else
            return RGBf(1, 1, 1)
        end
    end
    trimesh!(ax, r.P, r.T, ks, tricolor)
    edges!(ax, r.P, r.T, ks)
    curves!(ax, r.curves; lw=1.6)
    scatter!(ax, [Point2f(r.curves.seed...)]; color=:black, markersize=8)
    save2(name, fig)
end

# The strongly accumulating multivector field (tasks *_strong), and with
# --acc the accumulating one

sfx = "--acc" in ARGS ? "" : "_strong"
rn = vdp2d_load(joinpath(RESULTS, "nodams$sfx.jld2"))
rf = vdp2d_load(joinpath(RESULTS, "final$sfx.jld2"))
rc = vdp2d_load(joinpath(RESULTS, "control$sfx.jld2"))
Ccol = [OI.blue, OI.orange, OI.green, OI.purple]
function color_a1(k)
    if rn.trims[k] == rn.kEq
        return OI.vermillion
    elseif rn.trims[k] == rn.kU
        return OI.green
    else
        return GRAY
    end
end
function color_a2(k)
    if rf.trims[k] == rf.kEq
        return OI.vermillion
    else
        return "--plain" in ARGS ? OI.green : Ccol[rf.Ctri4[k]]
    end
end
morse_panel(rn, color_a1, "vdp_a1")
morse_panel(rf, color_a2, "vdp_a2")
closeup_panel(rf, "vdp_b1")
closeup_panel(rc, "vdp_b2")
