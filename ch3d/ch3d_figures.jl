#
# ch3d_figures.jl
#
# Creates the two panels of Figure 1 in Section 2.1 of the paper
# from the saved pole run (results/run_pole_3e-4_2e-5.jld2, written by
# ch3d_simulations.jl). Run from the top folder of the repository with
#
#     julia --project=. ch3d/ch3d_figures.jl
#
# Output: results/ch3d_lambda36_a.{pdf,png} and
# results/ch3d_lambda36_b.{pdf,png}, the two panels of Figure 1.
#
# What is shown:
#   * every Morse set as the translucent boundary surface of the union of
#     its tetrahedra, colored by its Conley index (index of a hyperbolic
#     equilibrium of index 0, 1, 2, 3: blue, green, orange, vermillion;
#     any other Conley index would be purple, which does not occur);
#   * the equilibria, colored by their Morse index;
#   * numerically integrated orbits (RK4): both branches of the unstable
#     manifold of every index-1 equilibrium (dark), and 6 orbits in the
#     unstable manifold of every index-2 equilibrium (light). These are
#     not part of the combinatorial computation;
#   * the axis limits are the attracting box, i.e., the meshed region.
# Panel a: azimuth 0.9π, elevation 0.15π (view from above).
# Panel b: close-up of the cluster near the positive α3-axis (the box
#          [-0.3,0.3]^2 x [0.45,0.95]): the equilibrium on the axis and its
#          two neighbors of index 2, and the three Morse sets, each of which
#          is a single multivector, drawn as their tetrahedra (edges and
#          translucent boundary surface).
# Colors are the Okabe-Ito colors defined in the paper preamble.
# The translucent mesh surfaces are rasterized in the PDF files
# (rasterize=4, about 290 dpi at the printed size). As vector graphics,
# Cairo writes them as PDF mesh shadings (ShadingType 7) with soft masks,
# which several PDF viewers (e.g., GoodReader) do not display.
#

using JLD2
using LinearAlgebra
using Printf
using Colors
using GeometryBasics
import CairoMakie as M

include(joinpath(@__DIR__, "ch3d_model.jl"))

const OI = (blue=colorant"#0072B2", vermillion=colorant"#D55E00",
            green=colorant"#009E73", orange=colorant"#E69F00",
            purple=colorant"#CC79A7")
const INDEXCOLORS = [OI.blue, OI.green, OI.orange, OI.vermillion]

"""
    conley_color(betti)

Color of a Morse set whose Conley index is the one of a hyperbolic
equilibrium of index k, i.e., `betti` is the k-th unit vector. All other
Conley indices are shown in purple.
"""
function conley_color(betti::Vector{Int})
    sum(betti) == 1 && return INDEXCOLORS[findfirst(==(1), betti)]
    return OI.purple
end

"""
    boundary_surface(points, tets, cols)

Triangulated boundary surface of the union of the tetrahedra
`tets[:, cols]` with outward orientation, as a `GeometryBasics.Mesh`.
A triangle belongs to the boundary if it is a face of exactly one of
the tetrahedra.
"""
function boundary_surface(points::Matrix{Float64}, tets::Matrix{Int},
                          cols::Vector{Int})
    count = Dict{NTuple{3,Int},Int}()
    orient = Dict{NTuple{3,Int},NTuple{3,Int}}()
    for k in cols
        t = tets[:, k]
        for m in 1:4
            f = [t[i] for i in 1:4 if i != m]
            key = Tuple(sort(f))
            count[key] = get(count, key, 0) + 1
            p1, p2, p3 = (points[:, f[i]] for i in 1:3)
            n = cross(p2 - p1, p3 - p1)
            orient[key] = dot(n, points[:, t[m]] - p1) > 0 ?
                (f[1], f[3], f[2]) : (f[1], f[2], f[3])
        end
    end
    faces = [orient[k] for (k, c) in count if c == 1]
    used = unique(vcat(collect.(faces)...))
    newidx = Dict(v => i for (i, v) in enumerate(used))
    verts = [Point3f(points[:, v]...) for v in used]
    tris = [TriangleFace{Int}(newidx[f[1]], newidx[f[2]], newidx[f[3]])
            for f in faces]
    return GeometryBasics.normal_mesh(verts, tris)
end

"""
    unstable_orbits(p, eqs; nangles=6, dt=2e-4, tmax=4.0, eps=1e-3, ds=2e-3)

Orbits in the unstable manifolds of the equilibria of index 1 and 2,
integrated with the classical Runge-Kutta method with step `dt` up to
time `tmax`, starting at distance `eps` along the unstable eigenvectors.
For index 2, `nangles` directions in the unstable plane are used. A point
is stored whenever the orbit has moved by more than `ds`, which gives
smooth curves. Returns pairs `(index, points)`.
"""
function unstable_orbits(p::CHParams, eqs; nangles::Int=6, dt::Float64=2e-4,
                         tmax::Float64=4.0, eps::Float64=1e-3,
                         ds::Float64=2e-3)
    #
    # Orbits in the unstable manifolds
    #

    orbits = Vector{Tuple{Int,Vector{Point3f}}}()
    f(z) = ch3d_vf(z, p)
    for e in eqs
        (e.index == 1 || e.index == 2) || continue
        F = eigen(ch3d_jacobian(e.x, p))
        U = real.(F.vectors[:, real.(F.values) .> 0])
        dirs = e.index == 1 ? [U[:, 1], -U[:, 1]] :
            [cos(t) * U[:, 1] + sin(t) * U[:, 2]
             for t in range(0, 2pi; length=nangles + 1)[1:end-1] .+ pi / nangles]
        for d in dirs
            z = e.x + eps * d / norm(d)
            pts = [Point3f(z...)]
            for _ in 1:round(Int, tmax / dt)
                k1 = f(z)
                k2 = f(z + dt/2 * k1)
                k3 = f(z + dt/2 * k2)
                k4 = f(z + dt * k3)
                z = z + dt/6 * (k1 + 2k2 + 2k3 + k4)
                norm(z - pts[end]) > ds && push!(pts, Point3f(z...))
                norm(k1) < 1e-4 && break
            end
            push!(orbits, (e.index, pts))
        end
    end
    return orbits
end

"""
    ch3d_panel(r, out; azimuth, elevation, protrusions)

Draw one panel for the saved run `r`, save it to `out` unless `out` is
`nothing`, and return the figure. The figure
size (480 x 450, i.e., 360 x 337.5 pt in the PDF) and the font sizes
are chosen for a width of 0.49 times the text width of the paper.
`protrusions` reserves space for the axis decorations (left, right,
bottom, top), which depends on the viewpoint.
"""
function ch3d_panel(r, out; azimuth, elevation, protrusions)
    #
    # One panel of the figure
    #

    p = CHParams(lambda=r.lambda, mu=r.mu, a=r.a, b=r.b)
    fig = M.Figure(; size=(480, 450), fontsize=19,
                   figure_padding=(2, 2, 2, 2))
    ax = M.Axis3(fig[1, 1]; aspect=:data, azimuth=azimuth,
                 elevation=elevation, xlabel=M.L"\alpha_1",
                 ylabel=M.L"\alpha_2", zlabel=M.L"\alpha_3",
                 xlabeloffset=55, ylabeloffset=55, zlabeloffset=60,
                 xlabelsize=25, ylabelsize=25, zlabelsize=25,
                 xgridcolor=(:black, 0.06), ygridcolor=(:black, 0.06),
                 zgridcolor=(:black, 0.06), protrusions=protrusions)
    lo = vec(minimum(r.points; dims=2))
    hi = vec(maximum(r.points; dims=2))
    M.limits!(ax, lo[1], hi[1], lo[2], hi[2], lo[3], hi[3])
    ticks = [-0.5, 0.0, 0.5]
    ax.xticks = ticks
    ax.yticks = ticks
    ax.zticks = ticks

    # The unstable manifolds, the Morse sets, and the equilibria


    for (k, o) in unstable_orbits(p, r.eqs)
        if k == 1
            M.lines!(ax, o; color=(:gray20, 0.9), linewidth=1.4)
        else
            M.lines!(ax, o; color=(:gray45, 0.6), linewidth=0.8)
        end
    end
    for (k, cols) in enumerate(r.morsetets)
        isempty(cols) && continue
        M.mesh!(ax, boundary_surface(r.points, r.tets, cols);
                color=(conley_color(r.conley[k]), 0.4), transparency=true,
                shading=true, rasterize=4)
    end
    X = [Point3f(e.x...) for e in r.eqs]
    M.scatter!(ax, X; color=[INDEXCOLORS[e.index + 1] for e in r.eqs],
               markersize=12, strokewidth=0.8, strokecolor=:black)
    if out !== nothing
        M.save(out, fig)
        println("Saved figure to ", relpath(out, joinpath(@__DIR__, "..")))
    end
    return fig
end

"""
    ch3d_zoom_panel(r, out; lo, hi, azimuth, elevation, protrusions)

Close-up of the cluster of equilibria near the positive alpha3-axis: the
equilibrium on the axis (index 1) and its two neighbors of index 2. The
three Morse sets, each of which is a single multivector, are drawn as
their tetrahedra: translucent boundary surface and all edges, colored by
the Conley index. Orbits in the unstable manifolds are clipped to the box.
"""
function ch3d_zoom_panel(r, out; lo, hi, azimuth, elevation, protrusions)
    #
    # The close-up panel
    #

    p = CHParams(lambda=r.lambda, mu=r.mu, a=r.a, b=r.b)
    fig = M.Figure(; size=(480, 450), fontsize=19, figure_padding=(2, 2, 2, 2))
    ax = M.Axis3(fig[1, 1]; aspect=:data, azimuth=azimuth, elevation=elevation,
                 xlabel=M.L"\alpha_1", ylabel=M.L"\alpha_2", zlabel=M.L"\alpha_3",
                 xlabeloffset=50, ylabeloffset=50, zlabeloffset=55,
                 xlabelsize=25, ylabelsize=25, zlabelsize=25,
                 xgridcolor=(:black, 0.06), ygridcolor=(:black, 0.06),
                 zgridcolor=(:black, 0.06), protrusions=protrusions)
    M.limits!(ax, lo[1], hi[1], lo[2], hi[2], lo[3], hi[3])
    ax.xticks = [-0.2, 0.0, 0.2]
    ax.yticks = [-0.2, 0.0, 0.2]
    ax.zticks = [0.5, 0.7, 0.9]
    inbox(q) = all(lo .<= q .<= hi)

    # The pieces of the orbits in the unstable manifolds inside the box

    for (k, o) in unstable_orbits(p, r.eqs)
        color = k == 1 ? (:gray20, 0.9) : (:gray45, 0.6)
        linewidth = k == 1 ? 1.4 : 0.8
        seg = Point3f[]
        for q in o
            if inbox(q)
                push!(seg, q)
            else
                if length(seg) > 1
                    M.lines!(ax, seg; color=color, linewidth=linewidth)
                end
                seg = Point3f[]
            end
        end
        if length(seg) > 1
            M.lines!(ax, seg; color=color, linewidth=linewidth)
        end
    end

    # The Morse sets in the box, with their tetrahedra
    for (k, cols) in enumerate(r.morsetets)
        isempty(cols) && continue
        ctr = vec(sum(r.points[:, vec(r.tets[:, cols])]; dims=2)) ./ (4 * length(cols))
        inbox(ctr) || continue
        col = conley_color(r.conley[k])
        M.mesh!(ax, boundary_surface(r.points, r.tets, cols);
                color=(col, 0.25), transparency=true, shading=true, rasterize=4)
        edges = Set{Tuple{Int,Int}}()
        for t in cols, i in 1:4, j in i+1:4
            a, b = r.tets[i, t], r.tets[j, t]
            push!(edges, (min(a, b), max(a, b)))
        end
        segs = Point3f[]
        for (a, b) in edges
            push!(segs, Point3f(r.points[:, a]...), Point3f(r.points[:, b]...))
        end
        M.linesegments!(ax, segs; color=col, linewidth=0.8)
    end

    # The equilibria in the box

    sel = [e for e in r.eqs if inbox(e.x)]
    M.scatter!(ax, [Point3f(e.x...) for e in sel]; color=[INDEXCOLORS[e.index + 1] for e in sel],
               markersize=12, strokewidth=0.8, strokecolor=:black)
    if out !== nothing
        M.save(out, fig)
        println("Saved figure to ", relpath(out, joinpath(@__DIR__, "..")))
    end
    return fig
end

"""
    r = ch3d_load(file)

Load a run saved by ch3d_morse_decomposition (a JLD2 file with plain
arrays), in the form used by the panel functions: points and tets as
matrices, the tetrahedra of every Morse set, the equilibria, and the
Conley indices.
"""
function ch3d_load(file)
    d = load(file)
    tetms = d["tetms"]
    nms = size(d["conley"], 1)
    return (lambda=d["lambda"], mu=d["mu"], a=d["a"], b=d["b"], maxvol=d["maxvol"],
            polevol=d["polevol"], R=d["R"], points=d["points"], tets=Int.(d["tets"]),
            eqs=[(x=d["eqx"][:, k], index=d["eqindex"][k]) for k in axes(d["eqx"], 2)],
            morsetets=[findall(isequal(k), tetms) for k in 1:nms],
            conley=[d["conley"][k, :] for k in 1:nms])
end

"""
    ch3d_figures()

Create both panels of the figure from the saved pole run, as PDF and PNG
files.
"""
function ch3d_figures()
    results = joinpath(@__DIR__, "results")
    file = joinpath(results, "run_pole_3e-4_2e-5.jld2")
    isfile(file) || error("$file not found, run ch3d_simulations.jl pole first")
    r = ch3d_load(file)
    for ext in ("pdf", "png")
        ch3d_panel(r, joinpath(results, "ch3d_lambda36_a.$ext");
                   azimuth=0.9pi, elevation=0.15pi,
                   protrusions=(45, 85, 50, 0))
        ch3d_zoom_panel(r, joinpath(results, "ch3d_lambda36_b.$ext");
                        lo=[-0.3, -0.3, 0.45], hi=[0.3, 0.3, 0.95],
                        azimuth=0.35pi, elevation=0.12pi,
                        protrusions=(95, 25, 50, 0))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    ch3d_figures()
end
