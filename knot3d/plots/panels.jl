#
# panels.jl
#
# The panels of Figures 4 (trefoil) and 5 (variant) of the paper, from a
# saved run:
#
#   (a) A three-dimensional view of the Morse set U of the periodic orbit,
#       colored by the subcollections C_0, ..., C_{p-1}, with the equilibria
#       (disks: index one, diamonds: index two).
#   (b) A planar section of the mesh: The cells of U colored as in (a), the
#       cells of the other Morse sets medium gray, and the cells in no Morse
#       set light gray. The mesh edges are dark gray in the gray cells and
#       white in the colored cells. For the trefoil, the section is the plane
#       z = 0, which contains all seven equilibria. For the variant, it is a
#       close-up of the plane through the saddle q spanned by the first two
#       axes of its isolating block, whose outline is dashed.
#
# Run from the top folder of the repository with
#
#     KNOT_C=5 julia --project=. -t 8 knot3d/plots/panels.jl <run>.jld2 name=knot p=6
#
# and with the environment of the variant for the variant (name=knotvar), or
# simply with knot3d/knot3d_figures.jl. The output is the files
# knot3d/results/<name>_{a,b}.{pdf,png}. The surfaces of (a) are rasterized
# in the PDF files, and the sections of (b) are vector graphics. The file is
# also included by knot3d_interactive.jl, which uses the functions
# panel_data, panel_a, and boundary_mesh.
#

include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "surfaces.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
using GeometryBasics
import CairoMakie as M

const FIGURE_DIR = normpath(joinpath(@__DIR__, "..", "results"))

# The Okabe-Ito colors of the subcollections, and the gray tones
const SUBCOLORS = [M.parse(M.RGBf, c) for c in ("#0072B2", "#E69F00", "#009E73",
                                                "#D55E00", "#56B4E9", "#CC79A7")]
const GRAYM = M.RGBf(0.55, 0.55, 0.55)
const GRAYD = M.RGBf(0.25, 0.25, 0.25)
const GRAYL = M.RGBf(0.93, 0.93, 0.93)
const EDGE = M.RGBf(0.3, 0.3, 0.3)
const VIOLET = M.parse(M.RGBf, "#6A3D9A")

"""
    data = panel_data(runfile; p=6)

Load a run and assign a category to each of its tetrahedra.

The categories are `1` to `p` for the subcollections of the Morse set of
the periodic orbit, `p+1` for the other Morse sets whose Conley index is
nontrivial in dimension one, `p+3` for those with a nontrivial index in
dimension two, and `p+2` for the tetrahedra in no Morse set. The result is a
named tuple with the complex `ec`, its tetrahedra `tets`, the dictionary
`category`, the equilibria `eqs` with their Morse indices `idx`, and `p`.
"""
function panel_data(runfile; p=6)
    #
    # The data of the panels
    #

    t0 = time()
    d = load_run(runfile)
    ec = d.ec
    println(@sprintf("loaded (%.0f s)", time() - t0))

    # The subcollections of the Morse set of the periodic orbit

    tk = locate_points(ec, knot_test_points())
    kU = orbit_morse_set(d.cell2ms, length(d.ms), tk)
    U = d.ms[kU]
    mvf = mvf_with_singletons(ec, d.mvf)
    cell2mv = zeros(Int, ec.ncells)
    for (k, V) in enumerate(mvf), c in V
        cell2mv[c] = k
    end
    C = sort(unique(cell2mv[U]))
    P, _ = orbit_polygon(4000)
    par, _ = knot_param(ec, mvf, C, P)
    lab = knot_partition(par, p)
    pos = Dict(v => k for (k, v) in enumerate(C))
    println("subcollection sizes (multivectors): ", [count(==(i), lab) for i in 1:p])

    # The category of every tetrahedron

    function category_of(c)
        k = d.cell2ms[c]
        if k == kU
            return lab[pos[cell2mv[c]]]
        elseif k > 0
            return d.ci[k][3] > 0 ? p + 3 : p + 1
        else
            return p + 2
        end
    end
    tets = [c for c in 1:ec.ncells if ec.dimensions[c] == 3]
    category = Dict(c => category_of(c) for c in tets)

    eqs, idx = knot_equilibria()
    return (ec=ec, tets=tets, category=category, eqs=eqs, idx=idx, p=p)
end

"""
    mesh = boundary_mesh(ec, cells)

Triangulate the boundary of the union of the tetrahedra `cells` of `ec`.

A triangle belongs to the boundary if it is a face of exactly one of the
tetrahedra. The result is a `GeometryBasics.Mesh` with normals.
"""
function boundary_mesh(ec, cells)
    key(x) = (x[1], x[2], x[3])
    cnt = Dict{NTuple{3,NTuple{3,Float64}},Int}()
    for c in cells
        X = ec.coords[c]
        for m in 1:4
            f = Tuple(sort([key(X[i]) for i in 1:4 if i != m]))
            cnt[f] = get(cnt, f, 0) + 1
        end
    end
    vid = Dict{NTuple{3,Float64},Int}()
    V = Point3f[]
    F = TriangleFace{Int}[]
    function id(x)
        get!(vid, x) do
            push!(V, Point3f(x...))
            length(V)
        end
    end
    for (f, n) in cnt
        if n == 1
            push!(F, TriangleFace{Int}(id(f[1]), id(f[2]), id(f[3])))
        end
    end
    return GeometryBasics.normal_mesh(V, F)
end

"""
    fig = panel_a(data, file; azimuth, elevation, lims)

Draw panel (a), and save it to `file` unless `file` is `nothing`.

The axis limits `lims` are given as `(xmin, xmax, ymin, ymax, zmin, zmax)`.
If `lims=nothing`, the limits are the bounding box of the Morse set of the
periodic orbit, enlarged by `0.1`.
"""
function panel_a(data, file; azimuth, elevation, lims)
    ec, tets, cat, p = data.ec, data.tets, data.category, data.p
    fig = M.Figure(; size=(480, 450), fontsize=19, figure_padding=(14, 2, 2, 2))
    ax = M.Axis3(fig[1, 1]; aspect=:data, azimuth=azimuth, elevation=elevation,
                 xlabel=M.L"x", ylabel=M.L"y", zlabel=M.L"z",
                 xlabelsize=25, ylabelsize=25, zlabelsize=25,
                 xgridcolor=(:black, 0.06), ygridcolor=(:black, 0.06),
                 zgridcolor=(:black, 0.06), protrusions=(55, 30, 50, 0))
    if lims === nothing
        X = reduce(vcat, [ec.coords[c] for c in tets if cat[c] <= p])
        lo = [minimum(x[i] for x in X) for i in 1:3] .- 0.1
        hi = [maximum(x[i] for x in X) for i in 1:3] .+ 0.1
        lims = (lo[1], hi[1], lo[2], hi[2], lo[3], hi[3])
    end
    println("3D limits: ", round.(collect(lims); digits=2))
    M.limits!(ax, lims...)
    for i in 1:p
        M.mesh!(ax, boundary_mesh(ec, [c for c in tets if cat[c] == i]);
                color=SUBCOLORS[i], rasterize=4)
    end
    for (e, j) in zip(data.eqs, data.idx)
        M.scatter!(ax, [Point3f(e...)]; color=:black, marker=(j == 1 ? :circle : :diamond),
                   markersize=12)
    end
    file === nothing || M.save(file, fig)
    return fig
end

"""
    groups = section_polygons(data, p0, e1, e2, halfw)

Intersect the mesh with the plane through `p0` spanned by the orthonormal
vectors `e1` and `e2`.

Only the tetrahedra which meet the square of half width `halfw` around
`p0` are considered. The result contains for every category of
`panel_data` the intersection polygons, in the coordinates of the plane.
"""
function section_polygons(data, p0, e1, e2, halfw)
    ec, cat, p = data.ec, data.category, data.p
    n = normalize(cross(e1, e2))
    groups = [Vector{Point2f}[] for _ in 1:p+3]
    uv(x) = (y = x - p0; [dot(y, e1), dot(y, e2)])
    for c in data.tets
        X = ec.coords[c]
        dd = [dot(n, x - p0) + 1e-9 for x in X]
        (minimum(dd) < 0 < maximum(dd)) || continue
        UV = [uv(x) for x in X]
        if any(i -> (minimum(y[i] for y in UV) > halfw) || (maximum(y[i] for y in UV) < -halfw),
               1:2)
            continue
        end

        # The intersection points with the edges, sorted by their angle

        q = Vector{Vector{Float64}}()
        for i in 1:4, j in i+1:4
            if dd[i] * dd[j] < 0
                t = dd[i] / (dd[i] - dd[j])
                push!(q, uv(X[i] + t * (X[j] - X[i])))
            end
        end
        length(q) < 3 && continue
        m = sum(q) / length(q)
        sort!(q; by=x -> atan(x[2] - m[2], x[1] - m[1]))
        push!(groups[cat[c]], [Point2f(x...) for x in q])
    end
    return groups
end

"""
    counts = panel_b(data, file, p0, e1, e2, halfw; xlabel, ylabel, ticks,
                     stroke=0.3, extra=nothing, msize=12)

Draw panel (b), the section of the mesh by a plane, and save it to `file`
unless `file` is `nothing`.

The plane and the square of half width `halfw` are given as in
`section_polygons`. The function `extra(ax)` can add further curves, and
`msize` is the size of the markers of the equilibria in the plane. The
function returns the number of polygons in every category.
"""
function panel_b(data, file, p0, e1, e2, halfw; xlabel, ylabel, ticks, stroke=0.3,
                 extra=nothing, msize=12)
    p = data.p
    fig = M.Figure(; size=(480, 450), fontsize=19, figure_padding=(2, 14, 2, 8))
    ax = M.Axis(fig[1, 1]; aspect=M.DataAspect(), xlabel=xlabel, ylabel=ylabel,
                xlabelsize=25, ylabelsize=25, xticks=ticks, yticks=ticks)
    groups = section_polygons(data, p0, e1, e2, halfw)
    cols = vcat(SUBCOLORS[1:p], [GRAYM, GRAYL, GRAYD])
    for g in [p + 2; p + 1; p + 3; 1:p]
        isempty(groups[g]) && continue
        M.poly!(ax, groups[g]; color=cols[g], strokecolor=(g <= p ? :white : EDGE),
                strokewidth=stroke)
    end
    extra === nothing || extra(ax)
    for (e, j) in zip(data.eqs, data.idx)
        y = e - p0
        n = normalize(cross(e1, e2))
        inplane = abs(dot(y, n)) < 1e-6
        inwindow = maximum(abs.([dot(y, e1), dot(y, e2)])) <= halfw
        if inplane && inwindow
            M.scatter!(ax, [Point2f(dot(y, e1), dot(y, e2))]; color=:black,
                       marker=(j == 1 ? :circle : :diamond), markersize=msize,
                       strokecolor=:white, strokewidth=(msize < 8 ? 0.5 : 1))
        end
    end
    M.limits!(ax, -halfw, halfw, -halfw, halfw)
    file === nothing || M.save(file, fig)
    return [length(g) for g in groups]
end

"""
    knot_panels(runfile, name; p=6)

Draw both panels of the figure for a run, and save them as
`results/<name>_{a,b}.{png,pdf}`.
"""
function knot_panels(runfile, name; p=6)
    #
    # The panels of the figure of a run
    #

    t0 = time()
    data = panel_data(runfile; p=p)
    for ext in ("png", "pdf")
        panel_a(data, joinpath(FIGURE_DIR, "$(name)_a.$ext");
                azimuth=0.3pi, elevation=0.3pi, lims=nothing)
        if KQ == 3

            # The trefoil: the plane z = 0

            n = panel_b(data, joinpath(FIGURE_DIR, "$(name)_b.$ext"), zeros(3), [1.0, 0, 0],
                        [0, 1.0, 0], 2.5; xlabel=M.L"x", ylabel=M.L"y", ticks=-2:1:2,
                        stroke=0.15)
        else

            # The variant: the plane through the saddle q spanned by the first
            # two axes of its isolating block, with the outline of the block

            eqs, idx = data.eqs, data.idx
            q = eqs[findfirst(==(1), idx)]
            Q, _ = block_basis(q)
            e1 = normalize(Q[:, 1])
            e2 = normalize(Q[:, 2] - dot(Q[:, 2], e1) * e1)
            a, b = 0.02, 0.1
            corners = [q + Q * [s1 * a, s2 * b, 0.0]
                       for (s1, s2) in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))]
            outline(ax) = M.lines!(ax, [Point2f(dot(x - q, e1), dot(x - q, e2)) for x in corners];
                                   color=VIOLET, linewidth=2, linestyle=:dash)
            n = panel_b(data, joinpath(FIGURE_DIR, "$(name)_b.$ext"), q, e1, e2, 0.3;
                        xlabel=M.L"\zeta_1", ylabel=M.L"\zeta_2", ticks=-0.2:0.1:0.2,
                        extra=outline, msize=5)
        end
        ext == "pdf" && println("section polygons per category: ", n)
    end
    println(@sprintf("total %.0f s", time() - t0))
end

if abspath(PROGRAM_FILE) == @__FILE__
    opts = script_options(ARGS[2:end])
    knot_panels(ARGS[1], get(opts, "name", "knot"); p=parse(Int, get(opts, "p", "6")))
end
