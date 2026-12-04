#
# plot_paper.jl
#
# Panels of the knot figures in the paper (Section "A knotted periodic orbit"), from a saved stage-1 run.
#   (a) 3D view of the orbit Morse set M_K, colored by the cyclic subcollections C_0, ..., C_{p-1}
#       (nearest point on K in the i-th of p arcs of equal length, numbered along the flow), with the
#       equilibria (disks: index 1, diamonds: index 2).
#   (b) planar section of the mesh: cells of M_K colored as in (a), cells of the other Morse sets medium
#       gray, cells in no Morse set light gray. Mesh edges are dark gray in the gray cells and white in the
#       colored cells. Trefoil: the plane z = 0 (contains all 7 equilibria). Variant: a close-up of the plane
#       through the saddle q spanned by its block axes (block outline dashed, violet).
# Usage (from the top folder of the repository, or simply run knot3d/knot3d_figures.jl):
#   KNOT_C=5 julia --project=. -t 8 knot3d/plots/plot_paper.jl <stage1 jld2> name=knot p=6
#   KNOT_PQ=2,1 KNOT_BETA=-0.6 KNOT_R=0.8 KNOT_L=1 KNOT_C=10 julia --project=. -t 8 knot3d/plots/plot_paper.jl <jld2> name=knotvar p=6
# Output: knot3d/results/paper/<name>_{a,b}.{pdf,png}. The mesh surfaces of (a) are rasterized in the PDFs, the
# sections of (b) are vector graphics.
# When included by knot3d_interactive.jl (KNOT3D_INTERACTIVE defined), only the data are prepared, and the
# panel functions return the figure without saving it (file = nothing).
#
include(joinpath(@__DIR__, "..", "lib", "knotlib.jl"))
include(joinpath(@__DIR__, "..", "lib", "cyclic.jl"))
include(joinpath(@__DIR__, "..", "lib", "runio.jl"))
using GeometryBasics
import CairoMakie as M
opts = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS[2:end])
name = get(opts, "name", "knot"); p = parse(Int, get(opts, "p", "6"))
OUT = mkpath(joinpath(@__DIR__, "..", "results", "paper"))
OI = [M.parse(M.RGBf, c) for c in ("#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7")]
GRAYM = M.RGBf(0.55, 0.55, 0.55); GRAYD = M.RGBf(0.25, 0.25, 0.25); GRAYL = M.RGBf(0.93, 0.93, 0.93)
EDGE = M.RGBf(0.3, 0.3, 0.3); VIOLET = M.parse(M.RGBf, "#6A3D9A")

t00 = time()
d = load_run(ARGS[1]); ec = d.ec
println(@sprintf("loaded (%.0f s)", time() - t00))
kpts = [knot_point(2pi * (k - 1) / 400) for k in 1:400]
tk = locate_points(ec, kpts)
kU = argmax([count(t -> t > 0 && d.cell2ms[t] == k, tk) for k in eachindex(d.ms)])
U = d.ms[kU]
mvf = mvf_with_singletons(ec, d.mvf)
cell2mv = zeros(Int, ec.ncells)
for (k, V) in enumerate(mvf), c in V; cell2mv[c] = k; end
C = sort(unique(cell2mv[U]))
P = arclength_resample([knot_point(2pi * (k - 1) / 80000) for k in 1:80000], 4000)
dot(knot_vf64(P[1]), P[2] - P[1]) < 0 && (P = reverse(P))
par, _ = knot_param(ec, mvf, C, P)
lab = knot_partition(par, p)
pos = Dict(v => k for (k, v) in enumerate(C))
# category of every tet: 1..p = subcollection of M_K, p+1 = other Morse set with index in dim 1, p+2 = none,
# p+3 = other Morse set with index in dim 2
tets = [c for c in 1:ec.ncells if ec.dimensions[c] == 3]
cat = Dict(c => (d.cell2ms[c] == kU ? lab[pos[cell2mv[c]]] : d.cell2ms[c] > 0 ? (d.ci[d.cell2ms[c]][3] > 0 ? p + 3 : p + 1) : p + 2) for c in tets)
println("subcollection sizes (multivectors): ", [count(==(i), lab) for i in 1:p])
eqs, idx = knot_equilibria()

# ---------- (a) 3D view ----------
key(x) = (x[1], x[2], x[3])
function surf(cells)
    cnt = Dict{NTuple{3,NTuple{3,Float64}},Int}()
    for c in cells
        X = ec.coords[c]
        for m in 1:4
            f = Tuple(sort([key(X[i]) for i in 1:4 if i != m]))
            cnt[f] = get(cnt, f, 0) + 1
        end
    end
    vid = Dict{NTuple{3,Float64},Int}(); V = Point3f[]; F = TriangleFace{Int}[]
    id(x) = get!(vid, x) do; push!(V, Point3f(x...)); length(V); end
    for (f, n) in cnt
        n == 1 && push!(F, TriangleFace{Int}(id(f[1]), id(f[2]), id(f[3])))
    end
    return GeometryBasics.normal_mesh(V, F)
end
function panel_a(file; azimuth, elevation, lims)
    fig = M.Figure(; size=(480, 450), fontsize=19, figure_padding=(14, 2, 2, 2))
    ax = M.Axis3(fig[1, 1]; aspect=:data, azimuth=azimuth, elevation=elevation,
                 xlabel=M.L"x", ylabel=M.L"y", zlabel=M.L"z", xlabelsize=25, ylabelsize=25, zlabelsize=25,
                 xgridcolor=(:black, 0.06), ygridcolor=(:black, 0.06), zgridcolor=(:black, 0.06),
                 protrusions=(55, 30, 50, 0))
    if lims === nothing
        X = reduce(vcat, [ec.coords[c] for c in tets if cat[c] <= p])
        lo = [minimum(x[i] for x in X) for i in 1:3] .- 0.1; hi = [maximum(x[i] for x in X) for i in 1:3] .+ 0.1
        lims = (lo[1], hi[1], lo[2], hi[2], lo[3], hi[3])
    end
    println("3D limits: ", round.(collect(lims); digits=2))
    M.limits!(ax, lims...)
    for i in 1:p
        M.mesh!(ax, surf([c for c in tets if cat[c] == i]); color=OI[i], rasterize=4)
    end
    for (e, j) in zip(eqs, idx)
        M.scatter!(ax, [Point3f(e...)]; color=:black, marker=(j == 1 ? :circle : :diamond), markersize=12)
    end
    file === nothing || M.save(file, fig)
    return fig
end

# ---------- (b) planar section ----------
function section(p0, e1, e2, halfw)
    n = normalize(cross(e1, e2)); groups = [Vector{Point2f}[] for _ in 1:p+3]
    for c in tets
        X = ec.coords[c]
        dd = [dot(n, x - p0) + 1e-9 for x in X]
        (minimum(dd) < 0 < maximum(dd)) || continue
        uv(x) = (y = x - p0; [dot(y, e1), dot(y, e2)])
        UV = [uv(x) for x in X]
        any(i -> minimum(y[i] for y in UV) > halfw || maximum(y[i] for y in UV) < -halfw, 1:2) && continue
        q = Vector{Vector{Float64}}()
        for i in 1:4, j in i+1:4
            dd[i] * dd[j] < 0 && (t = dd[i] / (dd[i] - dd[j]); push!(q, uv(X[i] + t * (X[j] - X[i]))))
        end
        length(q) < 3 && continue
        m = sum(q) / length(q); sort!(q; by=x -> atan(x[2] - m[2], x[1] - m[1]))
        push!(groups[cat[c]], [Point2f(x...) for x in q])
    end
    return groups
end
function panel_b(file, p0, e1, e2, halfw; xlabel, ylabel, ticks, stroke=0.3, extra=nothing, msize=12)
    fig = M.Figure(; size=(480, 450), fontsize=19, figure_padding=(2, 14, 2, 8))
    ax = M.Axis(fig[1, 1]; aspect=M.DataAspect(), xlabel=xlabel, ylabel=ylabel, xlabelsize=25, ylabelsize=25,
                xticks=ticks, yticks=ticks)
    groups = section(p0, e1, e2, halfw)
    cols = vcat(OI[1:p], [GRAYM, GRAYL, GRAYD])
    for g in [p + 2; p + 1; p + 3; 1:p]
        isempty(groups[g]) || M.poly!(ax, groups[g]; color=cols[g], strokecolor=(g <= p ? :white : EDGE), strokewidth=stroke)
    end
    extra === nothing || extra(ax)
    for (e, j) in zip(eqs, idx)
        y = e - p0; n = normalize(cross(e1, e2))
        abs(dot(y, n)) < 1e-6 && maximum(abs.([dot(y, e1), dot(y, e2)])) <= halfw &&
            M.scatter!(ax, [Point2f(dot(y, e1), dot(y, e2))]; color=:black, marker=(j == 1 ? :circle : :diamond), markersize=msize, strokecolor=:white, strokewidth=(msize < 8 ? 0.5 : 1))
    end
    M.limits!(ax, -halfw, halfw, -halfw, halfw)
    file === nothing || M.save(file, fig)
    return [length(g) for g in groups]
end

@isdefined(KNOT3D_INTERACTIVE) || for ext in ("png", "pdf")
    if KQ == 3
        panel_a(joinpath(OUT, "$(name)_a.$ext"); azimuth=0.3pi, elevation=0.3pi, lims=nothing)
        n = panel_b(joinpath(OUT, "$(name)_b.$ext"), zeros(3), [1.0, 0, 0], [0, 1.0, 0], 2.5;
                    xlabel=M.L"x", ylabel=M.L"y", ticks=-2:1:2, stroke=0.15)
    else
        panel_a(joinpath(OUT, "$(name)_a.$ext"); azimuth=0.3pi, elevation=0.3pi, lims=nothing)
        q = eqs[findfirst(==(1), idx)]; Q, _ = block_basis(q)
        e1 = normalize(Q[:, 1]); e2 = normalize(Q[:, 2] - dot(Q[:, 2], e1) * e1)
        a, b = 0.02, 0.1
        corners = [q + Q * [s1 * a, s2 * b, 0.0] for (s1, s2) in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))]
        outline(ax) = M.lines!(ax, [Point2f(dot(x - q, e1), dot(x - q, e2)) for x in corners];
                               color=VIOLET, linewidth=2, linestyle=:dash)
        n = panel_b(joinpath(OUT, "$(name)_b.$ext"), q, e1, e2, 0.3;
                    xlabel=M.L"\zeta_1", ylabel=M.L"\zeta_2", ticks=-0.2:0.1:0.2, extra=outline, msize=5)
    end
    ext == "pdf" && println("section polygons per category: ", n)
end
println(@sprintf("total %.0f s", time() - t00))
