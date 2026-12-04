#
# knot3d_interactive.jl
#
# Interactive view of panel (a) of Figure fig:knot (trefoil) or fig:knotvar
# (variant) of Section 2.3 in a GLMakie window. Run from the top folder of
# the repository with
#
#     julia --project=. -t 8 knot3d/knot3d_interactive.jl [trefoil|variant]
#
# The scene is built by the same code as the paper figure (plots/plot_paper.jl)
# from the saved stage-1 run, which is written by knot3d_simulations.jl.
# Preparing the data takes about a minute. In addition to the orbit Morse set,
# colored by its six subcollections, and the equilibria, the window can show
# the periodic orbit itself and the other Morse sets (both hidden at first).
#
# In the window: drag with the left mouse button to rotate, scroll to zoom,
# drag with the right mouse button to move. The toggles on the right show or
# hide the layers. The button "save view" writes the current view to
# results/paper/<name>_view_<n>.png and prints its azimuth and elevation,
# which can be used in plots/plot_paper.jl. The script ends when the window
# is closed.
#

include(joinpath(@__DIR__, "knot3d_simulations.jl"))
const MODEL = isempty(ARGS) ? "trefoil" : ARGS[1]
MODEL in ("trefoil", "variant") || error("usage: knot3d_interactive.jl [trefoil|variant]")
for (k, v) in (MODEL == "trefoil" ? TREFOIL_ENV : VARIANT_ENV)
    ENV[k] = v
end
const VISIBLE = !("--hidden" in ARGS)
const KNOT3D_INTERACTIVE = true
const NAME = MODEL == "trefoil" ? "knot" : "knotvar"
empty!(ARGS)
append!(ARGS, [MODEL == "trefoil" ? TREFOIL_RUN : VARIANT_RUN, "name=$NAME", "p=6"])
include(joinpath(@__DIR__, "plots", "plot_paper.jl"))
using GLMakie

GLMakie.activate!(; title="Knot example ($MODEL), panel (a)", visible=VISIBLE)
fig = panel_a(nothing; azimuth=0.3pi, elevation=0.3pi, lims=nothing)
resize!(fig, 1300, 900)
ax = content(fig[1, 1])
subcollections = filter(p -> p isa GLMakie.Mesh, ax.scene.plots)
equilibria = filter(p -> p isa GLMakie.Scatter, ax.scene.plots)

# Additional layers: the periodic orbit, and the other Morse sets
K = [Point3f(knot_point(2pi * k / 2000)...) for k in 0:2000]
orbit = lines!(ax, K; color=:black, linewidth=2, visible=false)
others = [mesh!(ax, surf([c for c in tets if cat[c] == g]); color=(col, 0.35),
                transparency=true, visible=false)
          for (g, col) in ((p + 1, GRAYM), (p + 3, GRAYD)) if any(c -> cat[c] == g, tets)]

controls = GridLayout(fig[1, 2]; tellheight=false, valign=:top)
layers = vcat([("subcollection C$(i-1)", [subcollections[i]], true) for i in eachindex(subcollections)],
              [("equilibria", equilibria, true), ("periodic orbit", [orbit], false),
               ("other Morse sets", others, false)])
for (row, (label, plots, active)) in enumerate(layers)
    isempty(plots) && continue
    toggle = Toggle(controls[row, 1]; active=active)
    Label(controls[row, 2], label; halign=:left)
    on(toggle.active) do v
        foreach(q -> (q.visible = v), plots)
    end
end
button = Button(controls[length(layers) + 1, 1:2]; label="save view")
on(button.clicks) do _
    n = 1
    while isfile(joinpath(OUT, "$(NAME)_view_$n.png"))
        n += 1
    end
    file = joinpath(OUT, "$(NAME)_view_$n.png")
    save(file, fig)
    println("Saved ", file, ": azimuth = ", round(ax.azimuth[] / pi; digits=3),
            "pi, elevation = ", round(ax.elevation[] / pi; digits=3), "pi")
end

VISIBLE && wait(display(fig))
