#
# ch3d_interactive.jl
#
# Interactive view of the panels of Figure 1 (Section 2.1) in a
# GLMakie window. Run from the top folder of the repository with
#
#     julia --project=. ch3d/ch3d_interactive.jl [a|b]
#
# where a (default) is the full view and b the close-up of the cluster of
# equilibria near the positive alpha3-axis. The scene is built by the same
# functions as the paper figure (ch3d_figures.jl) from the saved pole run
# (results/run_pole_3e-4_2e-5.jld2, written by ch3d_simulations.jl).
#
# In the window: Drag with the left mouse button to rotate, scroll to zoom,
# and drag with the right mouse button to move. The toggles on the right show or
# hide the layers. The button "save view" writes the current view to
# results/ch3d_view_<n>.png and prints its azimuth and elevation, which can
# be used in ch3d_figures.jl. The script ends when the window is closed.
#

using GLMakie
include(joinpath(@__DIR__, "ch3d_figures.jl"))

"""
    fig = ch3d_interactive(panel::String; visible::Bool=true)

Open the panel `panel` ("a" or "b") in a GLMakie window, with toggles for
the layers and a button which saves the current view.
"""
function ch3d_interactive(panel::String; visible::Bool=true)
    #
    # The interactive view of a panel
    #

    GLMakie.activate!(; title="Cahn-Hilliard example, panel ($panel)", visible=visible)
    r = ch3d_load(joinpath(@__DIR__, "results", "run_pole_3e-4_2e-5.jld2"))
    fig = if panel == "a"
        ch3d_panel(r, nothing; azimuth=0.9pi, elevation=0.15pi, protrusions=(45, 85, 50, 0))
    else
        ch3d_zoom_panel(r, nothing; lo=[-0.3, -0.3, 0.45], hi=[0.3, 0.3, 0.95],
                        azimuth=0.35pi, elevation=0.12pi, protrusions=(95, 25, 50, 0))
    end
    resize!(fig, 1300, 900)
    ax = content(fig[1, 1])
    layers = [("unstable manifolds", p -> p isa GLMakie.Lines),
              ("Morse sets", p -> p isa GLMakie.Mesh),
              ("edges of the Morse sets", p -> p isa GLMakie.LineSegments),
              ("equilibria", p -> p isa GLMakie.Scatter)]
    controls = GridLayout(fig[1, 2]; tellheight=false, valign=:top)
    row = 0
    for (name, select) in layers
        plots = filter(select, ax.scene.plots)
        isempty(plots) && continue
        row += 1
        toggle = Toggle(controls[row, 1]; active=true)
        Label(controls[row, 2], name; halign=:left)
        on(toggle.active) do v
            foreach(p -> (p.visible = v), plots)
        end
    end
    button = Button(controls[row + 1, 1:2]; label="save view")
    on(button.clicks) do _
        n = 1
        while isfile(joinpath(@__DIR__, "results", "ch3d_view_$n.png"))
            n += 1
        end
        file = joinpath(@__DIR__, "results", "ch3d_view_$n.png")
        save(file, fig)
        println("Saved ", file, ": azimuth = ", round(ax.azimuth[] / pi; digits=3),
                "pi, elevation = ", round(ax.elevation[] / pi; digits=3), "pi")
    end
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    fig = ch3d_interactive(isempty(ARGS) ? "a" : ARGS[1])
    wait(display(fig))
end
