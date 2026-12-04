#
# knot3d_figures.jl
#
# Creates the panels of Figures 4 (trefoil) and 5 (variant) in Section 2.3
# of the paper from the saved runs, which are written by
# knot3d_simulations.jl. Run from the top folder of the repository with
#
#     julia --project=. -t 8 knot3d/knot3d_figures.jl
#
# Output: knot3d/results/{knot,knotvar}_{a,b}.{pdf,png}. The trefoil takes
# about three minutes and the variant about one and a half, most of which
# is needed to load the run and to recompute its multivector field (see
# lib/runio.jl).
#

include(joinpath(@__DIR__, "knot3d_simulations.jl"))

for (run, task) in ((TREFOIL_RUN, "trefoil"), (VARIANT_RUN, "variant"))
    if !isfile(run)
        error("$(relpath(run, ROOT)) not found, run knot3d_simulations.jl $task first")
    end
end
knot_run(TREFOIL_ENV, "plots/panels.jl", [TREFOIL_RUN, "name=knot", "p=6"])
knot_run(VARIANT_ENV, "plots/panels.jl", [VARIANT_RUN, "name=knotvar", "p=6"])
