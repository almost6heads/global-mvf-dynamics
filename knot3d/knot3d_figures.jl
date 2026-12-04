#
# knot3d_figures.jl
#
# Creates the panels of Figures fig:knot (trefoil) and fig:knotvar (variant)
# in Section 2.3 of the paper from the saved stage-1 runs, which are written
# by knot3d_simulations.jl. Run from the top folder of the repository with
#
#     julia --project=. -t 8 knot3d/knot3d_figures.jl
#
# Output: knot3d/results/paper/{knot,knotvar}_{a,b}.{pdf,png}. Each figure
# takes about one minute.
#

include(joinpath(@__DIR__, "knot3d_simulations.jl"))

isfile(TREFOIL_RUN) || error("$(relpath(TREFOIL_RUN, ROOT)) not found, run knot3d_simulations.jl trefoil first")
isfile(VARIANT_RUN) || error("$(relpath(VARIANT_RUN, ROOT)) not found, run knot3d_simulations.jl variant first")
knot_run(TREFOIL_ENV, "plots/plot_paper.jl", [TREFOIL_RUN, "name=knot", "p=6"])
knot_run(VARIANT_ENV, "plots/plot_paper.jl", [VARIANT_RUN, "name=knotvar", "p=6"])
