# A Galerkin approximation of the Cahn–Hilliard equation (Section 2.1)

This folder contains the code which reproduces every number and both panels of Figure 1 of Section 2.1 of the paper
(Thorpe and Wanner, *Global dynamics via multivector fields on Lefschetz complexes*, see the
[top-level README](../README.md)).

The example is the three-dimensional Galerkin approximation, system (2) of the paper, of the Cahn–Hilliard equation
on the rectangle (0,1) × (0,0.9) with mass μ = 0.1 and λ = 36. The system is a gradient system with 15 hyperbolic
equilibria. A box around the global attractor is decomposed into an unstructured tetrahedral mesh with TetGen, the
flow-induced multivector field (Definition 4.9) is computed with `create_spatial_mvf` of ConleyDynamics.jl, and its
finest Morse decomposition and Conley indices are compared with the equilibria. On a uniform mesh, two clusters of
three nearby equilibria each remain in one Morse set. A mesh which is refined only near these clusters isolates every
equilibrium in a Morse set of its own, with the Conley index of a hyperbolic equilibrium of the same Morse index.

<p align="center">
  <img src="results/ch3d_lambda36_a.png" width="420"
       alt="The 15 Morse sets of the Cahn-Hilliard Galerkin system in the attracting box, colored by Conley index, with the equilibria and connecting orbits">
  <img src="results/ch3d_lambda36_b.png" width="420"
       alt="Close-up of the three Morse sets near the positive alpha3-axis, each shown through its tetrahedra">
  <br>
  <em>Figure 1 of the paper. (a) The 15 Morse sets on the locally refined mesh with 158,699 tetrahedra, colored by
  index (index 0 blue, 1 green, 2 orange, 3 vermillion). The dark curves are the unstable manifolds of the index-1
  equilibria. (b) Close-up of the cluster near the positive α<sub>3</sub>-axis. Each of the three Morse sets is a
  single multivector.</em>
</p>

All commands are run from the top folder of the repository, see the [top-level README](../README.md) for the
installation.

## Running

All computations, about 1 minute with 4 threads and a peak memory of 2.2 GB. The reports are written to
`ch3d/results/`:

    julia --project=. -t 4 ch3d/ch3d_simulations.jl

The two panels of Figure 1 from the saved pole run, about 20 seconds:

    julia --project=. ch3d/ch3d_figures.jl

Optional: An interactive view of panel (a) or (b) in a window, which can be rotated and zoomed with the mouse. It has
toggles for the layers and a button that saves the current view (this needs a display, see the top-level README):

    julia --project=. ch3d/ch3d_interactive.jl a

Single tasks can be run with, for example, `julia --project=. -t 4 ch3d/ch3d_simulations.jl pole`. The tasks are
`equilibria`, `scan`, `uniform1`, `uniform2`, and `pole`, see the table below. Use at most 4 threads, since larger
meshes than the ones below can exhaust the memory of a laptop.

## Where the statements in the paper come from

All output files are in `ch3d/results/`.

| statement in Section 2.1 | task | output file |
|---|---|---|
| For λ = 36, there are 15 hyperbolic equilibria: The homogeneous state of index 3, four stable equilibria on the α<sub>1</sub>- and α<sub>2</sub>-axes, two equilibria of index 1 on the α<sub>3</sub>-axis, and four equilibria of index 1 and four of index 2 away from the axes | `equilibria` | `equilibria.txt` (coordinates, Morse indices 0 to 3: 4, 6, 4, 1) |
| Two equilibria of index 2 lie close to each equilibrium on the α<sub>3</sub>-axis, at a distance of about 0.3 | `equilibria` | `equilibria.txt` (smallest pairwise distances 0.2993) |
| The flow points strictly into the box with R ≈ (1.158, 1.105, 0.967) | `equilibria` | `equilibria.txt` (half sides and the maximal outward normal component on the faces) |
| Between λ = 28.5 and 29, the equilibria on the α<sub>3</sub>-axis change their Morse index from 2 to 1, and four new equilibria of index 2 appear (11 → 15 equilibria) | `scan` | `scan.txt` (also the primary bifurcations at λ ≈ 10.2, 12.6, 22.7) |
| Uniform mesh with 18,864 tetrahedra: 11 Morse sets. The eight equilibria of index 0 and 1 away from the α<sub>3</sub>-axis and the homogeneous state are isolated with the correct Conley index, and the two clusters of three equilibria each lie in one Morse set with the Conley index of an index-2 equilibrium | `uniform1` | `run_uniform_1e-3.txt` |
| Uniform mesh with 95,203 tetrahedra: The equilibrium on the α<sub>3</sub>-axis and one of its neighbors lie in a single multivector with trivial Conley index, in no Morse set | `uniform2` | `run_uniform_2e-4.txt` (last lines before "Total time") |
| Locally refined mesh with 158,699 tetrahedra (maximal volume 3·10<sup>−4</sup>, and 2·10<sup>−5</sup> near the α<sub>3</sub>-axis): 15 Morse sets, each with exactly one equilibrium and the correct Conley index. The complete computation takes less than a minute | `pole` | `run_pole_3e-4_2e-5.txt` |
| Each of the 15 Morse sets is a single multivector, with between 1 and 121 tetrahedra | `pole` | `run_pole_3e-4_2e-5.txt` (columns `tets` and `mvs`, line "single multivector: 15 of 15") |
| Figure 1 | `ch3d_figures.jl` | `ch3d_lambda36_{a,b}.{pdf,png}` |

The `.jld2` files contain the mesh (vertex coordinates and tetrahedra), the Morse set of every tetrahedron, the Conley
indices, the equilibria, and the parameters of each run, see "Data files" in the top-level README. They are read by
`ch3d_figures.jl` and `ch3d_interactive.jl` (function `ch3d_load`). `simulations_log.txt` is the console output of a
complete run of `ch3d_simulations.jl`.

## Files

| file | content |
|---|---|
| `ch3d_model.jl` | The Galerkin system (2): `CHParams` (the defaults are the values of the paper, λ = 36, μ = 0.1, a = 1, b = 0.9), the vector field, its Jacobian and energy, all equilibria by Newton's method, the attracting box `ch3d_box` with its derivation, and a numerical inflow check. |
| `ch3d_mesh.jl` | The TetGen mesh of the box (`box_tetmesh`), the local refinement near the α<sub>3</sub>-axis (`pole_sizefun`), the conversion to a simplicial complex of ConleyDynamics over GF(2), point location, and the inflow check on the mesh boundary. |
| `ch3d_morse.jl` | The computation for one mesh (`ch3d_morse_decomposition`): Mesh, `create_spatial_mvf`, `morse_sets`, `conley_index`, matching of Morse sets and equilibria, and for every equilibrium outside all Morse sets the multivector which contains it, with its Conley index. |
| `ch3d_simulations.jl` | Runs all computations cited in the paper (the tasks above). |
| `ch3d_figures.jl` | Creates the two panels of Figure 1 from the pole run: (a) the whole box, (b) a close-up of the cluster near the positive α<sub>3</sub>-axis with the three Morse sets drawn as their tetrahedra. |
| `ch3d_interactive.jl` | Interactive GLMakie view of the panels of Figure 1, with toggles for the layers and a button which saves the current view as `results/ch3d_view_<n>.png`. |
| `results/` | The output of the scripts (see above). |

## Details of the computation

* **Mesh.** `box_tetmesh` calls TetGen with the switches `pQq1.3/12a<maxvol>`, i.e., it computes a constrained
  Delaunay quality mesh with Steiner points. The mesh is unstructured and not adapted to the vector field. For the
  pole run, every tetrahedron whose barycenter satisfies |α<sub>1</sub>|, |α<sub>2</sub>| < 0.45 and
  |α<sub>3</sub>| > 0.35 is refined until its volume is at most `polevol`. TetGen is deterministic, so the meshes are
  reproducible.
* **Multivector field.** `create_spatial_mvf` of ConleyDynamics computes, for every vertex, edge, and triangle, an
  approximation of its dynamical transition by evaluating the vector field at sample points (Remark 4.12 of the
  paper). It then forms the minimal multivector field which allows for all of these transitions by merging locally
  closed hulls (Theorem 4.4). This is not rigorous. The box is an attractor block, so exit cells do not occur.
* **Morse sets and Conley indices.** `morse_sets` returns the nontrivial Morse sets of the finest Morse decomposition,
  and `conley_index` the Betti numbers of the Conley index of each of them, over GF(2). A Morse set is reported as
  correct if it contains exactly one equilibrium and its Conley index is the one of a hyperbolic equilibrium of the
  same Morse index. By Corollary 4.15 of the paper, the closure of the union of the cells of every Morse set is an
  isolating block for the flow with the same Conley index.
* **Orbits in the figure.** The connecting orbits are computed by the Runge–Kutta method of order four, starting
  along the unstable eigenvectors. They are not part of the combinatorial computation.
