# Strongly rotating foci and the van der Pol oscillator (Section 2.2)

This folder contains the code which reproduces every number and the four panels of Figures 2 and 3 of Section 2.2
of the paper (Thorpe and Wanner, *Global dynamics via multivector fields on Lefschetz complexes*, see the
[top-level README](../README.md)).

The example is the van der Pol oscillator, system (3) of the paper with μ = 1. Its only equilibrium is an unstable
focus which rotates faster than it expands, and on a triangulation which is not adapted to the flow, the finest
strongly accumulating multivector field consists of a single multivector which contains everything. The remedy is to
build numerical knowledge about the flow into the triangulation. The region X is bounded by a periodic orbit of a
rotated vector field, further periodic orbits of rotated vector fields serve as *firewalls*, and arcs of rotated
orbits serve as *dams*. On this triangulation, the finest strongly accumulating multivector field (Theorem 4.22,
computed by `create_strong_mvf` of ConleyDynamics.jl) has exactly two Morse sets, the unstable equilibrium and an
annulus around the limit cycle. For the annulus, all hypotheses of the periodic-orbit theorem (Theorem 5.10) are
verified, up to the sampling of the vector field.

<p align="center">
  <img src="results/vdp_a1.png" width="420"
       alt="The region X of the van der Pol example with four firewalls and without dams, with five Morse sets">
  <img src="results/vdp_a2.png" width="420"
       alt="The region X with firewalls and dams, with the Morse set of the limit cycle colored by four subcollections">
  <br>
  <em>Figure 2 of the paper. (a) The region X with the four firewalls (black curves) and without dams: Besides the
  Morse sets of the equilibrium (vermillion) and of the limit cycle (green) there are three Morse sets with trivial
  Conley index (gray). (b) With the dams (vermillion curves), only the two Morse sets remain. The Morse set of the
  limit cycle is colored by the subcollections C<sub>0</sub> to C<sub>3</sub> for p = 4.</em>
</p>

<p align="center">
  <img src="results/vdp_b1.png" width="420"
       alt="Close-up of the triangulation near the equilibrium, with the multivector of the equilibrium in orange">
  <img src="results/vdp_b2.png" width="420"
       alt="The same window for a triangulation without firewalls and dams, where everything is one multivector">
  <br>
  <em>Figure 3 of the paper. (a) Multivectors near the equilibrium (black dot): The multivector of the equilibrium
  (orange) has 159 triangles, multivectors with two triangles are light blue, and all others consist of a single
  triangle. (b) The same window for a triangulation with 14,233 triangles without firewalls and dams, where the
  multivector field consists of a single multivector.</em>
</p>

All commands are run from the top folder of the repository, see the [top-level README](../README.md) for the
installation.

## Running

All computations cited in the paper, about 20 minutes with 4 threads and a peak memory of 4.2 GB. The reports are
written to `vdp2d/results/`:

    julia --project=. -t 4 vdp2d/vdp2d_simulations.jl

The four panels of Figures 2 and 3 from the saved runs, about 20 seconds:

    julia --project=. vdp2d/vdp2d_figures.jl

Without arguments, `vdp2d_simulations.jl` runs the task group `paper`, i.e., the tasks `orbit`, `control_strong`,
`nodams_strong`, `final_strong`, `refined_strong`, and `final_strong_nt` of the table below. Single tasks can be
given as arguments, for example `julia --project=. -t 4 vdp2d/vdp2d_simulations.jl final_strong`. The figure script
needs the runs of the tasks `control_strong`, `nodams_strong`, and `final_strong`. With the option `--plain`, the
Morse set of the limit cycle in Figure 2(b) is drawn in a single color.

Optional: The same computations with the accumulating multivector field of `create_planar_mvf` instead of the
strongly accumulating one, about 16 minutes. They are not used in the paper and serve only for comparison. They
write the reports `control.txt`, `nodams.txt`, `final.txt`, and `refined.txt`, which are not part of the repository,
and the figure script draws them with the option `--acc`:

    julia --project=. -t 4 vdp2d/vdp2d_simulations.jl accumulating

## Where the statements in the paper come from

All output files are in `vdp2d/results/`.

| statement in Section 2.2 | task | output file |
|---|---|---|
| The origin is an unstable focus with eigenvalues (1 ± i√3)/2, and the ratio of rotation and expansion rate is √3 ≈ 1.73. The limit cycle is traversed clockwise and crosses the positive x-axis at x ≈ 2.009 | `orbit` | `orbit.txt` |
| The periodic orbits Γ<sub>α</sub> of the rotated vector fields lie inside the limit cycle and are exit curves for α < 0, enclose it and are entrance curves for α > 0, and shrink to the origin as α approaches arctan(−μ/2) ≈ −0.4636 | `orbit` | `orbit.txt` |
| Without firewalls and dams (14,233 triangles, refined near the equilibrium), the multivector field consists of a single multivector, which contains all cells of X (Figure 3(b)) | `control_strong` | `control_strong.txt` |
| With the four firewalls and without dams (187,321 triangles), there are three additional Morse sets with trivial Conley index (Figure 2(a)) | `nodams_strong` | `nodams_strong.txt` |
| Every boundary point of X is a strong entrance point, and the angle between the vector field and the boundary is bounded below | `final_strong` | `final_strong.txt` (line "boundary of X": Margins 0.1059 and 0.1044, no two-sided edges) |
| The firewall and dam polygons have the vertex spacing 0.02, down to 0.005 on the dams, and the vector field crosses them in the correct direction at 50 sample points per edge and at all vertices | `final_strong` | `final_strong.txt` (lines "firewalls" and "dams", and the mesh checks "firewall" and "dam": No violations) |
| The triangulation has 244,351 triangles. The finest strongly accumulating multivector field has 243,041 multivectors, compared to 243,150 for the flow-induced one, and the iteration becomes stationary after a single step. The multivector of the equilibrium consists of 159 triangles, all others of at most two (Figure 3(a)) | `final_strong` | `final_strong.txt` (lines "triangulation", "strongly accumulating multivector field", and "multivector field") |
| Exactly two Morse sets: The multivector of the equilibrium, with the Conley index 0, 0, 1, and the annulus U with 54,748 triangles, which lies within distance 0.09 of the limit cycle and has the Conley index 1, 1, 0. The connection goes from the equilibrium to the limit cycle | `final_strong` | `final_strong.txt` (lines "Morse sets" and "connection") |
| On a refined triangulation with 584,458 triangles, the same two Morse sets, with 433 triangles in the one of the equilibrium | `refined_strong` | `refined_strong.txt` |
| A stricter edge test with 100 sample points on every edge, including its vertices, leads to exactly the same multivector field | `final_strong_nt` | `final_strong_nt.txt` (line "comparison with the standard edge test": The stricter test changes the transitions of 222 cells in each direction, but the multivector field and its dual are identical. All other numbers agree with `final_strong.txt`) |
| Hypothesis (L): The Lefschetz homology of U over the rationals has dimensions 1, 1, 0, and the mouth of U is empty | `final_strong` | `final_strong.txt` (line "(L)") |
| About 7% of the edges of the digraph G<sub>C</sub> point backward along the orbit, and (C1)–(C4) hold for p = 3, 4, 6, 8 | `final_strong` | `final_strong.txt` (line "C": 6.6%, and the lines "angular partition") |
| Hypothesis (D): The Lyapunov-type test gives v · f(y) ≥ 0.9995 \|f(y)\| at all sample points, for every multivector in U | `final_strong` | `final_strong.txt` (line "(D)") |
| The complete computation takes about four minutes | `final_strong` | `final_strong.txt` (line "total time") |
| Figures 2 and 3 | `vdp2d_figures.jl` | `vdp_{a1,a2,b1,b2}.{pdf,png}` |

The `.jld2` files contain the mesh, the curves, the multivector and the Morse set of every triangle, the Conley
indices, and the partition for p = 4, see "Data files" in the top-level README. They are read by `vdp2d_figures.jl`
(function `vdp2d_load`). The folder `export_final_strong/` contains the final triangulation as plain text files
(vertices, triangles, boundary loop, firewalls, dams, and the Morse set of every triangle), for use with other
implementations of multivector fields, see its `README.txt`. `simulations_log.txt` is the console output of a
complete run of `vdp2d_simulations.jl`.

## Files

| file | content |
|---|---|
| `vdp2d_model.jl` | The van der Pol vector field (3), its Jacobian, and the limit cycle (`vdp_cycle`). The rotated vector fields f<sub>α</sub> = R<sub>α</sub> f: Their periodic orbits on a ray from the equilibrium, found by scanning and bisection of the return map (`rotated_orbits`), and their polygons (`cycle_polygon`). Margins of polygons and polylines (`edge_margin`, `vertex_margin`, `polygon_side`, `polyline_side`), and the dams (`make_dam`, `make_inner_dam`). |
| `vdp2d_mesh.jl` | The planar mesh (`Mesh2`), the constrained quality Delaunay triangulation with the firewalls and dams as constraints (`domain_delaunay`), the simplicial complex of ConleyDynamics (`to_complex`), the dynamical transitions of single cells with the rules of `create_planar_mvf` (`vertex_targets`, `edge_targets`), the checks of the boundary (`boundary_check`), of the firewalls (`firewall_check`), and of the dams (`dam_check`) on the mesh, and point location. |
| `vdp2d_morse.jl` | The computation: `vdp2d_block` (curves, dams, triangulation, checks), `vdp2d_analyze` (`create_strong_mvf` or `create_planar_mvf`, statistics of the multivectors, `morse_sets`, `conley_index`, and with `proof = true` the hypotheses (L), (C1)–(C4), and (D) with the functions `mvf_digraph`, `cyclic_partition_angular`, `check_cyclic_conditions`, and `check_brick_lyapunov` of ConleyDynamics), and `vdp2d_export` (the plain text export). The configuration is a NamedTuple (`VDP2D_DEFAULTS`, `vdp2d_config`). |
| `vdp2d_simulations.jl` | Runs all computations cited in the paper (task group `paper`, the default), the comparison with the accumulating multivector field (group `accumulating`), or single tasks. |
| `vdp2d_figures.jl` | Creates the four panels of Figures 2 and 3. |
| `results/` | The output of the scripts (see above). |

## Details of the computation

* **Curves.** For a given angle α, the periodic orbits of f<sub>α</sub> which cross the ray {y = 0, x > 0} are the
  fixed points of the return map. They are found by scanning x ∈ [0.02, 4] on a logarithmic grid of 120 points and by
  bisection, and they are traced in arc length with the Runge–Kutta method of order four (step h/4). The outermost
  orbit is sampled as a polygon with the vertex spacing h = 0.02, which is halved (at most four times) until the
  vector field crosses it in one direction at 50 sample points of every edge and at every vertex. The region X is
  bounded by Γ<sub>0.2</sub>, and the firewalls are Γ<sub>α</sub> for α = −0.46, −0.4, −0.02, and 0.02.
* **Dams.** In every annulus between two firewalls of the same kind, and between Γ<sub>0.02</sub> and the boundary,
  a dam is an arc of an orbit of f<sub>β</sub> from the upstream to the downstream curve, where β = α/2 for the angle
  α of the bounding curve closer to the limit cycle. Its end point is inserted into the downstream polygon. A last dam
  is the orbit of f<sub>−0.23</sub>, traced backward from Γ<sub>−0.46</sub> into the equilibrium and stopped at
  distance 0.02 from it. The spacing of each dam is halved until the vector field crosses it in one direction at all
  sample points.
* **Triangulation.** The triangulation is computed with DelaunayTriangulation.jl, with the boundary polygon, the
  firewalls, and the dams as constraints. It uses the minimal angle 25° and the maximal edge length 0.1, the edge
  length 0.01 within distance 0.15 of the equilibrium and within distance 4h of all curves, and elsewhere
  0.3 |f| / ‖Df‖, clamped to the interval [0.01, 0.1]. The random number generator is seeded, so the triangulation
  is reproducible.
* **Checks on the mesh.** With the rules of `create_planar_mvf` (vertex transitions by the direction of the vector
  field, edge transitions by the sign of its normal component at 10 interior points), the code checks that every
  cell on a firewall or dam has its transitions on the downstream side, and that every boundary edge is one-sided
  with an inward transition. The margins of the boundary edges are sampled at 50 points.
* **Multivector field.** `create_strong_mvf` of ConleyDynamics computes the finest strongly accumulating multivector
  field (Theorem 4.22 of the paper) from the sampled dynamical transitions of the flow and of the reversed flow
  (Remark 4.12). This is not rigorous. A rigorous version would verify the sign conditions with interval arithmetic.
* **Hypotheses of Theorem 5.10.** Hypothesis (L) is computed with `conley_index` on the complex over the rationals.
  For (C1)–(C4), the subcollection C<sub>i</sub> consists of the multivectors in U whose vertex barycenter lies in
  the i-th of p angular sectors around the origin, numbered clockwise, i.e., in the direction of the flow. With a
  counterclockwise numbering, (C4) fails for every start multivector. Hypothesis (D) is checked on every brick
  B<sub>V</sub> with a linear Lyapunov function, in the normalized mean direction of the vector field at the
  barycentric sample points of order 2 of the cells of V.
