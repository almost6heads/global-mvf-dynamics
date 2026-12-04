# A knotted periodic orbit in three dimensions (Section 2.3)

This folder contains the code which reproduces every number and the four panels of Figures 4 and 5 of Section 2.3
of the paper (Thorpe and Wanner, *Global dynamics via multivector fields on Lefschetz complexes*, see the
[top-level README](../README.md)).

The example is a flow in three dimensions with a prescribed attracting periodic orbit, equation (4) of the paper.
For a polynomial F = F<sub>1</sub> + i F<sub>2</sub> whose zero set K is a closed curve, the vector field

    f = (∇F₁ × ∇F₂) / (1 + |F|²) − ν ∇Φ,      Φ = |F|² / 2,

has K as a periodic orbit, and Φ is a Lyapunov function. For F = w² − u³ with u = x + iy, s = |u|² − R², and
w = s + iLz, the orbit K is a trefoil knot. The flow has seven equilibria, and the region X is the cube [−2.5, 2.5]³.
Level sets of |F|, across which the flow points in one direction only, are used as barriers in the tetrahedral mesh.
The finest strongly accumulating multivector field (Theorem 4.22, computed by `create_strong_mvf` of
ConleyDynamics.jl) then has six Morse sets, one of which is a knotted solid torus around K with the Conley index of
an attracting periodic orbit. After one small cycle of multivectors, an artifact of the mesh, is merged into a single
multivector (Remark 4.23), all hypotheses of the periodic-orbit theorem (Theorem 5.10) are verified, up to the
sampling of the vector field. A variant along a (2,1) torus curve with strongly hyperbolic equilibria shows that
isolating blocks at the equilibria isolate every equilibrium in a small Morse set.

<p align="center">
  <img src="results/paper/knot_a.png" width="420"
       alt="The Morse set of the trefoil periodic orbit, a knotted solid torus, colored by six subcollections, with the seven equilibria">
  <img src="results/paper/knot_b.png" width="420"
       alt="Section of the tetrahedral mesh by the plane z = 0, with the sections of the Morse sets">
  <br>
  <em>Figure 4 of the paper. (a) The Morse set of the trefoil periodic orbit on a mesh with 1,061,495 tetrahedra,
  colored by the subcollections C<sub>0</sub> to C<sub>5</sub> for p = 6. The black disks are the three equilibria
  of index one, and the diamonds are the four equilibria of index two. (b) The section of the mesh by the plane
  z = 0, which contains all seven equilibria.</em>
</p>

<p align="center">
  <img src="results/paper/knotvar_a.png" width="420"
       alt="The Morse set of the periodic orbit of the variant, which winds twice around the z-axis, colored by six subcollections">
  <img src="results/paper/knotvar_b.png" width="420"
       alt="Close-up of a section of the mesh of the variant through the saddle, with the section of its isolating block">
  <br>
  <em>Figure 5 of the paper. (a) The Morse set of the periodic orbit of the variant, which winds twice around the
  z-axis, colored as in Figure 4(a). (b) A close-up of the section of the mesh through the saddle q, with the section
  of its isolating block (dashed) and its Morse set (medium gray).</em>
</p>

All commands are run from the top folder of the repository, see the [top-level README](../README.md) for the
installation.

## Running

All computations cited in the paper, about 30 minutes with 8 threads (the trefoil about 13 minutes, the variant
about 6 minutes, and the analyses the rest):

    julia --project=. -t 8 knot3d/knot3d_simulations.jl

The four panels of Figures 4 and 5 from the saved runs, about 4 minutes:

    julia --project=. -t 8 knot3d/knot3d_figures.jl

Optional: The comparison computations of Section 2.3 (other meshes, a finer sampling, and the accumulating
multivector field), about 50 minutes. They need the run of the trefoil, which is part of the repository or
computed by the first command:

    julia --project=. -t 8 knot3d/knot3d_simulations.jl comparison

Optional: An interactive view of Figure 4(a) (`trefoil`) or Figure 5(a) (`variant`), which can be rotated and zoomed
with the mouse. It has toggles for the six subcollections, the equilibria, the periodic orbit, and the other Morse
sets, and a button that saves the current view. Preparing the data takes about a minute:

    julia --project=. -t 8 knot3d/knot3d_interactive.jl trefoil

Without arguments, `knot3d_simulations.jl` runs the task group `paper`, i.e., the tasks `trefoil`, `variant`,
`periodic`, `numbers`, `maxF`, and `connection`. The group `comparison` consists of the tasks `unmerged`,
`trefoil_np10`, `trefoil_acc`, `trefoil_noshell`, and `variant_meshes`. Single tasks can be given as arguments, for
example `julia --project=. -t 8 knot3d/knot3d_simulations.jl periodic`.

The model parameters are constants which are read from environment variables when the code is loaded
(`model/knot_model.jl`). The driver scripts therefore run every step in a separate Julia process with the environment
of the respective model, and they print each of these commands. The environments are

* trefoil: `KNOT_C=5`,
* variant: `KNOT_PQ=2,1 KNOT_BETA=-0.6 KNOT_R=0.8 KNOT_L=1 KNOT_C=10`.

A single step can also be run by hand, for example

    KNOT_C=5 julia --project=. -t 8 knot3d/analysis/periodic_check.jl knot3d/results/stage1_C5.0_eps0.5_nu150_nv16_v0.02_q2.0_sh0.85-1.5_np6_strong_merged.jld2 arclength=1

## Where the statements in the paper come from

The output files are in `knot3d/results/`. The names of the trefoil runs start with
`stage1_C5.0_eps0.5_nu150_nv16_v0.02_q2.0_sh0.85-1.5` (abbreviated `T` below), and the ones of the variant are in
the folder `torus21_b-0.6_R0.8_L1.0` and start with
`stage1_C10.0_eps0.3_nu150_nv16_v0.02_q2.0_blk0.02x0.1_0.04x0.1_0.04x0.1-bv3.0e-7_sh1.5` (abbreviated `V` below).
The suffix `_np6_strong` denotes the finest strongly accumulating multivector field with 6 sample points, and
`_merged` the field after the merging of small cycles.

| statement in Section 2.3 | task | output file |
|---|---|---|
| Trefoil: The orbit K has length 18.79 and period T ≈ 0.792, and its speed varies between 7.29 and 138.5. Seven equilibria in the plane z = 0 with their Morse indices, eigenvalues, distances from the origin, and values of \|F\|. The vector field points strictly into the cube (cosine at most −0.035) | `numbers` | `paper/numbers_trefoil.txt` |
| Trefoil: The mesh with the tube \|F\| = 0.5 and the level sets \|F\| = 0.85 and 1.5 as constraints, the numbers of their triangles and their cosines with the normals, and the mesh with 1,061,495 tetrahedra | `trefoil` | `T_np6_strong.txt` |
| Trefoil: The finest strongly accumulating multivector field has 960,153 multivectors (968,868 for the accumulating one), and the iteration becomes stationary after K = 2 steps. No multivector has tetrahedra on both sides of a barrier. Six Morse sets with their Conley indices, the Morse set U of the orbit has 119,927 tetrahedra and contains all 400 test points on K. The timings of the steps | `trefoil` | `T_np6_strong.txt` |
| Trefoil: The cycle of 17 multivectors with 32 tetrahedra is merged into a single multivector, after which the field is still strongly accumulating with the same six Morse sets and Conley indices | `trefoil` | `T_np6_strong_merged.txt` |
| Trefoil: For the merged field, C consists of 112,681 multivectors, (L) holds, about 1.7% of the edges of G<sub>C</sub> point backward, and (C1)–(C4) hold for p = 4, 6, 8, while (C4) fails for three start multivectors for p = 3. The Lyapunov-type test (D) with the mean direction fails for one multivector, and with the optimized direction it succeeds with v · f(y) ≥ 0.529 \|f(y)\| | `periodic` | `T_np6_strong_merged_periodic_arcl.txt` |
| Trefoil: The maximum of \|F\| on the closure of U | `maxF` | `paper/maxF_trefoil.txt` |
| Trefoil: For the field before the merging, C consists of 112,697 multivectors, and (C4) fails for every p because of the cycle | `unmerged` | `comparison/T_np6_strong_periodic_arcl.txt` |
| Trefoil: The cycle cannot be removed by a finer sampling (10 sample points) | `trefoil_np10` | `comparison/T_np10_strong.txt`, `comparison/T_np10_strong_periodic_arcl.txt` |
| Trefoil: The cycle also occurs for the accumulating multivector field on the same mesh | `trefoil_acc` | `comparison/T.txt`, `comparison/T_periodic_arcl.txt` |
| Trefoil: Without the level set \|F\| = 0.85, the origin joins the cluster of the equilibria of index one, with the Conley index 0, 2, 0, 0, and only five Morse sets remain | `trefoil_noshell` | `comparison/stage1_C5.0_eps0.5_nu150_nv16_v0.02_q2.0_sh1.5_np6_strong.txt` |
| Variant: The orbit has length 12.18 and period T ≈ 1.92. The saddle q and the equilibria A and B of index two with their eigenvalues, and the inflow on the cube (cosine at most −0.020) | `numbers` | `paper/numbers_variant.txt` |
| Variant: The isolating blocks at the equilibria, the tube \|F\| = 0.3 and the level set \|F\| = 1.5 with their cosines, and the mesh with 457,502 tetrahedra. The multivector field has 416,852 multivectors, no cycle has to be merged, and there are four Morse sets: U with 25,464 tetrahedra and the Morse sets of q, A, and B, single multivectors with 50, 51, and 55 tetrahedra | `variant` | `V_np6_strong.txt`, `V_np6_strong_merged.txt` |
| Variant: (L) holds, (C1)–(C4) hold for p = 4, 6, 8 but not for p = 3, the test (D) with the mean direction fails for 40 of the 20,720 multivectors in C, and with the optimized direction it succeeds with v · f(y) ≥ 0.225 \|f(y)\| | `periodic` | `V_np6_strong_merged_periodic.txt` |
| Variant: Morse decompositions of the same type for the maximal volumes 0.014 and 0.03, for the level set \|F\| = 2, and for the tube \|F\| = 0.25 | `variant_meshes` | `comparison/torus21_b-0.6_R0.8_L1.0/stage1_..._np6_strong.txt` (four files) |
| Variant: The connection matrix over Z<sub>2</sub> | `connection` | `torus21_b-0.6_R0.8_L1.0/connection.txt` |
| Variant: The maximum of \|F\| on the closure of U | `maxF` | `paper/maxF_variant.txt` |
| Figures 4 and 5 | `knot3d_figures.jl` | `paper/{knot,knotvar}_{a,b}.{pdf,png}` |

`simulations_log.txt` is the console output of a complete run of `knot3d_simulations.jl`, and
`comparison/simulations_log.txt` the one of `knot3d_simulations.jl comparison`.

## Data files

Every run of the task group `paper` is saved as a JLD2 file with plain arrays only, see "Data files" in the
top-level README: The mesh (vertex coordinates and tetrahedra), the TetGen region of every tetrahedron, the
multivector and the Morse set of every tetrahedron, the Conley indices, the equilibria, the merged sets (as lists of
tetrahedra), the sampling, and metadata. The files have 8 to 19 MB. The runs of the group `comparison` are written
to `results/comparison` as well, but only their reports are part of the repository.

The multivector fields themselves are not stored, since they consist of millions of cells. Instead, `load_run` in
`lib/runio.jl` rebuilds the complex from the mesh with `tetmesh_to_euclidean`, recomputes the multivector field from
the vector field (with the stored sampling and merged sets), its Morse sets, and their Conley indices, and checks that
they agree with the stored ones. This takes about 3 minutes for the trefoil and 1.5 minutes for the variant, and it
makes every analysis a reproducibility check. Its result is reported in the first line of the reports of
`analysis/periodic_check.jl` and `analysis/merge_cycles.jl` ("recomputed multivectors, Morse sets, and Conley
indices agree with the file: true").

## Files

| file | content |
|---|---|
| `model/knot_model.jl` | The vector field (4): The Nambu term plus the dissipation for F = w² − u<sup>q</sup> and its variants, with the parameters read from the environment. |
| `lib/knotlib.jl` | Equilibria, the knot curve, level tubes, TetGen meshes, the multivector field, Morse sets, and point location. |
| `lib/shells.jl` | Level sets {\|F\| = c} as constraint surfaces, and the isolating blocks at the equilibria. |
| `lib/runio.jl` | Saving and loading the runs as JLD2 files (`save_run`, `load_run`, see above). |
| `lib/cyclic.jl` | The partition of the orbit Morse set by arc length along the knot. The digraph and the checks of (C2)–(C4) and (D) are the functions `mvf_digraph`, `check_cyclic_conditions`, and `check_brick_lyapunov` of ConleyDynamics. |
| `runs/stage1.jl` | One run: Mesh, multivector field, Morse sets, and Conley indices. |
| `analysis/merge_cycles.jl` | The merging of small cycles of the multivector digraph in the orbit Morse set (Remark 4.23). |
| `analysis/periodic_check.jl` | The hypotheses (L), (C1)–(C4), and (D) of Theorem 5.10. |
| `analysis/paper_numbers.jl`, `analysis/paper_maxF.jl` | The equilibria, eigenvalues, inflow, and orbit data, and max \|F\| on the closure of the orbit Morse set. |
| `analysis/connection_c5.jl` | The connection matrix of the variant. |
| `plots/plot_paper.jl` | The panels of Figures 4 and 5. |
| `knot3d_simulations.jl`, `knot3d_figures.jl` | The drivers for all computations and figures. |
| `knot3d_interactive.jl` | Interactive GLMakie view of Figure 4(a) or 5(a), with a button which saves the current view as `results/paper/<name>_view_<n>.png`. |
| `results/` | The output of the scripts (see above). |

## Details of the computation

* **Mesh.** `runs/stage1.jl` builds a TetGen mesh of the cube with the tube {|F| = ε} around the knot, the level sets
  of |F|, and optionally the isolating blocks at the equilibria as constraint surfaces. Every surface is checked to be
  crossed by the vector field in one direction at sample points on all of its triangles. TetGen is deterministic, so
  the meshes are reproducible.
* **Multivector field.** `create_strong_mvf` of ConleyDynamics computes the finest strongly accumulating multivector
  field (Theorem 4.22 of the paper) from the dynamical transitions of the flow and of the reversed flow, which are
  approximated with `npts` sample points in the interior of every edge and a grid of the same spacing on every
  triangle (`spatial_transitions`). This is not rigorous. A rigorous version would verify the sign conditions with
  interval arithmetic.
* **Merging.** `analysis/merge_cycles.jl` finds small cycles of the multivector digraph within the orbit Morse set
  (strongly connected sets of multivectors within a short arc of the orbit, with `cyclic_local_cycles` of
  ConleyDynamics) and passes the union of each of them as a merge set to `create_strong_mvf`. The result is the
  multivector field of Theorem 4.22(b) of the paper, which is again strongly accumulating.
* **Subcollections.** For (C1)–(C4), the orbit K is divided into p arcs of equal length, numbered in the direction
  of the flow, and C<sub>i</sub> consists of the multivectors of U for which the point of K closest to the
  barycenter of their vertices lies in the i-th arc. Hypothesis (D) is checked with a linear Lyapunov function on
  every brick, first in the normalized mean direction of the vector field on the multivector and then in the
  direction which maximizes the minimum of v · f(y) / |f(y)| over the sample points.
