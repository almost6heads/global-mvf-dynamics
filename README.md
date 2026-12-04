# Global dynamics via multivector fields on Lefschetz complexes: Code and data

This repository contains everything needed to reproduce the computations of Section 2 ("Illustration of the main
results") of the paper

> Justin Thorpe and Thomas Wanner,
> *Global dynamics via multivector fields on Lefschetz complexes*,
> submitted for publication, 2026.

The paper shows that a flow on a compact region of phase space induces a canonical finest multivector field on an
arbitrary cellular decomposition of the region, that the Morse sets of this combinatorial dynamics give rise to
isolating blocks of the flow with the same Conley index, and that a finest *strongly accumulating* multivector field
leads to a criterion for the existence of periodic orbits (Theorem 5.10 of the paper). Section 2 illustrates these
results with three examples, one in each folder of this repository:

| folder | section of the paper | example |
|---|---|---|
| [`ch3d/`](ch3d/) | 2.1 | A Galerkin approximation of the Cahn–Hilliard equation: Fifteen equilibria, each isolated in its own Morse set with the correct Conley index |
| [`vdp2d/`](vdp2d/) | 2.2 | Strongly rotating foci and the van der Pol oscillator: Barriers in the triangulation separate the unstable focus from the limit cycle, and the hypotheses of the periodic-orbit theorem are verified |
| [`knot3d/`](knot3d/) | 2.3 | A knotted periodic orbit in three dimensions: A flow whose attracting periodic orbit is a trefoil knot, and a variant with strongly hyperbolic equilibria |

<p align="center">
  <img src="images/overview.png" width="900"
       alt="Three panels: Morse sets of the Cahn-Hilliard Galerkin system in a box, the Morse set of the van der Pol limit cycle colored by four subcollections, and the Morse set of the trefoil periodic orbit colored by six subcollections">
  <br>
  <em>Left: The 15 Morse sets of the Cahn–Hilliard example, colored by index (Figure 1(a) of the paper). Middle: The
  Morse set of the van der Pol limit cycle, colored by the subcollections used in the periodic-orbit theorem
  (Figure 2(b)). Right: The Morse set of the trefoil periodic orbit, a knotted solid torus (Figure 4(a)).</em>
</p>

All combinatorial computations use the Julia package
[ConleyDynamics.jl](https://github.com/almost6heads/ConleyDynamics.jl), version 0.9.0. The meshes are generated with
TetGen (in three dimensions) and DelaunayTriangulation.jl (in two dimensions), and the figures are made with Makie.

Section, figure, theorem, and remark numbers in this repository refer to the submitted version of the paper of
December 2026.

## Installation

1. **Install Julia.** The results were computed with Julia 1.13.4, and other versions are untested. The easiest way
   to install Julia is the version manager `juliaup`, see <https://julialang.org/downloads/>. On macOS and Linux, for
   example, install `juliaup` with

       curl -fsSL https://install.julialang.org | sh

   and then add the exact version and make it the default with

       juliaup add 1.13.4
       juliaup default 1.13.4

2. **Get the code.** Download or clone this repository, and open a terminal in its top folder. All commands below
   are run from there. The repository is about 80 MB, most of which are the data files of the computed runs.

3. **Install the packages.** The packages and their exact versions are fixed in `Project.toml` and `Manifest.toml`,
   which are shared by all three examples. Install them once with

       julia --project=. -e 'using Pkg; Pkg.instantiate()'

   This downloads about 450 MB of packages and precompiles them, which takes about 4 minutes the first time and
   needs about 1.1 GB of disk space in the Julia depot (usually `~/.julia`).

The interactive scripts (`ch3d/ch3d_interactive.jl` and `knot3d/knot3d_interactive.jl`) use GLMakie and therefore
need a computer with a display and OpenGL. All other scripts, including the figure scripts, use CairoMakie and also
run on a server without a display.

## Running

Every example has a script `*_simulations.jl`, which performs all computations and writes text reports and data
files to the `results` folder of the example, and a script `*_figures.jl`, which creates the figures of the paper
from the saved data files. All reports and figures are part of the repository, so a new run can be compared with
them. The option `-t 4` runs Julia with four threads, and `--project=.` makes Julia use the package versions of this
repository. The run times below were measured on a laptop (Apple M2 Max, 64 GB).

The Cahn–Hilliard example (Section 2.1), about 1 minute with 4 threads and 2.2 GB of memory:

    julia --project=. -t 4 ch3d/ch3d_simulations.jl

Its figure (Figure 1), about 20 seconds:

    julia --project=. ch3d/ch3d_figures.jl

The van der Pol example (Section 2.2), about 20 minutes with 4 threads and 4.2 GB of memory:

    julia --project=. -t 4 vdp2d/vdp2d_simulations.jl

Its figures (Figures 2 and 3), about 20 seconds:

    julia --project=. vdp2d/vdp2d_figures.jl

The knot example (Section 2.3), about 30 minutes with 8 threads:

    julia --project=. -t 8 knot3d/knot3d_simulations.jl

Its figures (Figures 4 and 5), about 4 minutes:

    julia --project=. -t 8 knot3d/knot3d_figures.jl

Optional: The comparison computations of the knot example (other meshes, other samplings, and the accumulating
multivector field), which are mentioned in Section 2.3, about 50 minutes with 8 threads:

    julia --project=. -t 8 knot3d/knot3d_simulations.jl comparison

Optional: An interactive view of Figure 1(a) or 1(b), which can be rotated and zoomed with the mouse:

    julia --project=. ch3d/ch3d_interactive.jl a

Optional: An interactive view of Figure 4(a) (`trefoil`) or 5(a) (`variant`), about 1 minute to prepare:

    julia --project=. -t 8 knot3d/knot3d_interactive.jl trefoil

Single tasks of the simulation scripts can be given as arguments, for example
`julia --project=. -t 4 ch3d/ch3d_simulations.jl pole`. The tasks, their output files, and the statements of the
paper they produce are listed in the README of each example.

## Where the results of the paper come from

| paper | folder | script | output |
|---|---|---|---|
| Section 2.1, equilibria and attracting box of system (2) | `ch3d` | `ch3d_simulations.jl` | `results/equilibria.txt`, `results/scan.txt` |
| Section 2.1, Morse decompositions on three meshes | `ch3d` | `ch3d_simulations.jl` | `results/run_*.txt` |
| Figure 1 | `ch3d` | `ch3d_figures.jl` | `results/ch3d_lambda36_{a,b}.{pdf,png}` |
| Section 2.2, the limit cycle of system (3) and the rotated vector fields | `vdp2d` | `vdp2d_simulations.jl` | `results/orbit.txt` |
| Section 2.2, Morse decompositions and the hypotheses of Theorem 5.10 | `vdp2d` | `vdp2d_simulations.jl` | `results/*_strong.txt`, `results/final_strong_nt.txt` |
| Figures 2 and 3 | `vdp2d` | `vdp2d_figures.jl` | `results/vdp_{a1,a2,b1,b2}.{pdf,png}` |
| Section 2.3, the trefoil and the variant: Equilibria, Morse decompositions, the hypotheses of Theorem 5.10, the connection matrix | `knot3d` | `knot3d_simulations.jl` | `results/`, `results/paper/`, `results/torus21_b-0.6_R0.8_L1.0/` |
| Section 2.3, comparisons with other meshes, samplings, and the accumulating multivector field | `knot3d` | `knot3d_simulations.jl comparison` | `results/comparison/` |
| Figures 4 and 5 | `knot3d` | `knot3d_figures.jl` | `results/paper/{knot,knotvar}_{a,b}.{pdf,png}` |

The README of each example lists every statement of its section, together with the task and the line of the report
from which it is taken.

## Files

| file or folder | content |
|---|---|
| `Project.toml`, `Manifest.toml` | the Julia environment of all three examples, with the exact versions of all packages |
| `ch3d/` | the Cahn–Hilliard example, see [`ch3d/README.md`](ch3d/README.md) |
| `vdp2d/` | the van der Pol example, see [`vdp2d/README.md`](vdp2d/README.md) |
| `knot3d/` | the knot example, see [`knot3d/README.md`](knot3d/README.md) |
| `images/overview.png` | the image above, made from three of the PNG files in the `results` folders |

## Data files

The computed runs which are needed by the figure scripts and the analysis scripts are stored in the `results` folders
as JLD2 files (`.jld2`). JLD2 is a subset of HDF5, so these files can also be read with other HDF5 tools, for example
with `h5py` in Python. They contain only plain arrays and numbers, i.e., meshes (vertex coordinates and triangles or
tetrahedra), the multivector and the Morse set of every triangle or tetrahedron, Conley indices, equilibria, and the
parameters of the run. They do not depend on the versions of Julia, ConleyDynamics, or TetGen.

| example | files | size |
|---|---|---|
| `ch3d` | `results/run_*.jld2` (3 runs) | 0.2 to 2.1 MB |
| `vdp2d` | `results/{control,nodams,final}_strong.jld2` | 0.2 to 4.7 MB |
| `knot3d` | `results/stage1_..._np6_strong{,_merged}.jld2`, and the same for the variant in `results/torus21_b-0.6_R0.8_L1.0/` | 7.8 to 18.7 MB |

The knot files do not contain the multivector fields, which have millions of cells. Instead, the analysis scripts
recompute them from the stored mesh with ConleyDynamics and check that they agree with the stored multivectors, Morse
sets, and Conley indices, see [`knot3d/README.md`](knot3d/README.md). Every analysis of the knot example is
therefore also a reproducibility check. In addition, `vdp2d/results/export_final_strong/` contains the final
triangulation of the van der Pol example as plain text files, for use with other implementations of multivector
fields.

## Notes

* The multivector fields are computed from the vector field at finitely many sample points on every cell (Remark 4.12
  of the paper), so the computations are not rigorous. A rigorous version would verify the sign conditions with
  interval arithmetic.
* TetGen and the triangulation of the van der Pol example (with a seeded random number generator) are deterministic,
  so a new run reproduces the meshes, and therefore all numbers, exactly. Only the timings in the reports differ.
* The mesh generator TetGen is used through the Julia package TetGen.jl. TetGen itself is distributed under its own
  license (AGPL), which is not affected by the license of this repository.

## How to cite

If you use this code or data, please cite the paper:

    @article{thorpe:wanner:p25a,
       author = {Justin Thorpe and Thomas Wanner},
       title = {Global dynamics via multivector fields on {L}efschetz complexes},
       journal = {Submitted for publication},
       year = 2026
       }

The combinatorial computations use the Julia package ConleyDynamics.jl, which can be cited as

    @article{wanner:25a,
       author = {Thomas Wanner},
       title = {Conley{D}ynamics.jl: {A} {J}ulia package for multivector dynamics on {L}efschetz complexes},
       journal = {Journal of Open Source Software},
       volume = {10},
       number = {111},
       pages = {8085},
       year = 2025,
       doi = {10.21105/joss.08085}
       }

## License

The code and data in this repository are released under the MIT License, see [`LICENSE`](LICENSE).
