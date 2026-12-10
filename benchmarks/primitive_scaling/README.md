# F1/F2 computational scaling

## Current accepted implementation

The optimized F1 covariance contraction and F2 successive mode transformations
are on `codex/f1-covariance` in LatticeDynamicsToolkit. This repository contains
the benchmark harness and compact results; see [RESULTS.md](RESULTS.md) for the
reviewed status and measurement limitations. No per-worker thread pinning or
pinning dependency is included in the accepted implementation. The one-off
pinning diagnostic is retained as results only, not a production protocol.

The current publication package is [candidates/publication/](candidates/publication/README.md):
eight primitive-cell datasets, self-contained plotting code, large-font figures
and empirical trend guides. Both conventional-cell cases are excluded; CsPbBr3
is deferred. The complete historical nine-case campaign remains archived under
`candidates/final/`. Future runs use the selected eight cases in
`candidates/run_selected.py`. Preparation details are in [candidates/README.md](candidates/README.md).

The campaign sections below describe the original baseline setup. That campaign
was stopped before completion; its partial plot is not a final optimized scaling
figure. Optimized eight-atom measurements are available separately under
`eight_atom_optimized/` and `f1_eigenvector_concrete/`.

The optimization subdirectories in this checkout are stored under
`optimizations/<name>/` on gpu02. Their scripts target that remote layout and
the archived environments/source snapshots there. Raw logs, process snapshots,
binary profiles, fitted IFC data and resolved Julia environments remain on
gpu02; compact TOML measurements and provenance are versioned here.

Remote folder: `/home/emeitz/repos/cumulant-scaling-20261209` on gpu02.

Plot raw wall time against atoms in the computational cell on log-log axes,
with color indicating the measured irreducible q-point count. The full grid
is fixed at 15 x 15 x 15. Do not normalize timings by q-point counts.
Distinguish true primitive cells from conventional-cell representations.

The initial cases are LJ argon primitive (1 atom), SW silicon primitive (2),
LJ argon conventional (4), wurtzite GaN (4), and SW silicon conventional (8).
Existing LJ neon inputs are available as an additional dataset. Graphene is
excluded. GaN polar corrections are excluded for this timing experiment.

## Layout

- `data/existing/`: symlinks to existing complete IFC datasets on this node.
- `data/external/GaN/raw/`: pinned tutorial configurations and forces.
- `data/external/GaN/reference/`: published IFC2/IFC3 for inspection; these are
  distinct from the planned nonpolar refit of the raw configurations.
- `data/generated/`: reserved for remapped conventional cells and GaN fits.
- `data/provenance.json`: source paths, tutorial revision, and SHA256 hashes.
- `vendor/`: snapshots of the local CrystalCumulants and LatticeDynamicsToolkit source.
- `julia/`: isolated Project/Manifest; shared Julia depot caches are reused.
- `preflight/`: structure/IFC parsing and symmetry checks.
- `runs/`, `logs/`: run outputs and logs.
- `final/`: reserved for final measured results, separate from run outputs.

## Setup and checks

Run `python3 stage_data.py`, then
`JULIA_NUM_THREADS=4 JULIA_NUM_PRECOMPILE_TASKS=4 julia --project=julia bootstrap.jl`.
Run `julia --project=julia check_staged.jl` to verify input parsing and IBZ counts.
`plan.json` records the planned cases and their preparation status.

No timing results are implied by staging. Conventional-cell IFCs must preserve
distinct periodic images when remapping. The GaN IFC4 fit is now available in
`data/generated/GaN_nonpolar/` and passed the spectrum checks below. Before timing,
check that mode skips do not remove substantial work. Warm the kernels and fix
thread counts. Current F1/F2 routines jointly compute F, S, and Cv; label the
timing scope accordingly. Exclude fitting, file loading, and compilation.

## GaN fourth-order fit

`fit_gan.jl` fits IFC2/3/4 with TDEP's successive-order solver from the tutorial's
108-atom, 300 K trajectory.
It uses eight MPI ranks, stride 10 (439 frames), no polar correction, and requested
cutoffs `rc2=100` (TDEP's maximum supported supercell range), `rc3=4.0 A`, and
`rc4=3.4 A`. The fourth-order cutoff includes neighbor shells through 3.266 A,
with a gap before the next shell near 3.770 A. It includes nearest-neighbor
tetrahedral bond geometry while limiting the number of fourth-order parameters.
These are timing-input choices, not demonstrated thermodynamic convergence.

Run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
julia --project=julia fit_gan.jl`. The driver records elapsed time and status in
`runs/GaN_nonpolar_rc2max_rc3_4.0_rc4_3.4_s10/fit.toml`.
After it succeeds, `JULIA_NUM_THREADS=4 julia --project=julia validate_gan_fit.jl`
checks finite IFC2/3/4 blocks and the full 15^3 harmonic spectrum. Only a fit
with no skipped non-Gamma modes and exactly three skipped translation modes
is promoted to `data/generated/GaN_nonpolar/`.

The completed fit used 439 frames and took 464.07 seconds on eight MPI ranks.
The actual outermost interaction distances are 5.240, 3.774, and 3.266 A for
IFC2/3/4. It contains 200 pair, 1444 triplet, and 3936 quartet blocks. The full
15^3 grid has no negative modes, no skipped non-Gamma modes, and exactly three
skipped Gamma translations. Minimum non-Gamma frequency is 0.515 THz. These
checks support its use as a timing input, not claims of converged GaN free energy.

## Runtime campaign

`prepare_benchmark_cases.jl` validates all five inputs on the full 15^3 grid.
Conventional IFC2/3/4 are remapped interaction by interaction, retaining periodic
images and checking folded harmonic spectra against the primitive cell. The
Spglib IBZ is retained, with full-grid ordering explicitly matched to the
kernel momentum-index convention. Input-cell volume is used for broadening.
The production F1/F2 kernel source is unchanged.

`run_benchmarks.py` launches the active cases sequentially on CPU affinity 0-39
(40 physical cores), with 40 Julia threads and one BLAS thread. Each process
warms both mode-specialized kernels on a small 3^3 grid, then records three
full 15^3 F1 timings and three F2 timings. These are deterministic repeated
measurements, not independent statistical simulation seeds. Buffer allocations,
Fourier transforms, and fused S/Cv evaluation remain inside the measured calls.
Input preparation, phonons, Planck factors, and compilation are excluded.

Every finished kernel call is saved atomically to
`runs/benchmark/<case>/results.toml`. `runs/benchmark_status.json` tracks the
campaign. Run `plot_benchmarks.py` to refresh the collected raw times and the
adjacent F1/F2 log-log panels, colored by N_IBZ. No timing normalization is
applied. Error bars are sample standard deviations over three repetitions.
Partial figures are explicitly named and labeled as in progress; final
PNG/PDF/SVG outputs are `final/f1_f2_scaling.*` when all active timings are complete.

On 2026-12-09 the user held the eight-atom SW conventional-cell production
benchmark because its estimated cost was not justified. `held_cases.json`
excludes it from both the queue and the plot's completion criterion, leaving
four active cases and 24 timings. Existing eight-atom preparation and pilot
results are retained, but pilot estimates are not plotted as measurements.
The four-atom LJ job was preserved during the controller replacement; GaN
continues afterward with the same 40-worker configuration.
