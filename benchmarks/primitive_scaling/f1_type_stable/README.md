# F1 covariance preparation: type stability

This change binds the three `PlanckData` arrays as `Matrix{Float64}` inside
`_fourthorder_covariances`. The shared type stores rank-abstract arrays; without
the local assertions, indexed occupations/derivatives and the resulting weights
can infer as `Any`, allocating boxed scalar arithmetic in the covariance loops.

The reciprocal-space expression, q-grid, weights, Fourier transformation,
covariance contraction and F/S/Cv formulas are unchanged. No real-space
reformulation is used. `free_energy.jl` and the F2 helper are unchanged from the
validated F2 version. Changes remain on `codex/f1-covariance`.

## Validation and measurement

The isolated environment includes both current optimizations. The 126 focused
F1 checks and 130 F2 regression checks passed. GaN is checked against the frozen
original F1 routine on a 3^3 grid, for classical/quantum statistics at 8/300 K.
The full-grid F/S/Cv results are checked against the saved original baseline.

The benchmark runs GaN F1 only: full 15^3 grid, 216 IBZ points, 40 physical CPU
workers (affinity 0-39), one BLAS thread, and three accepted timings. Covariance
preparation, Fourier transforms, contraction, allocations and fused S/Cv are
included; phonon setup, occupation preparation and compilation are excluded.
The runner checks CPU/GPU idleness before work and saves the evidence.

The comparison uses three saved measurements of the previous covariance
implementation (mean 20.983047 s) and one saved original branch-sum measurement
(242.754610 s). No eight-atom benchmark is run.

## Results

GaN F1 mean wall time is 19.264672 s over three repetitions, versus 20.983047 s
for the previous covariance implementation: 1.089x faster, or 8.2% less time.
The total speedup against the original 242.754610 s branch-sum baseline is
12.601x. Cumulative allocations fell from 2.828401 to 0.435308 GB per call.

All 256 focused/regression checks and 12 GaN small-grid parity assertions
passed. Full-grid F/S/Cv agree with the original baseline to 2.87e-15 relative
error and match the saved covariance values exactly. Timings reported zero
compilation time. The node was idle before timing and again after completion.

## Files

Remote root:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/f1_type_stable`.

`setup.jl` selects the staged LDT source in the isolated Julia environment.
`run_idle.py` runs validation and the GaN-only benchmark; `finalize.py` compares
the results with the previous versions and verifies source hashes.
`final/summary.json` retains raw timings, allocation totals, numerical errors,
source hashes and the idle check. Allocation totals are not peak resident memory.
