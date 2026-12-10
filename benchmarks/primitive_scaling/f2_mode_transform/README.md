# F2 mode-basis transformation

F2 is optimized separately from the validated F1 covariance implementation.
The current source changes are on `codex/f1-covariance` in LatticeDynamicsToolkit
and the harness is on the same branch in CrystalCumulants. The isolated remote
environment preserves the earlier F1-only source snapshot.

## Implementation

The original code constructs and contracts a full B^3 eigenvector product for
every branch triplet, with B=3N. The new implementation precomputes
`conj(e[i,b])/sqrt(omega[b])`, zeroing skipped-mode columns. For each q pair it
transforms the Fourier IFC3 tensor one index at a time using `mul!`:

1. Transform i3 into b3 with a matrix multiplication.
2. Transform i2 into b2 using one matrix multiplication per i1 slice.
3. Transform i1 into b1 with a matrix multiplication, reusing the Fourier buffer.

Input storage is `(i3,i2,i1)` and output is `(b3,b2,b1)`. The first multiplication
uses `transpose`, not `adjoint`, because eigenvectors are already conjugated.
The occupation factors, frequency denominators, broadening, q weights, skipped
mode criterion, and F/S/Cv signs are unchanged. No new dependency is required.

With I irreducible points, Q full points, K3 stored triplets and W workers:

- Old dominant time: O(I Q (K3 + B^6)).
- New time: O((I+Q)B^2 + I Q (K3 + B^4 + B^3)).
- Scratch: three B^3 complex arrays per worker, versus two B^3 arrays plus
  smaller buffers previously. The memory order remains O(W B^3).
- Additional shared scaled-eigenvector storage: O((I+Q)B^2).

## Type stability

`PlanckData` stores `Array{Float64}` without a concrete rank. Indexing such a
field can infer `Any`, boxing the occupation values and subsequent arithmetic
inside the branch-triplet loop. F2 now binds the six occupation/derivative
arrays as `Matrix{Float64}` once per call, matching the existing q-by-branch
layout. This does not alter the shared PlanckData type or F1 implementation.

The algorithm-only experiment is preserved under remote
`experiments/algorithm_only/`. It gave only a modest SW improvement and left
large allocation totals. The final timings include the matrix-type assertions.
Source snapshots and both experiments are retained so the effects can be
distinguished.

## Validation and timing

`test/reference/f2_branch_sum.jl` freezes the original F2 function from LDT
commit `38cbb7a8e088f7f6aef1397624a2bbd99f476157`.
The focused suite covers explicit complex tensor contractions for B=2/3/6/12,
one/two-atom synthetic thermodynamics, real/complex eigenvectors, unequal q
weights, classical/quantum formulas, skipped and all-skipped modes, threading,
and finite-difference temperature derivatives at fixed IFCs/phonons. The F1
suite is rerun as a regression check. This is not a full repository test run.

The timing scope is one LJ Ar primitive case and one SW Si primitive case,
three repetitions each, 40 physical workers, one BLAS thread and a full 15^3
grid. Real-input small-grid parity and saved full-grid F/S/Cv values are checked.
Preparation of scaled eigenvectors, all transforms, allocations, and fused S/Cv
are timed. Input setup, phonons, occupations, and compilation are excluded,
matching the archived baseline scope. No GaN or eight-atom F2 timings are run.

## Results

All 130 focused F2 checks and 126 F1 regression checks passed. The two real
inputs passed 24 small-grid parity assertions and all six full-grid timing
results matched the archived F/S/Cv values. Three accepted timings per case,
40 workers and 15^3 grid:

| Case | Baseline mean (s) | Final mean (s) | Speedup |
| --- | ---: | ---: | ---: |
| LJ Ar, 1 atom | 6.559235 | 3.621931 | 1.811x |
| SW Si, 2 atoms | 74.491816 | 4.687824 | 15.890x |

Cumulative allocation totals fell from 19.021 to 0.112 GB per LJ call and
153.890 to 0.117 GB per SW call. These are cumulative allocations, not peak
memory. GaN and eight-atom F2 performance have not been measured. The node was
idle before the final pass and idle again afterward.

## Reproduction

Remote root:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/f2_mode_transform`.

After staging source in `vendor/LatticeDynamicsToolkit.jl`, `setup.jl` selects
that source in an isolated Julia environment. `run_idle.py` requires at least
99% aggregate CPU idle and no GPU compute processes before running the tests
and timings. CPU affinity is 0-39; Julia threads=40 and BLAS/OMP threads=1.
The parent benchmark's `benchmark_common.jl` and IFC data are reused.

`final/summary.json` and per-case TOML files contain raw times, comparisons,
source hashes and idle evidence. `finalize.py` assembles this report after a
successful run. Cumulative allocated bytes are not peak resident memory.
