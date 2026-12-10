# F1 covariance contraction: first validation

Implementation branch: `codex/f1-covariance` in both CrystalCumulants.jl and
LatticeDynamicsToolkit.jl. The kernel change belongs to LatticeDynamicsToolkit;
CrystalCumulants contains the validation/benchmark harness. No new dependency
is required. F2 is unchanged.

## Algebra and scope

For each q point, construct three matrices: C, its first temperature derivative,
and its second derivative. In the implementation's transposed storage,

    C[i,j,q] = sum_b conj(e[i,b]) e[j,b] w_b / omega_b

where quantum w = 2n+1 and classical w = 2 kB T / omega. Skip precisely the
same modes as the old routine (`omega < lo_freqtol`). The flattened Fourier
tensor is last-index-fast: Phi[a,b,c,d] contracts with C[b,a,q1] C[d,c,q2].
Contract the second index pair first, then the first pair. Apply the product
rule to obtain derivatives, preserving the old 1/32 prefactor, negative
entropy sign, and -T multiplier for heat capacity.

With B=3N, I=IBZ points, Q=full-grid points and K4=stored quartet blocks:

- Old time: O(I Q (K4 + B^6)).
- New time: O((I+Q) B^3 + I Q (K4 + B^4)).
- Per-worker scratch: one B^4 complex buffer instead of two, plus small arrays.
- Additional shared covariance storage: 3(I+Q)B^2 complex numbers.

All covariance preparation and fused F/S/Cv work is included in the timed call.
Phonons and occupations are prepared outside it, as in the baseline.

## Validation

The old branch-sum function is frozen under LDT `test/reference/f1_branch_sum.jl`
from commit `38cbb7a8e088f7f6aef1397624a2bbd99f476157`.

Focused tests passed 126 assertions: synthetic one/two-atom inputs with real
and complex eigenvectors, nonsymmetric IFCs, unequal q weights, classical and
quantum formulas at 5/80/1000 K, skipped modes, all-skipped spectra, threaded
agreement, and finite-difference checks of S/Cv at fixed phonons/IFCs.

The two real inputs additionally passed 24 small-grid assertions against the
old routine, spanning classical/quantum cases at 8 K and the fixture temperature.
All six full-grid measurements matched saved F/S/Cv values with maximum
relative error below 1e-15. This is equivalence validation of the implementation,
not a new claim of physical convergence or a full repository test-suite run.

## Initial timings

gpu02, full 15x15x15 grid, 40 physical cores (affinity 0-39), 40 Julia threads,
one BLAS thread, three accepted repetitions per case. The runner recorded
100% CPU idle and no GPU compute processes before validation/timing. Compilation
is screened out. Baseline values are archived measurements on the same node.

| Case | Baseline mean (s) | Covariance mean (s) | Speedup |
| --- | ---: | ---: | ---: |
| LJ Ar, 1 atom | 3.743971 | 2.851176 | 1.313x |
| SW Si, 2 atoms | 7.541860 | 3.734529 | 2.019x |
| GaN, 4 atoms | 242.754610 | 20.983047 | 11.569x |

GaN was separately authorized after the initial LJ/SW comparison. Its baseline
has one saved measurement; the optimized result has three repetitions:
20.738451, 20.763273, and 21.447415 s. All have zero reported compilation time.
The 15^3 grid has 216 IBZ points. Full-grid F/S/Cv agree with the archived
baseline to 2.87e-15 maximum relative error; 12 additional small-grid parity
assertions passed. A fresh idle check recorded 100% idle CPU and no GPU compute
processes, and source hashes matched the previously validated implementation.

Cumulative allocations per call fell from 3.405 to 0.047 GB for LJ and 14.336
to 0.350 GB for SW. These are allocation totals, not peak resident memory.
For GaN they fell from 113.479 to 2.828 GB per call.
Small-cell timings include unchanged Fourier-transform work, so the asymptotic
improvement does not translate directly to a B^2 wall-time speedup.

The user initially narrowed the timing scope to LJ and SW. A following four-atom
measurement had begun and was stopped before saving a result. No eight-atom
production timing was run. The later GaN-only run is the third completed case.

## Files and reproduction

Remote root:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/f1_covariance`.
The original baseline vendor snapshot remains unchanged.

`final/summary.json` contains raw measurements, baseline comparisons, source
hashes and the idle check. Per-case TOML files and logs are retained separately.

After staging the modified LDT under `vendor/LatticeDynamicsToolkit.jl`, run
`setup.jl` with Julia to select that dependency in the isolated `julia` environment.
`run_idle.py` then checks node idleness, runs the focused tests, and runs only
the LJ primitive and SW primitive cases. It uses `../../benchmark_common.jl`
and the existing benchmark data. `finalize.py` collects the selected results.
The initial four-case driver is archived remotely as
`validate_benchmark_initial.jl`; the active driver defaults to two cases.
To reproduce only the subsequently authorized GaN comparison, run
`python run_idle.py --skip-unit-tests GaN_wurtzite`. Skipping unit tests requires
source hashes to match the previously saved validation report. The runner still
performs GaN-specific parity checks and three full-grid timings, and saves
`idle_check_GaN_wurtzite.json` separately from the initial idle evidence.
