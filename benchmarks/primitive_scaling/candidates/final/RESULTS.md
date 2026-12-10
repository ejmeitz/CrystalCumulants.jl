# F1/F2 computational-cost benchmark

Nine IFC sets; quantum F1/F2 kernels; full 15 x 15 x 15 grid; 40 physical CPU workers; one BLAS thread. Times are raw wall seconds (mean +/- sample SD of three warmed repetitions).

| Dataset | Cell atoms | Primitive atoms | N_IBZ | F1 (s) | F2 (s) |
|---|---:|---:|---:|---:|---:|
| LJ_Ar_primitive | 1 | 1 | 120 | 2.880 +/- 0.059 | 3.600 +/- 0.038 |
| LJ_Ne_primitive | 1 | 1 | 120 | 0.920 +/- 0.021 | 1.837 +/- 0.010 |
| beta_Zr | 1 | 1 | 120 | 1.488 +/- 0.047 | 1.204 +/- 0.006 |
| SW_Si_primitive | 2 | 2 | 120 | 3.567 +/- 0.024 | 4.668 +/- 0.032 |
| MgO | 2 | 2 | 120 | 5.458 +/- 0.086 | 4.420 +/- 0.009 |
| LJ_Ar_conventional | 4 | 1 | 120 | 12.733 +/- 0.046 | 17.552 +/- 0.040 |
| GaN_wurtzite | 4 | 4 | 216 | 19.145 +/- 0.051 | 15.577 +/- 0.015 |
| LiCoO2 | 4 | 4 | 344 | 34.305 +/- 0.291 | 23.180 +/- 0.045 |
| SnSe | 8 | 8 | 512 | 311.718 +/- 62.769 | 155.914 +/- 0.192 |

## Observed timing variation

- SnSe F1: 240.83, 360.25, 334.07 s; sample SD is 20.1% of the mean. Maximum reported compilation 0.000000 s and GC 0.122 s. All repetitions are retained; the source of the remaining variation is not established by this benchmark.

## Interpretation and validation

- The four-atom LJ cell is conventional; every other plotted cell is primitive. Conventional eight-atom silicon and CsPbBr3 are excluded.
- All cases pass classical and quantum F/S/Cv comparison against the original reference kernels on a 3^3 grid, plus a 15^3 harmonic-spectrum check: no negative modes and only three acoustic modes skipped.
- Each full-grid kernel is warmed before three timed calls. Accepted calls contain at most 1 ms reported compilation. The result files retain warmups, any rejected calls, all timed calls, allocations, and source/input hashes.
- The kernels also return S and Cv. Timings include internal covariance/eigenvector preparation, Fourier transforms and allocations; file loading, phonon construction and occupation precomputation are excluded.
- Error bars are run-to-run timing SD, not stochastic free-energy uncertainty or confidence intervals. No times are divided by atom count, workers or N_IBZ.
- These material-specific inputs vary in symmetry, cutoff and stored interaction count as well as atom count. The plot characterizes practical cost; it is not a controlled determination of a universal atom-count exponent.
- New beta-Zr and MgO fits are accepted for timing, not as physically cutoff-converged models. beta-Zr retains a large force-fit residual; see evidence and the preparation README.
- VmHWM records the entire process, including reference validation. It should not be presented as isolated production-kernel memory.

See F1_scaling.*, F2_scaling.* and F1_F2_scaling.* for figures; timing_summary.json for compact data; individual TOML files for full records.
