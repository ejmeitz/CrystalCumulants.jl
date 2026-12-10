# Reviewed optimization results

The implementation is in LatticeDynamicsToolkit on `codex/f1-covariance`.
Its reviewed commit is `5790ef950b8420d4efa3cc0900bcff88576ebaf9`; kernel
hashes and benchmark defaults are recorded in `final_revision.json`.
CrystalCumulants on the same branch contains these scripts and results. F1
contracts precomputed covariances with the reciprocal-space IFC4 tensor. F2
uses successive mode transformations of the reciprocal-space IFC3 tensor.
The thermal expressions and fused F/S/Cv outputs are retained. No real-space
reformulation, new package dependency or worker-pinning behavior is introduced.

## Evidence

All timings below use a 15^3 full mesh, 40 workers and BLAS1. They include
kernel preparation, Fourier transforms, contractions and fused S/Cv evaluation;
input I/O, phonons, occupation preparation and compilation are excluded.
Repeated timings are deterministic repetitions, not simulation seeds.

| Measurement stage | Case | F1 mean | F2 mean | Records |
| --- | --- | ---: | ---: | --- |
| Initial covariance / final F2 transforms | LJ Ar, 1 atom | 2.851 s | 3.622 s | `f1_covariance/final/`, `f2_mode_transform/final/` |
| Initial covariance / final F2 transforms | SW Si, 2 atoms | 3.735 s | 4.688 s | Same directories |
| Occupation type stability | GaN, 4 atoms | 19.265 s | Not measured at this stage | `f1_type_stable/final/` |
| Both optimized kernels | SW Si, 8 atoms | 68.827 s | 32.877 s | `eight_atom_optimized/final/results.toml` |
| Final F1 eigenvector boxing cleanup | SW Si, 8 atoms | 70.831 s | Unchanged, not rerun | `f1_eigenvector_concrete/final/results.toml` |

These stages have different source hashes; this table is an audit trail, not a
single completed scaling campaign of the final revision. GaN has 216 IBZ points;
the listed cubic cases have 120. Conventional cells are timing representations,
not claimed true primitive cells. Full original eight-atom timings were never
completed: earlier multi-hour estimates are not measured speedup baselines.

The final F1 cleanup reduces covariance preparation from 1.538 to 0.080 s
(paired median of three calls), its allocation traffic from 3.189 GB to 96.7 MB,
and total F1 allocation traffic from 3.401 GB to 309 MB. Its overall runtime
change is unresolved within the observed variability. Allocation traffic is
not peak memory. The earlier eight-atom combined run reached about 2.35 GiB RSS.

## Correctness and timing qualifications

The focused suites compare against frozen original branch-sum routines, cover
complex eigenvectors and nonsymmetric IFCs, classical/quantum statistics,
skipped modes, threaded agreement and finite-difference S/Cv derivatives.
There are 126 F1 and 130 F2 assertions. The eight-atom 3^3 comparison against
the original kernels agrees within 4.4e-15 relative error. The final F1 cleanup
also preserves all six covariance arrays exactly and matches saved full-grid
F/S/Cv within rtol=2e-12, atol=1e-15. Final combined-source regression status
and hashes are recorded under `branch_validation/`.

F1 eight-atom unpinned timings have substantial variability. Every accepted
call in the variance diagnostic recorded zero compilation time; GC was only
milliseconds. A separate pinning diagnostic reduced sample SD to 0.194 s,
but does not establish a specific NUMA/cache mechanism. Per the user's choice,
pinning remains excluded. Preserve the observed spread in future unpinned
comparisons rather than claiming small speedups. This diagnostic is not an
additional scaling data point or a replacement for unpinned timings.

The partial baseline campaign plot predates these optimizations and is not
ready for the paper. Further datasets and a consistent final-revision sweep
can be added after the code revision is fixed.

Remote archive: `/home/emeitz/repos/cumulant-scaling-20261209` on gpu02.
