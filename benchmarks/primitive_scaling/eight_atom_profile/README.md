# Eight-atom F1/F2 profiling

Profiled the validated reciprocal-space kernels on gpu02: eight-atom SW silicon,
24 branches, 15^3 full grid, 120 IBZ points, 40 Julia workers and one BLAS thread.
The node passed an idle check before each profiling session. Kernel source
hashes match the validated benchmark. No production code was changed.

## Findings

General setup is already inexpensive. The larger remaining opportunities are
inside the Fourier accumulation (F1) and thermal branch weighting (F2), rather
than input/setup code or the new mode contractions alone.

| Kernel | Category | Share of non-idle CPU samples |
| --- | --- | ---: |
| F1 | IFC4 Fourier transform/accumulation | 70.75% |
| F1 | Covariance contraction | 25.80% |
| F1 | Covariance preparation | 2.91% |
| F2 | Thermal factors and broadened denominators | 73.50% |
| F2 | Successive mode transformations | 19.80% |
| F2 | IFC3 Fourier transform | 3.48% |

These are classified active sampled-stack shares, including runtime costs
within each category, not exact wall-time fractions. Idle/scheduler stacks are
excluded from this denominator. Raw profile text and captured data are retained.
F2's flat profile prominently samples complex reciprocal/division operations.
F1's Fourier profile prominently samples indexed tensor accumulation and
arithmetic; the profile does not establish that all indexed-access cost is
removable bounds-check overhead.

## Warmed preparation measurements

Three repetitions per phase, reporting median wall time. These are separate
phase measurements, so they should not be summed into a precise decomposition
of a particular full-kernel run.

| Phase | Median time | Cumulative allocated bytes |
| --- | ---: | ---: |
| Phonon preparation | 0.491 s | 801.7 MB |
| Occupations and derivatives | 0.00176 s | 2.05 MB |
| F1 covariance preparation | 1.563 s | 3.189 GB |
| F2 scaled eigenvectors | 0.0154 s | 96.7 MB |

The mesh adapter took 0.402 s, but includes benchmark-only momentum checks;
that is not a clean production mesh-generation measurement. Initial input I/O,
IFC remapping and folding validation were measured cold and include compilation.
Neither should be treated as an established production bottleneck.

## Remaining eigenvector boxing

All 9,154 sampled F1 allocation events were `ComplexF64` allocations at
`f1_covariance.jl:35`, the two eigenvector element reads in the covariance loop.
The declared `PhononDispersionPoint{24}.egv` field type is
`SMatrix{24,24,ComplexF64}`, which is not concrete because its storage-length
parameter is unspecified. The actual value has type
`SMatrix{24,24,ComplexF64,576}`.

An isolated diagnostic reading 57,600 entries allocated 1,848,208 bytes through
the declared field, versus zero after a local assertion to the actual concrete
static-matrix type. Results were identical. The diagnostic does not modify the
kernel and is not an end-to-end speedup measurement.

This is a worthwhile small allocation cleanup: a specialized/concretely typed
eigenvector access path or worker-local concrete buffer could avoid repeated
boxing. However, covariance preparation is only about 1.56 s against the
unprofiled F1 mean of 68.83 s. Its direct runtime opportunity is therefore of
order a few percent, not another order-of-magnitude improvement. Downstream
GC effects would need a full-kernel comparison.

F2 allocation samples also show boxed eigenvector entries, plus matrix wrapper
allocations in mode transforms and small tuple/box allocations in q3 lookup.
F2 eigenvector preparation takes only 15 ms, so those are lower priorities.

## Suggested order

1. Remove eigenvector boxing as a local type-stability cleanup, with the usual
   numerical validation and full-kernel timing.
2. For larger runtime gains, profile/test F1 Fourier accumulation changes such
   as precomputed mass-weighted coefficients and flat index maps, or safely
   eliminating redundant bounds checks after validating indices. These retain
   the reciprocal-space expression. Speedup is not established yet.
3. For F2, inspect broadened denominator evaluation and thermal weighting;
   check whether repeated factors are already eliminated by the compiler
   before claiming a benefit from explicit reuse. This remains inside the
   branch loop. Preserve broadening, derivatives and numerical edge behavior.

No real-space reformulation is proposed or used. General setup optimization,
phase caching alone, and cosmetic allocation cleanup outside these hotspots
are unlikely to provide large gains on this case.

## Artifacts and limitations

Remote directory:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/eight_atom_profile`.
`final/summary.json` combines preparation timings, classified CPU samples,
allocation samples, the eigenvector diagnostic and idle evidence. Flat/tree
CPU reports and allocation summaries are saved beside it. Raw `.jls` captures
are retained on gpu02 for later analysis.

CPU sampling interval was 10 ms with a 2,000,000-address buffer per thread;
buffers did not fill. Allocation sampling probability was 0.0001 per event.
Large arrays are rare and can be missed, so sampled byte totals must not be
treated as accurate total allocated bytes; use measured allocation counters.

The first F1 text export rejected stripped metadata. The already serialized
raw F1 stacks were recovered and re-exported with synthetic thread metadata.
Aggregate stack counts are preserved, but no per-thread utilization claim or
exact profiled F1 runtime is made. F2 retains its original metadata. Profiling
overhead means these calls do not replace the earlier unprofiled timings.
