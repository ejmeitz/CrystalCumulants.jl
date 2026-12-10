# F1 timing variance diagnostic

Historical diagnostic only. The user chose to keep per-worker pinning out of
the accepted implementation and future default benchmark setup. The original
recommendation below is superseded by that choice; the measurements are retained.

Eight-atom SW silicon; 24 branches; 15^3 full mesh; 120 IBZ points; 40 physical
workers on gpu02; BLAS/OMP1. Uses the validated concrete-eigenvector F1 patch.
No production kernel or global machine settings were changed for this test.

An entire initial full-kernel warm-up was discarded. Every accepted call must
report exactly zero compilation time in Julia's `@timed` counter. Results
match the previous full-grid F/S/Cv values at rtol=2e-12, atol=1e-15.

The unpinned configuration permits each worker to run on CPUs 0–39. The pinned
configuration binds each worker to a distinct core in that same set and checks
the resulting affinity mask. Both span the two CPU sockets. Run order after
warm-up was unpinned, pinned, pinned, unpinned, unpinned, pinned.

| Mode | Wall seconds | Compilation seconds | GC seconds | Worker migrations | Average busy cores | Sampled GHz |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| unpinned | 57.181 | 0.000000 | 0.0053 | 16 | 38.58 | 2.454 |
| pinned | 71.584 | 0.000000 | 0.0048 | 0 | 36.87 | 2.577 |
| pinned | 71.379 | 0.000000 | 0.0038 | 0 | 36.79 | 2.587 |
| unpinned | 76.245 | 0.000000 | 0.0051 | 32 | 36.61 | 2.617 |
| unpinned | 76.121 | 0.000000 | 0.0047 | 27 | 36.66 | 2.619 |
| pinned | 71.197 | 0.000000 | 0.0041 | 0 | 36.68 | 2.591 |

- unpinned: 69.849 ± 10.971 s (mean ± sample SD, three calls).
- pinned: 71.387 ± 0.194 s (mean ± sample SD, three calls).

The completed comparison shows much less variation with per-worker affinity
in this session: pinned 71.584, 71.379, 71.197 s versus unpinned 57.181, 76.245,
76.121 s. Compilation is zero throughout, GC is only 4–5 ms, and aggregate
accounting shows negligible CPU work outside the benchmark. The slower calls
do not have lower sampled CPU frequency. Worker placement/scheduling and its
memory effects are therefore plausible contributors, but the exact mechanism
is not isolated. The first unpinned call is also the fastest; allocation/history
effects remain a possible confound. Future before/after comparisons should use
the same explicit per-worker affinity and warm-up protocol.

## Interpretation limits

This directly checks whether thread pinning improves reproducibility in this
session. It does not isolate cache effects, NUMA locality, task assignment,
power limits, or hardware memory bandwidth from one another. Pinning keeps OS
workers on fixed cores; Julia tasks can still be scheduled among those workers.
Whole-process NUMA page counts do not establish the locality of individual
worker buffers. Do not treat a pinning result alone as proof of a NUMA cause.

Read-only telemetry was sampled once per second, excluding boundary seconds
in the summaries. Frequencies are sampled scaling_cur_freq values, not hardware
cycle-counter measurements. Aggregate node CPU time minus process CPU time
includes the monitor and OS work; it is an approximate check for competing load.
Recorded compilation counters exclude kernel JIT from accepted results, but
the diagnostic is not a guarantee about every possible library-internal event.

Raw results, explicit warm-up exclusions, affinity mappings, idle evidence,
logs and telemetry are archived beside the scripts. The source environment was
not overwritten. Remote folder:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/f1_variance`.
