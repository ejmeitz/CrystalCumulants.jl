from pathlib import Path
import json,statistics,tomllib
root=Path(__file__).resolve().parent
data=tomllib.loads((root/'final/results.toml').read_text())
assert data['status']=='complete'
baseline=tomllib.loads((root.parent/'eight_atom_optimized/final/results.toml').read_text())
old=next(r for r in baseline['summary'] if r['kernel']=='F1')
prep={label:dict(median_seconds=statistics.median(r['seconds'] for r in data['preparation'] if r['method']==label),
    mean_allocated_bytes=statistics.mean(r['allocated_bytes'] for r in data['preparation'] if r['method']==label))
    for label in ('boxed','concrete')}
summary=dict(current=data['summary'],previous=old,preparation=prep,
    validation='126 existing F1 assertions; six exact covariance-array comparisons; three full-grid output comparisons passed',
    required_covariance_bytes=3*16*24**2*(120+3375),fourier_worker_buffer_bytes=40*16*24**4,
    caveat='Full-kernel comparison uses prior-session timings with substantial variation; it is not a paired speedup experiment.',
    source_sha256=data['source_sha256'])
(root/'final/summary.json').write_text(json.dumps(summary,indent=2)+'\n')
new=data['summary']
report=f'''# F1 eigenvector allocation cleanup

Removed repeated boxed ComplexF64 values in the F1 covariance loop by exposing
the concrete SMatrix storage-length parameter through a local typed accessor.
The covariance arrays and Fourier worker buffers were already allocated once
per call. No equation, contraction order, or F2 code was changed.

Branch: `codex/f1-covariance`. Production change:
`LatticeDynamicsToolkit.jl/src/anharmonic/f1_covariance.jl`.

## Measurements

Eight-atom conventional SW silicon, 24 modes, 15^3 full mesh, 120 IBZ points,
40 physical workers, BLAS/OMP1, gpu02 idle check passed. Three repetitions.

| Measurement | Before | After |
| --- | ---: | ---: |
| Covariance preparation, median | {prep['boxed']['median_seconds']:.4f} s | {prep['concrete']['median_seconds']:.4f} s |
| Covariance preparation allocations | {prep['boxed']['mean_allocated_bytes']/1e6:.2f} MB | {prep['concrete']['mean_allocated_bytes']/1e6:.2f} MB |
| Full F1 allocations, mean | {old['mean_allocated_bytes']/1e6:.2f} MB | {new['mean_allocated_bytes']/1e6:.2f} MB |
| Full F1 wall time, mean ± sample SD | {old['mean_seconds']:.2f} ± {old['std_seconds']:.2f} s | {new['mean_seconds']:.2f} ± {new['std_seconds']:.2f} s |

Preparation measurements alternate old/new order and are warmed in the same
process. Full-kernel comparison uses the previous session's baseline; its
large timing spread prevents assigning the observed runtime difference solely
to this small cleanup. Compilation-contaminated calls were discarded.
Allocated bytes are cumulative allocation traffic, not peak memory.

Required covariance output storage is 96,629,760 bytes. The 40 Fourier worker
buffers require 212,336,640 bytes. These explain almost all remaining full-call
allocations; the fix removes per-element allocation churn rather than removing
necessary working arrays. Workspace reuse across calls could avoid reallocating
these arrays, but is a separate optimization with no speedup measured here.

## Validation and reproducibility

All 126 existing F1 reference/derivative assertions passed. All six covariance
arrays match the old routine exactly. Full-grid F/S/Cv agrees with the saved
eight-atom benchmark at rtol=2e-12, atol=1e-15 in every accepted repetition.
The allocation guard verifies covariance output allocations stay within 2 MB
of required array storage. F2 was not modified or benchmarked.

The remote experiment includes the patched covariance file into the existing
validated environment without overwriting that environment's source. Source
hashes, idle evidence, logs, and raw timing records are retained. Run
`launch.py` on an idle node, then `finalize.py` after completion.

Remote: `/home/emeitz/repos/cumulant-scaling-20261209/optimizations/f1_eigenvector_concrete`.
'''
(root/'README.md').write_text(report)
print(json.dumps(summary,indent=2))
