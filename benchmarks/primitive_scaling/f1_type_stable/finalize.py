"""Compare GaN F1 type stability with both saved reciprocal-space versions."""
from pathlib import Path
import hashlib,json,statistics,tomllib

root=Path(__file__).resolve().parent
source=root/'vendor/LatticeDynamicsToolkit.jl'
validation=tomllib.loads((root/'final/summary.toml').read_text())
assert validation['status']=='passed'
assert all(hashlib.sha256((source/'src/anharmonic'/f).read_bytes()).hexdigest()==h
           for f,h in validation['source_sha256'].items())
new=tomllib.loads((root/'final/GaN_wurtzite.toml').read_text())
previous=tomllib.loads((root.parent/'f1_covariance/final/GaN_wurtzite.toml').read_text())
assert len(new['records'])==3
assert all(r['max_relative_error']<2e-10 for r in new['records'])
assert all(r['compile_seconds']<=.001 or r['compile_seconds']<=.001*r['seconds'] for r in new['records'])
report=dict(status='passed',case=new,previous_covariance=previous,
    incremental_speedup=previous['mean_seconds']/new['mean_seconds'],
    mean_allocated_bytes=statistics.mean(r['allocated_bytes'] for r in new['records']),
    previous_mean_allocated_bytes=statistics.mean(r['allocated_bytes'] for r in previous['records']),
    maximum_relative_error=max(r['max_relative_error'] for r in new['records']),
    source_sha256=validation['source_sha256'],
    tests={'F1_focused':126,'F2_regression':130,'GaN_small_grid':12},
    idle_check=json.loads((root/'idle_check.json').read_text()),
    scope='F1 covariance preparation type stability only; same reciprocal-space equation, mesh, weights and Fourier contraction. F2 unchanged.',
    note='Three current and three previous covariance timings. Original branch-sum baseline has one saved GaN F1 timing. No eight-atom run.')
(root/'final/summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['incremental_speedup','mean_allocated_bytes','previous_mean_allocated_bytes','maximum_relative_error']}))
print(f"GaN F1: original={new['baseline_mean_seconds']:.6f}s; covariance={previous['mean_seconds']:.6f}s; type-stable={new['mean_seconds']:.6f}s; total speedup={new['speedup']:.3f}x")
