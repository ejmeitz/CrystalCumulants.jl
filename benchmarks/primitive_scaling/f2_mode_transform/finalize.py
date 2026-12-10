"""Collect the validated F2 comparisons without running additional cases."""
from pathlib import Path
import hashlib, json, statistics, tomllib

root=Path(__file__).resolve().parent
cases=[]
for name in ('LJ_Ar_primitive','SW_Si_primitive'):
    data=tomllib.loads((root/'final'/f'{name}.toml').read_text())
    assert len(data['records'])==3
    assert all(r['max_relative_error']<2e-10 for r in data['records'])
    assert all(r['compile_seconds']<=.001 or r['compile_seconds']<=.001*r['seconds'] for r in data['records'])
    data['mean_allocated_bytes']=statistics.mean(r['allocated_bytes'] for r in data['records'])
    data['baseline_mean_allocated_bytes']=statistics.mean(r['allocated_bytes'] for r in data['baseline_records'])
    cases.append(data)
source=root/'vendor/LatticeDynamicsToolkit.jl'
validation=tomllib.loads((root/'final/summary.toml').read_text())
assert validation['status']=='passed'
assert all(hashlib.sha256((source/'src/anharmonic'/f).read_bytes()).hexdigest()==h
           for f,h in validation['source_sha256'].items()), 'Results do not match current source'
report=dict(status='passed',cases=cases,
    scope='F2 only, including scaled eigenvector preparation, mode transformations, Fourier transforms, allocations and fused S/Cv; excluding phonon setup and compilation',
    tests={'F1_regression':126,'F2_direct_transform':4,'F2_branch_sum':122,'F2_temperature_derivatives':4},
    baseline_ldt_commit='38cbb7a8e088f7f6aef1397624a2bbd99f476157',
    source_sha256={f:hashlib.sha256((source/f).read_bytes()).hexdigest() for f in
        ['src/anharmonic/free_energy.jl','src/anharmonic/f1_covariance.jl','src/anharmonic/f2_mode_transform.jl','test/f2_mode_transform.jl','test/reference/f2_branch_sum.jl']},
    idle_check=json.loads((root/'idle_check.json').read_text()),
    note='One LJ and one SW case only. Each baseline and optimized case has three saved repetitions on the same node/grid/worker configuration. F1 implementation remains unchanged; its regression tests were rerun. No GaN or eight-atom F2 timing.')
(root/'final/summary.json').write_text(json.dumps(report,indent=2)+'\n')
for d in cases:
    print(f"{d['case']}: {d['baseline_mean_seconds']:.6f} -> {d['mean_seconds']:.6f} s, {d['speedup']:.3f}x; allocated {d['baseline_mean_allocated_bytes']/1e9:.3f} -> {d['mean_allocated_bytes']/1e9:.3f} GB")
