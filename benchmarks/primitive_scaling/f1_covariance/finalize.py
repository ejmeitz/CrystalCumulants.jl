"""Collect the requested, completed F1 comparisons."""
from pathlib import Path
import hashlib, json, statistics, tomllib

root=Path(__file__).resolve().parent
cases=[]
names=['LJ_Ar_primitive','SW_Si_primitive']
if (root/'final/GaN_wurtzite.toml').exists():
    names.append('GaN_wurtzite')
for name in names:
    data=tomllib.loads((root/'final'/f'{name}.toml').read_text())
    assert len(data['records'])==3
    assert all(r['max_relative_error']<2e-10 for r in data['records'])
    assert all(r['compile_seconds']<=.001 or r['compile_seconds']<=.001*r['seconds'] for r in data['records'])
    data['mean_allocated_bytes']=statistics.mean(r['allocated_bytes'] for r in data['records'])
    data['baseline_mean_allocated_bytes']=statistics.mean(r['allocated_bytes'] for r in data['baseline_records'])
    cases.append(data)
source=root/'vendor/LatticeDynamicsToolkit.jl'
report=dict(status='passed_selected_cases',cases=cases,
    scope='F1 only, including covariance preparation, Fourier transforms, allocations and fused S/Cv; excluding phonon setup and compilation',
    unit_tests={'branch_sum_checks':122,'temperature_derivative_checks':4},
    branch='codex/f1-covariance',baseline_ldt_commit='38cbb7a8e088f7f6aef1397624a2bbd99f476157',
    source_sha256={f:hashlib.sha256((source/f).read_bytes()).hexdigest() for f in
        ['src/anharmonic/free_energy.jl','src/anharmonic/f1_covariance.jl','test/f1_covariance.jl','test/reference/f1_branch_sum.jl']},
    idle_check=json.loads((root/'idle_check.json').read_text()),
    additional_idle_checks={p.stem:json.loads(p.read_text()) for p in root.glob('idle_check_*.json')},
    note='Initial timing scope was one LJ and one SW case; GaN was subsequently authorized separately. No eight-atom run. Baseline timings are archived measurements on the same node with the same grid and worker count. The GaN baseline has one saved F1 measurement; optimized cases each have three. F2 is unchanged.')
(root/'final/summary.json').write_text(json.dumps(report,indent=2)+'\n')
for d in cases:
    print(f"{d['case']}: {d['baseline_mean_seconds']:.6f} -> {d['mean_seconds']:.6f} s, {d['speedup']:.3f}x; allocated {d['baseline_mean_allocated_bytes']/1e9:.3f} -> {d['mean_allocated_bytes']/1e9:.3f} GB")
