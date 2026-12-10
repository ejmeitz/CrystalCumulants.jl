from pathlib import Path
import json,tomllib
root=Path(__file__).resolve().parent
d=tomllib.loads((root/'final/profile_summary.toml').read_text())
assert d['status']=='complete'
probe=tomllib.loads((root/'final/eigenvector_probe.toml').read_text())
report=dict(profile=d,eigenvector_probe=probe,
    idle_checks={p.name:json.loads(p.read_text()) for p in root.glob('idle_check*.json')},
    scope='Read-only CPU/allocation profiling of the validated eight-atom reciprocal-space F1/F2 implementation; no production changes',
    caveats=['Active sampled-stack shares are not wall-time fractions; scheduler/idle classification is heuristic.',
             'Allocation samples are uniform by event, not bytes; rare large arrays may not be sampled.',
             'F1 CPU raw data was recovered after a text-export metadata error. Aggregate stacks were preserved, but original thread metadata and exact profiled call timing were not retained.',
             'Profiled runtimes do not replace the three-repeat unprofiled benchmark. Preparation timings are separate warmed measurements.'])
(root/'final/summary.json').write_text(json.dumps(report,indent=2)+'\n')
for k,v in d['phases'].items():
    print(f"{k}: {v['median_seconds']:.6f}s, {v['mean_allocated_bytes']/1e6:.3f} MB allocated")
for k,v in d['cpu'].items():
    print(k,[(x['category'],round(x['nonidle_sample_percent'],2)) for x in v['categories'] if x['category']!='scheduler_or_idle'])
