from pathlib import Path
import json,tomllib
root=Path(__file__).resolve().parent
d=tomllib.loads((root/'final/results.toml').read_text())
assert d['status']=='complete'
assert all(len([r for r in d['records'] if r['kernel']==name])==3 for name in ('F1','F2'))
assert all(r['compile_seconds']<=.001 or r['compile_seconds']<=.001*r['seconds'] for r in d['records'])
report=dict(results=d,idle_check=json.loads((root/'idle_check.json').read_text()),
    peak_process_rss_bytes=max(r['process_memory_bytes']['VmHWM'] for r in d['records']),
    max_small_grid_relative_error=max(v['max_relative_error'] for v in d['validation']),
    note='Original full-grid eight-atom F1/F2 timings were never completed. No measured speedup against that baseline is claimed; older pilot extrapolations are not measured runtimes.')
(root/'final/summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ('peak_process_rss_bytes','max_small_grid_relative_error')}))
print(json.dumps(d['summary'],indent=2))
