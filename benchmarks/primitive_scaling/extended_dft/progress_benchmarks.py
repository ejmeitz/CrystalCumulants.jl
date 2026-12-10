from pathlib import Path
import json,tomllib
ROOT=Path(__file__).resolve().parent
from run_benchmarks import CASES
for name in CASES:
    path=ROOT/'runs/benchmark'/name/'results.toml'
    if not path.exists():print(name,'queued');continue
    d=tomllib.loads(path.read_text())
    fields=dict(case=name,status=d['status'],accepted_runs=len(d['records']))
    for key in ['current_kernel','current_repetition','summary']:
        if key in d:fields[key]=d[key]
    if d['status']=='warming':fields['warmed']=[r['kernel'] for r in d['warmup_records']]
    print(json.dumps(fields))
