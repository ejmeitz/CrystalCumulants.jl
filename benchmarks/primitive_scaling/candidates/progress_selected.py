from pathlib import Path
import json,tomllib
ROOT=Path(__file__).resolve().parent
rows=[]
for p in sorted((ROOT/'runs/benchmark').glob('*/results.toml')):
    d=tomllib.loads(p.read_text())
    rows.append(dict(case=d['case'],status=d['status'],kernel=d.get('current_kernel'),
        repetition=d.get('current_repetition'),accepted_records=len(d['records']),
        means={r['kernel']:round(r['mean_seconds'],3) for r in d.get('summary',[])}))
print(json.dumps(rows,indent=2))
