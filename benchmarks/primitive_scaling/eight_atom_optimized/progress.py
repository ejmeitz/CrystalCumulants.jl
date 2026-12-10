from pathlib import Path
import json,time,tomllib
root=Path(__file__).resolve().parent
p=root/'runs/results.toml'
status=json.loads((root/'status.json').read_text()) if (root/'status.json').exists() else {}
if p.exists():
    d=tomllib.loads(p.read_text())
    status.update(case_status=d['status'],validation_completed=len(d['validation']),
        current_kernel=d.get('current_kernel'),current_repetition=d.get('current_repetition'),
        measurement_elapsed_seconds=time.time()-d.get('measurement_started_unix',time.time()),
        records=[{k:r[k] for k in ('kernel','repetition','seconds','allocated_bytes','process_memory_bytes')} for r in d['records']])
print(json.dumps(status,indent=2))
