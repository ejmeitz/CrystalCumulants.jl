from pathlib import Path
import json, tomllib
root=Path(__file__).resolve().parent
status=json.loads((root/"runs/benchmark_status.json").read_text())
rows=[]
for name in status["cases"]:
    p=root/"runs/benchmark"/name/"results.toml"
    if not p.exists():
        rows.append(dict(case=name,status="queued"));continue
    data=tomllib.loads(p.read_text())
    records=data.get("records",[])
    rows.append(dict(case=name,status=data["status"],
        timings=[{k:r[k] for k in ("kernel","repetition","seconds","compile_seconds")} for r in records],
        discarded_compilation_runs=len(data.get("discarded_compile_records",[]))))
print(json.dumps(dict(campaign_status=status["status"],current_case=status.get("current_case"),cases=rows),indent=2))
