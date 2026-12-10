"""Finish the active case, repair only materially compiled timings, resume queue."""
from pathlib import Path
import hashlib, json, os, signal, subprocess, time, tomllib
root=Path(__file__).resolve().parent
controller=int((root/"runs/campaign.pid").read_text())
assert b"run_benchmarks.py" in Path(f"/proc/{controller}/cmdline").read_bytes()
os.sched_setaffinity(0,set(range(40)))
env=os.environ.copy()
env.update(JULIA_NUM_THREADS="40",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
current="SW_Si_primitive"
while True:
    state=tomllib.loads((root/"runs/benchmark"/current/"results.toml").read_text())
    if state["status"]=="complete":break
    time.sleep(5)
for name in ("LJ_Ar_primitive","SW_Si_primitive"):
    state=tomllib.loads((root/"runs/benchmark"/name/"results.toml").read_text())
    bad=[r for r in state["records"] if r.get("compile_seconds",0)>.001 and r.get("compile_seconds",0)>.001*r["seconds"]]
    if bad:
        print(f"Repeating {len(bad)} compiled measurement(s) in {name}",flush=True)
        with (root/"logs"/f"repair_{name}.log").open("w") as log:
            subprocess.run(["/home/emeitz/.juliaup/bin/julia",f"--project={root/'julia'}",
                str(root/"benchmark_case.jl"),name,"run"],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
environment=root/"final/benchmark_environment.json"
record=json.loads(environment.read_text())
record.setdefault("harness_revisions",[]).append(dict(time_unix=time.time(),
    reason="Discard and repeat material compilation; force progress-display warmup",
    initial_driver="preflight/benchmark_case_initial.jl",
    updated_driver_sha256=hashlib.sha256((root/"benchmark_case.jl").read_bytes()).hexdigest()))
environment.write_text(json.dumps(record,indent=2)+"\n")
os.kill(controller,signal.SIGCONT)
print("Clean timing records saved; production queue resumed",flush=True)
