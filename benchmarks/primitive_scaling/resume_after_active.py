"""Replace the stopped controller without interrupting its active measurement."""
from pathlib import Path
import json, os, signal, subprocess, sys, time, tomllib

root = Path(__file__).resolve().parent
old_pid, child_pid = map(int, sys.argv[1:3])
status_path = root/"runs/benchmark_status.json"
status = json.loads(status_path.read_text())
assert status["child_pid"] == child_pid
assert b"run_benchmarks.py" in Path(f"/proc/{old_pid}/cmdline").read_bytes()
held = json.loads((root/"held_cases.json").read_text())
assert status["current_case"] not in held
os.kill(old_pid, signal.SIGTERM)
os.kill(old_pid, signal.SIGCONT)
status["held_cases"] = held
status["cases"] = [name for name in status["cases"] if name not in held]
status["controller_transition"] = "Waiting for existing child before resuming remaining active cases"
status["transition_pid"] = os.getpid()
status_path.write_text(json.dumps(status, indent=2)+"\n")
print(f"Waiting for existing measurement process {child_pid}; held cases: {list(held)}", flush=True)
while True:
    proc_status = Path(f"/proc/{child_pid}/status")
    if not proc_status.exists() or "State:\tZ" in proc_status.read_text():
        break
    time.sleep(5)
result = root/"runs/benchmark"/status["current_case"]/"results.toml"
if tomllib.loads(result.read_text()).get("status") != "complete":
    status.update(status="failed", failure="Existing child exited before completing its case")
    status_path.write_text(json.dumps(status, indent=2)+"\n")
    raise SystemExit(status["failure"])
subprocess.run([sys.executable, str(root/"launch_benchmarks.py")], check=True)
print("Resumed active cases; eight-atom production remains held", flush=True)
