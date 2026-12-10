"""Detach the authorized campaign so an SSH disconnect does not stop it."""
from pathlib import Path
import os, subprocess, tomllib
root=Path(__file__).resolve().parent
assert tomllib.loads((root/"preflight/benchmark_cases.toml").read_text())["passed"]
pidfile=root/"runs/campaign.pid"
if pidfile.exists():
    pid=int(pidfile.read_text())
    cmdline=Path(f"/proc/{pid}/cmdline")
    if cmdline.exists() and b"run_benchmarks.py" in cmdline.read_bytes():
        raise SystemExit(f"Campaign already running as PID {pid}")
python="/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python"
with (root/"logs/benchmark_campaign.log").open("a") as log:
    proc=subprocess.Popen([python,"-u",str(root/"run_benchmarks.py")],cwd=root,
        stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
pidfile.write_text(str(proc.pid)+"\n")
print(f"Started benchmark campaign PID {proc.pid}")
