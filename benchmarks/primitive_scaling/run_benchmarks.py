"""Run cases sequentially on 40 physical cores and save each completed timing."""
from pathlib import Path
import os, subprocess, json, time, tomllib, sys, hashlib

ROOT = Path(__file__).resolve().parent
CASES = ["LJ_Ar_primitive", "SW_Si_primitive", "LJ_Ar_conventional", "GaN_wurtzite", "SW_Si_conventional"]
HELD = json.loads((ROOT/"held_cases.json").read_text()) if (ROOT/"held_cases.json").exists() else {}
CASES = [case for case in CASES if case not in HELD]
JULIA = "/home/emeitz/.juliaup/bin/julia"

def save(path, data):
    temporary = path.with_suffix(path.suffix+".tmp")
    temporary.write_text(json.dumps(data,indent=2)+"\n")
    temporary.replace(path)

def main():
    os.sched_setaffinity(0, set(range(40)))
    env = os.environ.copy()
    env.update(JULIA_NUM_THREADS="40", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    status = dict(status="running", started_unix=time.time(), cases=CASES, completed=[],
                  physical_cpu_affinity=list(range(40)), repetitions=3, full_mesh=[15,15,15])
    environment = dict(julia=JULIA,hostname=os.uname().nodename,
        lscpu=subprocess.check_output(["lscpu"],text=True),
        kernel_sha256=hashlib.sha256((ROOT/"vendor/LatticeDynamicsToolkit.jl/src/anharmonic/free_energy.jl").read_bytes()).hexdigest(),
        files_sha256={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in
            ["benchmark_common.jl","benchmark_case.jl","run_benchmarks.py","julia/Project.toml","julia/Manifest.toml"]})
    environment_path = ROOT/"final/benchmark_environment.json"
    if environment_path.exists():
        original = json.loads(environment_path.read_text())
        original.setdefault("controller_restarts", []).append(dict(time_unix=time.time(), environment=environment))
        environment = original
    save(environment_path,environment)
    status["held_cases"] = HELD
    statuspath = ROOT/"runs/benchmark_status.json"
    save(statuspath,status)
    for case in CASES:
        path = ROOT/"runs/benchmark"/case/"results.toml"
        if path.exists() and tomllib.loads(path.read_text()).get("status")=="complete":
            status["completed"].append(case)
            continue
        status.update(current_case=case)
        save(statuspath,status)
        print(f"Starting {case}",flush=True)
        cmd = [JULIA, f"--project={ROOT/'julia'}",str(ROOT/"benchmark_case.jl"),case,"run"]
        with (ROOT/"logs"/f"benchmark_{case}.log").open("a") as log:
            proc = subprocess.Popen(cmd,env=env,stdout=log,stderr=subprocess.STDOUT)
            status["child_pid"] = proc.pid
            save(statuspath,status)
            returncode = proc.wait()
        if returncode:
            status.update(status="failed",returncode=returncode,finished_unix=time.time())
            save(statuspath,status)
            raise SystemExit(f"Benchmark failed: {case}; see its log")
        status["completed"].append(case)
        save(statuspath,status)
        subprocess.run([sys.executable,str(ROOT/"plot_benchmarks.py")],check=True)
    status.update(status="complete",current_case=None,finished_unix=time.time())
    save(statuspath,status)
    subprocess.run([sys.executable,str(ROOT/"plot_benchmarks.py")],check=True)
    print(f"All {len(CASES)} active cases completed with three F1 and three F2 timings each",flush=True)

if __name__=="__main__":
    main()
