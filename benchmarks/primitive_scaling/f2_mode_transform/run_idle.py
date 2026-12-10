"""Check node idleness, validate F1/F2, then time F2 on one LJ and one SW case."""
from pathlib import Path
import json, os, subprocess, time

root=Path(__file__).resolve().parent
def cpu():
    values=list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(values),values[3]+values[4]
before=cpu()
time.sleep(3)
after=cpu()
idle=(after[1]-before[1])/(after[0]-before[0])
gpu=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader'],text=True).strip()
evidence=dict(time_unix=time.time(),idle_fraction=idle,gpu_compute_processes=gpu,
    processes=subprocess.check_output(['ps','-eo','user,pid,stat,pcpu,rss,args','--sort=-pcpu'],text=True))
(root/'idle_check.json').write_text(json.dumps(evidence,indent=2)+'\n')
if idle<.99 or gpu:
    raise SystemExit(f'Node not idle: CPU idle={idle:.4f}, GPU jobs={gpu!r}')
os.sched_setaffinity(0,set(range(40)))
env=os.environ.copy()
env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
julia='/home/emeitz/.juliaup/bin/julia'
project=f'--project={root / "julia"}'
print(f'Node idle check passed: {idle:.4%}; no GPU compute processes',flush=True)
with (root/'unit_tests.log').open('w') as log:
    subprocess.run([julia,project,str(root/'unit_tests.jl')],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
print('F1 regression and F2 focused tests passed',flush=True)
subprocess.run([julia,project,str(root/'validate_benchmark.jl')],env=env,check=True)
