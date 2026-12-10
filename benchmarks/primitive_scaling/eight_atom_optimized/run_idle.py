"""Run only the newly authorized optimized eight-atom benchmark on an idle node."""
from pathlib import Path
import hashlib,json,os,subprocess,time

root=Path(__file__).resolve().parent
validated=root.parent/'f1_type_stable'
source=validated/'vendor/LatticeDynamicsToolkit.jl/src/anharmonic'
checks=json.loads((validated/'final/summary.json').read_text())['source_sha256']
checks['f2_mode_transform.jl']=json.loads((root.parent/'f2_mode_transform/final/summary.json').read_text())['source_sha256']['src/anharmonic/f2_mode_transform.jl']
assert all(hashlib.sha256((source/f).read_bytes()).hexdigest()==h for f,h in checks.items()), 'Validated source changed'
def cpu():
    values=list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(values),values[3]+values[4]
before=cpu();time.sleep(3);after=cpu()
idle=(after[1]-before[1])/(after[0]-before[0])
gpu=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader'],text=True).strip()
evidence=dict(time_unix=time.time(),idle_fraction=idle,gpu_compute_processes=gpu,source_sha256=checks,
    processes=subprocess.check_output(['ps','-eo','user,pid,stat,pcpu,rss,args','--sort=-pcpu'],text=True))
(root/'idle_check.json').write_text(json.dumps(evidence,indent=2)+'\n')
if idle<.99 or gpu:
    raise SystemExit(f'Node not idle: CPU idle={idle:.4f}, GPU jobs={gpu!r}')
os.sched_setaffinity(0,set(range(40)))
env=os.environ.copy()
env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
print(f'Node idle check passed: {idle:.4%}; validated source hashes match',flush=True)
status=root/'status.json'
status.write_text(json.dumps(dict(status='running',started_unix=time.time()))+'\n')
try:
    subprocess.run(['/home/emeitz/.juliaup/bin/julia',f'--project={validated/"julia"}',str(root/'benchmark.jl')],env=env,check=True)
except BaseException as e:
    status.write_text(json.dumps(dict(status='failed',error=str(e),finished_unix=time.time()))+'\n')
    raise
status.write_text(json.dumps(dict(status='complete',finished_unix=time.time()))+'\n')
