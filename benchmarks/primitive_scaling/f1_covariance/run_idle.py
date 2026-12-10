"""Require an idle node, save evidence, then run F1 validation and timings."""
from pathlib import Path
import argparse, json, os, subprocess, time

parser=argparse.ArgumentParser()
parser.add_argument('cases',nargs='*',choices=['LJ_Ar_primitive','SW_Si_primitive','GaN_wurtzite'])
parser.add_argument('--skip-unit-tests',action='store_true',help='Use previously passed unit tests when the kernel is unchanged')
args=parser.parse_args()

root = Path(__file__).resolve().parent
def cpu():
    values = list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(values),values[3]+values[4]

before = cpu()
time.sleep(3)
after = cpu()
idle = (after[1]-before[1])/(after[0]-before[0])
gpu = subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader'],text=True).strip()
evidence = dict(time_unix=time.time(),idle_fraction=idle,gpu_compute_processes=gpu,
    processes=subprocess.check_output(['ps','-eo','user,pid,stat,pcpu,rss,args','--sort=-pcpu'],text=True))
idle_name='idle_check_'+ '_'.join(args.cases)+'.json' if args.cases else 'idle_check.json'
(root/idle_name).write_text(json.dumps(evidence,indent=2)+'\n')
if idle < .99 or gpu:
    raise SystemExit(f'Node is not idle: CPU idle={idle:.4f}, GPU processes={gpu!r}; no benchmark started')
os.sched_setaffinity(0,set(range(40)))
env=os.environ.copy()
env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
julia='/home/emeitz/.juliaup/bin/julia'
project=f'--project={root / "julia"}'
print(f'Node idle check passed: {idle:.4%}; no GPU compute processes',flush=True)
if not args.skip_unit_tests:
    with (root/'unit_tests.log').open('w') as log:
        subprocess.run([julia,project,str(root/'vendor/LatticeDynamicsToolkit.jl/test/f1_covariance.jl')],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    print('F1 unit tests passed',flush=True)
else:
    previous=json.loads((root/'final/summary.json').read_text())
    import hashlib
    source=root/'vendor/LatticeDynamicsToolkit.jl'
    assert all(hashlib.sha256((source/f).read_bytes()).hexdigest()==h for f,h in previous['source_sha256'].items()), 'Source changed since unit validation'
    print('Source hashes match the previously validated F1 implementation',flush=True)
subprocess.run([julia,project,str(root/'validate_benchmark.jl'),*args.cases],env=env,check=True)
