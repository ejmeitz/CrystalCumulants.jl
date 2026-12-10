"""Sequential 40-worker benchmarks; refuse a busy node or changed kernel source."""
from pathlib import Path
import hashlib,json,os,subprocess,sys,time
ROOT=Path(__file__).resolve().parent
VALIDATED=ROOT.parent/'optimizations/branch_validation'
CASES=['LJ_Ar_primitive','SW_Si_primitive','LJ_Ar_conventional','GaN_wurtzite','beta_Zr','MgO','LiCoO2','SnSe','LJ_Ne_primitive']
def cpu():
    v=list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(v),v[3]+v[4]
def main():
    names=sys.argv[1:] or CASES
    assert len(names)==len(set(names)) and all(n in CASES for n in names)
    checks=json.loads((VALIDATED/'results.json').read_text())
    assert checks['exit_code']==0
    source=VALIDATED/'vendor/LatticeDynamicsToolkit.jl/src/anharmonic'
    assert all(hashlib.sha256((source/f).read_bytes()).hexdigest()==h for f,h in checks['source_sha256'].items())
    env=os.environ.copy();env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    # Same 40-physical-CPU process mask as earlier benchmarks; no worker pinning.
    os.sched_setaffinity(0,set(range(40)))
    for name in names:
        out=ROOT/'runs/benchmark'/name;out.mkdir(parents=True,exist_ok=True)
        assert not (ROOT/'final'/f'{name}.toml').exists(),f'Preserve completed results for {name}; select unfinished cases explicitly'
        before=cpu();time.sleep(3);after=cpu()
        idle=(after[1]-before[1])/(after[0]-before[0])
        gpu=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader'],text=True).strip()
        evidence=dict(time_unix=time.time(),idle_fraction=idle,gpu_compute_processes=gpu,
            source_sha256=checks['source_sha256'],cpu_mask=sorted(os.sched_getaffinity(0)),
            processes=subprocess.check_output(['ps','-eo','user,pid,stat,pcpu,rss,args','--sort=-pcpu'],text=True).splitlines()[:45])
        (out/'idle_check.json').write_text(json.dumps(evidence,indent=2)+'\n')
        if idle<.99 or gpu: raise RuntimeError(f'Node busy before {name}: idle={idle:.4f}, GPU={gpu!r}')
        print(f'Starting {name}, idle={idle:.4%}',flush=True)
        with (out/'benchmark.log').open('w') as log:
            subprocess.run(['/home/emeitz/.juliaup/bin/julia',f'--project={VALIDATED/"julia"}',str(ROOT/'benchmark_selected.jl'),name],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        print(f'Completed {name}',flush=True)
if __name__=='__main__': main()
