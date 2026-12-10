"""Sequential 40-worker timing campaign, preserving all existing measurements."""
from pathlib import Path
import hashlib,json,os,subprocess,sys,time,tomllib
ROOT=Path(__file__).resolve().parent
VALIDATED=ROOT.parent/'optimizations/branch_validation'
CASES=['BeTe','CaF2','LiYS2','Li4NCl','Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2']
def cpu():
    v=list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(v),v[3]+v[4]
def run(names):
    assert len(names)==len(set(names)) and all(n in CASES for n in names)
    checks=json.loads((VALIDATED/'results.json').read_text());assert checks['exit_code']==0
    source=VALIDATED/'vendor/LatticeDynamicsToolkit.jl/src/anharmonic'
    assert all(hashlib.sha256((source/f).read_bytes()).hexdigest()==h for f,h in checks['source_sha256'].items())
    env=os.environ.copy();env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    os.sched_setaffinity(0,set(range(40)))
    for name in names:
        out=ROOT/'runs/benchmark'/name;out.mkdir(parents=True,exist_ok=True)
        assert not (ROOT/'timings'/f'{name}.toml').exists(),f'Preserve completed results: {name}'
        v=tomllib.loads((ROOT/name/'validation.toml').read_text());assert v['ready_for_kernel_validation']
        before=cpu();time.sleep(3);after=cpu();idle=(after[1]-before[1])/(after[0]-before[0])
        gpu=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader'],text=True).strip()
        evidence=dict(time_unix=time.time(),idle_fraction=idle,gpu_compute_processes=gpu,
            source_sha256=checks['source_sha256'],cpu_mask=sorted(os.sched_getaffinity(0)),
            processes=subprocess.check_output(['ps','-eo','user,pid,stat,pcpu,rss,args','--sort=-pcpu'],text=True).splitlines()[:45])
        (out/'idle_check.json').write_text(json.dumps(evidence,indent=2)+'\n')
        if idle<.99 or gpu:raise RuntimeError(f'Node busy before {name}: idle={idle:.4f}, GPU={gpu!r}')
        args=[] if name in ('BeTe','CaF2') else ['--skip-reference']
        cmd=['/home/emeitz/.juliaup/bin/julia',f'--project={VALIDATED/"julia"}',str(ROOT.parent/'candidates/benchmark_selected.jl'),name,*args]
        print('Starting',name,'idle',idle,flush=True)
        with (out/'benchmark.log').open('w') as log:
            subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        print('Completed',name,flush=True)
    print('All requested benchmarks completed',flush=True)
if __name__=='__main__':
    names=[s for s in sys.argv[1:] if s!='--launch'] or CASES
    if '--launch' in sys.argv:
        pidfile=ROOT/'benchmarks.pid'
        if pidfile.exists():
            proc=Path(f'/proc/{int(pidfile.read_text())}/cmdline')
            assert not (proc.exists() and str(ROOT).encode() in proc.read_bytes()),'Campaign already running'
        with (ROOT/'benchmarks.log').open('a') as log:
            p=subprocess.Popen([sys.executable,'-u',__file__,*names],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        pidfile.write_text(str(p.pid)+'\n');print('Started campaign',p.pid)
    else:run(names)
