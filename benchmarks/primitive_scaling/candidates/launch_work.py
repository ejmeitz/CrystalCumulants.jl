"""Detach an explicitly selected fit or sequential benchmark queue."""
from pathlib import Path
import os,subprocess,sys
root=Path(__file__).resolve().parent
kind,*names=sys.argv[1:]
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
if kind=='fit':
    assert len(names)==1 and names[0] in ('beta_Zr','MgO')
    folder=root/names[0]/'fit/initial'
    cmd=['/home/emeitz/.juliaup/bin/julia',f'--project={root.parent/"julia"}',str(root/'fit_tdep.jl'),names[0]]
elif kind=='validate':
    assert len(names)==1 and names[0] in ('beta_Zr','MgO','LiCoO2','SnSe')
    folder=root/'runs/validation'/names[0];folder.mkdir(parents=True,exist_ok=True)
    env['JULIA_NUM_THREADS']='4'
    cmd=['/home/emeitz/.juliaup/bin/julia',f'--project={root.parent/"optimizations/branch_validation/julia"}',str(root/'benchmark_selected.jl'),names[0],'--validate-only']
elif kind=='benchmark':
    folder=root/'runs';folder.mkdir(exist_ok=True)
    cmd=[sys.executable,'-u',str(root/'run_selected.py'),*names]
else: raise ValueError('Expected fit or benchmark')
pidfile=folder/f'{kind}.pid'
if pidfile.exists():
    procfile=Path(f'/proc/{int(pidfile.read_text())}/cmdline')
    if procfile.exists() and str(root).encode() in procfile.read_bytes():
        raise RuntimeError('Work already running')
with (folder/f'{kind}_launch.log').open('a') as log:
    p=subprocess.Popen(cmd,cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
pidfile.write_text(str(p.pid)+'\n')
print(f'Started {kind}: {names}, PID {p.pid}')
