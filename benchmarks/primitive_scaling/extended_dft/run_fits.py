"""Run two bounded small-cell TDEP fits sequentially; never benchmark."""
from pathlib import Path
import subprocess,sys,os,signal,time,json
ROOT=Path(__file__).resolve().parent
def main(attempt):
    env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1')
    for name in ['LiYS2','Li4NCl']:
        folder=ROOT/name/'fit'/attempt;start=time.monotonic()
        cmd=['/home/emeitz/.juliaup/bin/julia',f'--project={ROOT.parent/"julia"}',str(ROOT/'fit_tdep.jl'),name,attempt]
        with (folder/'launch.log').open('w') as log:
            p=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
            try:code=p.wait(timeout=900);status='finished' if code==0 else 'failed'
            except subprocess.TimeoutExpired:
                os.killpg(p.pid,signal.SIGTERM)
                try:p.wait(timeout=10)
                except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
                code=p.returncode;status='timed_out'
        result=dict(case=name,status=status,returncode=code,elapsed_seconds=time.monotonic()-start)
        (folder/'process.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(result),flush=True)
if __name__=='__main__':
    attempt=next((s for s in sys.argv[1:] if not s.startswith('--')),'initial')
    if '--launch' in sys.argv:
        with (ROOT/'fits.log').open('a') as log:
            p=subprocess.Popen([sys.executable,'-u',__file__,attempt],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        (ROOT/'fits.pid').write_text(str(p.pid)+'\n');print(p.pid)
    else:main(attempt)
