"""Local Windows dispatcher: no remote writes until existing timings/finalization finish."""
from pathlib import Path
import json, subprocess, time, traceback

ROOT=Path(__file__).resolve().parent
REMOTE='/home/emeitz/repos/cumulant-scaling-20261209/extended_dft'
PYTHON='/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python'
STATE=ROOT/'lirho2_dispatch_status.json'
CHECK=r'''
from pathlib import Path
import json,tomllib
root=Path('/home/emeitz/repos/cumulant-scaling-20261209/extended_dft')
ready=True
for name in ['BeTe','CaF2','LiYS2','Li4NCl','Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2']:
    p=root/'timings'/f'{name}.toml'
    ready=ready and p.exists() and tomllib.loads(p.read_text())['status']=='complete'
p=root/'finalization_status.json'
final=json.loads(p.read_text()) if p.exists() else {}
ready=ready and final.get('status')=='combined_pending_visual_review'
for filename,marker in [('benchmarks.pid',b'run_benchmarks.py'),('finalizer.pid',b'finalize_benchmarks.py')]:
    p=root/filename
    if p.exists():
        proc=Path('/proc')/p.read_text().strip()/'cmdline'
        if proc.exists() and marker in proc.read_bytes(): ready=False
print(json.dumps(dict(ready=bool(ready),finalization=final)))
'''
LAUNCH=r'''
from pathlib import Path
import os,subprocess
root=Path('/home/emeitz/repos/cumulant-scaling-20261209/extended_dft')
assert not (root/'LiRhO2').exists(),'Existing case; inspect before relaunch'
harness=root.parent/'candidates/benchmark_selected.jl'
text=harness.read_text()
old='"MgAl2O4"=>120,"CuSbS2"=>512)'
new='"MgAl2O4"=>120,"CuSbS2"=>512,"LiRhO2"=>120)'
assert text.count(old)==1,'Unexpected harness registry; inspect manually'
harness.write_text(text.replace(old,new))
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
with (root/'lirho2_workflow.log').open('x') as log:
    p=subprocess.Popen(['/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python','-u',str(root/'prepare_lirho2.py')],
        stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,env=env)
(root/'lirho2_workflow.pid').write_text(str(p.pid)+'\n')
print(p.pid)
'''

def save(status,**extra):
    STATE.write_text(json.dumps(dict(status=status,time_unix=time.time(),**extra),indent=2)+'\n')

def remote(code):
    return subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=20','gpu02','python3 -'],
                          input=code,text=True,capture_output=True,timeout=60,check=True).stdout

def main():
    start=time.monotonic()
    while time.monotonic()-start<24*3600:
        try:
            state=json.loads(remote(CHECK))
        except (subprocess.SubprocessError,json.JSONDecodeError) as exc:
            save('waiting_for_connection',error=str(exc));time.sleep(300);continue
        if state['finalization'].get('status')=='failed':
            raise RuntimeError(f'Previous finalization failed: {state}')
        if state['ready']:
            save('deploying_after_previous_campaign_completed')
            subprocess.run(['scp',str(ROOT/'prepare_lirho2.py'),f'gpu02:{REMOTE}/prepare_lirho2.py'],check=True,timeout=90)
            pid=int(remote(LAUNCH).strip())
            save('launched',remote_pid=pid,remote_status=f'{REMOTE}/LiRhO2/workflow_status.json')
            return
        save('waiting_for_existing_campaign',previous=state)
        time.sleep(300)
    raise TimeoutError('Previous campaign did not finish within 24 hours; nothing launched')

if __name__=='__main__':
    try:main()
    except Exception as exc:
        save('failed',error=str(exc));traceback.print_exc();raise
