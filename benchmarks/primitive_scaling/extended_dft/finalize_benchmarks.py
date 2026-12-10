"""Wait for this campaign, audit completed data, then regenerate the combined plot."""
from pathlib import Path
import json,os,subprocess,sys,time,traceback
from run_benchmarks import ROOT,CASES
def main():
    pid=int((ROOT/'benchmarks.pid').read_text());start=time.monotonic()
    status=ROOT/'finalization_status.json'
    status.write_text(json.dumps(dict(status='waiting_for_timings',campaign_pid=pid))+'\n')
    try:
        while not all((ROOT/'timings'/f'{name}.toml').exists() for name in CASES):
            proc=Path(f'/proc/{pid}/cmdline')
            if not proc.exists() or b'run_benchmarks.py' not in proc.read_bytes():
                raise RuntimeError('Benchmark queue exited before completing all cases; inspect benchmarks.log')
            if time.monotonic()-start>36*3600:raise TimeoutError('No completion after 36 hours; timings left running')
            time.sleep(30)
        # Avoid running plot work during the last benchmark process teardown.
        proc=Path(f'/proc/{pid}/cmdline')
        while proc.exists() and b'run_benchmarks.py' in proc.read_bytes():time.sleep(3)
        env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        subprocess.run([sys.executable,str(ROOT/'combine_timings.py')],check=True,env=env)
        status.write_text(json.dumps(dict(status='combined_pending_visual_review',cases=17),indent=2)+'\n')
    except Exception as exc:
        status.write_text(json.dumps(dict(status='failed',error=str(exc)),indent=2)+'\n');raise
if __name__=='__main__':
    if '--launch' in sys.argv:
        with (ROOT/'finalize_benchmarks.log').open('a') as log:
            p=subprocess.Popen([sys.executable,'-u',__file__],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        (ROOT/'finalizer.pid').write_text(str(p.pid)+'\n');print('Started finalizer',p.pid)
    else:main()
