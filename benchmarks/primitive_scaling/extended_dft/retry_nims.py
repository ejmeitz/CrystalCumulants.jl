"""A bounded download retry; no fitting or benchmark processes are launched."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,sys,subprocess,os,time
from stage_nims import main,ROOT
def one(name):
    start=time.monotonic()
    try:
        main([name]); result=dict(status='downloaded')
    except Exception as exc:
        result=dict(status='download_failed',error=f'{type(exc).__name__}: {exc}')
    result.update(case=name,elapsed_seconds=time.monotonic()-start)
    (ROOT/name).mkdir(exist_ok=True)
    (ROOT/name/'download_status.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':
    names=[s for s in sys.argv[1:] if s!='--launch'] or ['KTaO3','LiYS2','Li4NCl']
    if '--launch' in sys.argv:
        with (ROOT/'nims_retry.log').open('a') as log:
            p=subprocess.Popen([sys.executable,'-u',__file__,*names],stdin=subprocess.DEVNULL,
                stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        (ROOT/'nims_retry.pid').write_text(str(p.pid)+'\n'); print(p.pid)
    else:
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(one,names))
