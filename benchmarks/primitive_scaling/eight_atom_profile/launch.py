from pathlib import Path
import subprocess,sys
root=Path(__file__).resolve().parent
pidfile=root/'runner.pid'
if pidfile.exists():
    previous=Path(f'/proc/{int(pidfile.read_text())}/cmdline')
    if previous.exists() and str(root/'run_idle.py').encode() in previous.read_bytes():
        raise SystemExit('Eight-atom benchmark is already running')
with (root/'benchmark.log').open('a') as log:
    proc=subprocess.Popen([sys.executable,'-u',str(root/'run_idle.py')],cwd=root,
        stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
pidfile.write_text(str(proc.pid)+'\n')
print(f'Started optimized eight-atom runner PID {proc.pid}')
