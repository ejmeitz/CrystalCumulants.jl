"""Validate the final package source in an isolated copy of the resolved env."""
from pathlib import Path
import hashlib,json,os,subprocess,sys
root=Path(__file__).resolve().parent
old=root.parent/'f1_type_stable'
package=root/'vendor/LatticeDynamicsToolkit.jl'
envdir=root/'julia'
envdir.mkdir(exist_ok=True)
for filename in ('Project.toml','Manifest.toml'):
    text=(old/'julia'/filename).read_text().replace(str(old/'vendor/LatticeDynamicsToolkit.jl'),str(package))
    (envdir/filename).write_text(text)
env=os.environ.copy()
env.update(JULIA_NUM_THREADS='40',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
focused='--focused' in sys.argv
entry=root/'focused.jl' if focused else package/'test/runtests.jl'
result=subprocess.run(['/home/emeitz/.juliaup/bin/julia',f'--project={envdir}',str(entry)],env=env)
summary=dict(exit_code=result.returncode,julia_threads=40,blas_threads=1,
    scope='Focused F1/F2 suites on final combined source' if focused else 'All currently enabled test/runtests.jl suites on the final combined source',
    source_sha256={name:hashlib.sha256((package/'src/anharmonic'/name).read_bytes()).hexdigest()
        for name in ('free_energy.jl','f1_covariance.jl','f2_mode_transform.jl')})
(root/'results.json').write_text(json.dumps(summary,indent=2)+'\n')
raise SystemExit(result.returncode)
