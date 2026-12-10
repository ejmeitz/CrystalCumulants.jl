"""Run only after the existing campaign and finalizer exit; reuse published IFC2-4."""
from pathlib import Path
import hashlib, json, os, shutil, subprocess, sys, tarfile, time, tomllib

ROOT = Path(__file__).resolve().parent
NAME = sys.argv[1] if len(sys.argv)>1 else 'LiRhO2'
MP_ID = {'LiRhO2':'14476','Ca2NH':'24119'}[NAME]
PYTHON = '/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python'
JULIA = '/home/emeitz/.juliaup/bin/julia'

def previous_finished():
    for name in ('BeTe','CaF2','LiYS2','Li4NCl','Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2'):
        p = ROOT/'timings'/f'{name}.toml'
        if not p.exists() or tomllib.loads(p.read_text())['status'] != 'complete': return False
    p = ROOT/'finalization_status.json'
    if not p.exists() or json.loads(p.read_text())['status'] != 'combined_pending_visual_review': return False
    for filename, marker in [('benchmarks.pid',b'run_benchmarks.py'),('finalizer.pid',b'finalize_benchmarks.py')]:
        p = ROOT/filename
        if p.exists():
            proc = Path('/proc')/p.read_text().strip()/'cmdline'
            if proc.exists() and marker in proc.read_bytes(): return False
    return True

def main():
    assert previous_finished(), 'Existing benchmark/finalization still active; do not start'
    base = ROOT/NAME
    base.mkdir(exist_ok=True)
    status = base/'workflow_status.json'
    def save(state, **extra):
        status.write_text(json.dumps(dict(status=state,time_unix=time.time(),**extra),indent=2)+'\n')
    try:
        import run_benchmarks
        before=run_benchmarks.cpu(); time.sleep(3); after=run_benchmarks.cpu()
        idle=(after[1]-before[1])/(after[0]-before[0])
        assert idle >= .99, f'Node busy before IFC preparation: idle={idle}'
        assert not (base/'prepared').exists(), 'Preserve existing preparation'
        save('extracting_published_IFCs',idle_fraction=idle)
        raw=base/'zenodo_raw'; raw.mkdir(exist_ok=True)
        files=[]
        for filename,expected in [('dataset.tgz','ba9b8558535a271309b0d81c719579da'),('ifc34_dataset_suppl.tgz','45b04804a4cee271d7b83f8f672903a1')]:
            archive=ROOT/'zenodo/raw'/filename
            with archive.open('rb') as f: assert hashlib.file_digest(f,'md5').hexdigest()==expected
            with tarfile.open(archive) as tar:
                for member in tar:
                    if not member.isfile() or member.name.split('/')[-2]!=MP_ID: continue
                    dest=raw/Path(member.name).name
                    assert not dest.exists(), f'Preserve existing source: {dest}'
                    with tar.extractfile(member) as src,dest.open('wb') as out: shutil.copyfileobj(src,out)
                    files.append(dict(archive=filename,member=member.name,sha256=hashlib.sha256(dest.read_bytes()).hexdigest()))
        assert all((raw/f).exists() for f in ['FORCE_CONSTANTS_2ND','FORCE_CONSTANTS_3RD','FORCE_CONSTANTS_4TH','sc.txt'])
        provenance=dict(case=NAME,mp_id='mp-'+MP_ID,source='https://doi.org/10.5281/zenodo.17247230',
                        license='CC BY 4.0',method='Published VASP/PBEsol and CSLD IFCs; conversion only, no new fit',files=files)
        (base/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
        env=os.environ.copy(); env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',JULIA_NUM_THREADS='4')
        save('converting_and_validating')
        subprocess.run([PYTHON,str(ROOT/'convert_zenodo.py'),NAME],check=True,env=env)
        project=ROOT.parent/'optimizations/branch_validation/julia'
        subprocess.run([JULIA,f'--project={project}',str(ROOT/'validate_inputs.jl'),NAME],check=True,env=env)
        v=tomllib.loads((base/'validation.toml').read_text())
        assert v['ready_for_kernel_validation'] and v['n_primitive']==16 and v['n_ibz']==120,v
        # Curate the new input without rewriting the completed campaign package.
        dest=ROOT/'final'/NAME
        assert not dest.exists(), 'Preserve existing curated input'
        dest.mkdir()
        shutil.copytree(base/'prepared',dest/'prepared')
        for fn in ['provenance.json','validation.toml','conversion.json','coefficient_probes.txt']:
            shutil.copy2(base/fn,dest/fn)
        hashes={p.relative_to(dest).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in dest.rglob('*') if p.is_file()}
        (dest/'sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
        save('benchmarking',n_primitive=16,n_ibz=120)
        run_benchmarks.CASES.append(NAME)
        run_benchmarks.run([NAME])
        save('complete',timing_file=str(ROOT/'timings'/f'{NAME}.toml'),
             note='Add this timing to the revised total-time and peak-memory publication figure; previous measurements unchanged.')
    except Exception as exc:
        save('failed',error=str(exc)); raise

if __name__=='__main__': main()
