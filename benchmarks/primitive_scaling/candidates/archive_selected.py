"""Collect compact evidence separately from run folders, then zip final outputs."""
from pathlib import Path
import hashlib,json,math,re,shutil,subprocess,tomllib,zipfile
ROOT=Path(__file__).resolve().parent
NAMES=['LJ_Ar_primitive','SW_Si_primitive','LJ_Ar_conventional','GaN_wurtzite','beta_Zr','MgO','LiCoO2','SnSe','LJ_Ne_primitive']
def main():
    out=ROOT/'final';evidence=out/'evidence';evidence.mkdir(parents=True,exist_ok=True)
    expected=json.loads((ROOT.parent/'optimizations/branch_validation/results.json').read_text())['source_sha256']
    audit=[]
    for name in NAMES:
        result=tomllib.loads((out/f'{name}.toml').read_text())
        assert result['status']=='complete'
        assert result['source_sha256']==expected
        assert result['threads']==40 and result['blas_threads']==1 and result['full_mesh']==[15,15,15]
        assert result['spectrum']=={'negative_modes':0,'skipped_modes':3}
        assert len(result['validation'])==4 and len(result['warmup_records'])==2 and len(result['records'])==6
        for v in result['validation']:
            assert all(math.isclose(a,b,rel_tol=2e-10,abs_tol=1e-15) for a,b in zip(v['reference'],v['optimized']))
        for k in ('F1','F2'):
            records=[r for r in result['records'] if r['kernel']==k]
            assert sorted(r['repetition'] for r in records)==[1,2,3]
            assert all(r['seconds']>0 and r['compile_seconds']<=.001 for r in records)
        idle=json.loads((ROOT/'runs/benchmark'/name/'idle_check.json').read_text())
        assert idle['idle_fraction']>=.99 and not idle['gpu_compute_processes']
        audit.append(dict(case=name,passed=True,accepted_records=6,
            maximum_compile_seconds=max(r['compile_seconds'] for r in result['records']),idle_fraction=idle['idle_fraction']))
        shutil.copy2(ROOT/'runs/benchmark'/name/'idle_check.json',evidence/f'{name}_idle.json')
    (out/'audit.json').write_text(json.dumps(dict(passed=True,cases=audit,source_sha256=expected),indent=2)+'\n')
    (evidence/'hardware.json').write_text(subprocess.check_output(['lscpu','--json'],text=True))
    for name in ('beta_Zr','MgO'):
        folder=ROOT/name/'fit/initial'
        meta=tomllib.loads((folder/'fit.toml').read_text())
        log=(folder/'extract_forceconstants.log').read_text()
        diag=dict(fit=meta,total_equations=int(re.search(r'total number of equations:\s+(\d+)',log)[1]),
            cumulative_parameters={m[0]:int(m[1]) for m in re.findall(r'number of FC up (\d). order:\s+(\d+)',log)},
            solver_rank_note='TDEP completed without reported rank failure; explicit numerical matrix rank was not printed.',
            force_diagnostics=log.split('FORCES (eV/A):')[-1].split('BASELINE ENERGY')[0].strip(),
            log_sha256=hashlib.sha256(log.encode()).hexdigest())
        (ROOT/name/'fit_diagnostics.json').write_text(json.dumps(diag,indent=2)+'\n')
        for filename in ('fit_diagnostics.json','fit_validation.toml','prepared_sha256.toml'):
            shutil.copy2(ROOT/name/filename,evidence/f'{name}_{filename}')
    for name in ('LiCoO2','SnSe'):
        for file in (ROOT/name).glob('*'):
            if file.name.startswith(('conversion_summary','harmonic_check')):
                shutil.copy2(file,evidence/f'{name}_{file.name}')
    for filename in ('README.md','candidate_plan.json','fit_candidates.json','sources.json','benchmark_selected.jl','run_selected.py','plot_selected.py'):
        shutil.copy2(ROOT/filename,evidence/filename)
    (out/'PREPARATION.md').write_text((ROOT/'README.md').read_text().replace('(final/','('))
    hashes={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file() and p.name!='sha256.json'}
    (out/'sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    with zipfile.ZipFile(ROOT/'selected_ifc_benchmark_final.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob('*')):
            if p.is_file():z.write(p,Path('final')/p.relative_to(out))
    print(f'Archived {len(hashes)} result/evidence files')
if __name__=='__main__':main()
