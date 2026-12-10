"""Create a curated handoff separately from raw downloads and fitting runs."""
from pathlib import Path
import json,tomllib,shutil,hashlib,zipfile,sys
ROOT=Path(__file__).resolve().parent
CASES=['BeTe','CaF2','LiYS2','KTaO3','Li4NCl','Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2']
def main():
    out=ROOT/'final';out.mkdir(exist_ok=True);rows=[]
    for name in CASES:
        base=ROOT/name
        validation=tomllib.loads((base/'validation.toml').read_text())
        converted=(base/'conversion.json').exists()
        diag=json.loads((base/('conversion.json' if converted else 'fit_diagnostics.json')).read_text())
        row=dict(case=name,n_primitive=validation['n_primitive'],n_ibz=validation['n_ibz'],
            source='published IFCs' if converted else 'new fit to original DFT forces',
            ready_for_kernel_validation=validation['ready_for_kernel_validation'],
            negative_modes=validation['negative_modes'],skipped_modes=validation['skipped_modes'],
            interaction_blocks=validation['interaction_blocks'],
            max_cluster_diameter_A=diag.get('cutoffs_A',diag.get('actual_max_cluster_diameter_A')))
        if not converted:
            row.update(fit_seconds=diag['fit']['elapsed_seconds'],mpi_ranks=diag['fit']['mpi_ranks'],
                requested_cutoffs_A=diag['fit']['cutoffs_A'],holdout=diag['holdout_metrics']['4'],
                parameters=diag['cumulative_fit_parameters'],force_equations=diag['force_equations'])
        dest=out/name;dest.mkdir(exist_ok=True)
        for p in (base/'prepared').iterdir():
            assert hashlib.sha256(p.read_bytes()).hexdigest()==validation['input_sha256'][p.name]
            if validation['ready_for_kernel_validation']:
                (dest/'prepared').mkdir(exist_ok=True);shutil.copy2(p,dest/'prepared'/p.name)
        for fn in ['validation.toml','conversion.json','fit_diagnostics.json','preparation.json','coefficient_probes.txt']:
            if (base/fn).exists():shutil.copy2(base/fn,dest/fn)
        if (base/'raw/provenance.json').exists():shutil.copy2(base/'raw/provenance.json',dest/'provenance.json')
        rows.append(row)
    report=dict(scope='Prepared IFC inputs only; no new F1/F2 benchmark timings',full_mesh=[15,15,15],
        validation='Primitive counts, coefficient probes, permutation and translational checks, full-grid harmonic spectra; held-out DFT forces for new fits.',
        caveats=['New fits use initial short-range cutoffs, not converged material free energies.',
                 'TDEP numerical rank/conditioning is not printed; overdetermination is not a numerical rank test.',
                 'No temperature interpretation of random-displacement fit; 300 K in infile.meta is an input placeholder.',
                 'F1/F2 reference parity and warmed timing runs are a subsequent stage.'],rows=rows)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    table=['# Additional DFT IFC inputs','',report['scope']+'.','',
           '| Material | Primitive atoms | N_IBZ | IFC3 blocks | IFC4 blocks | Spectrum ready |',
           '|---|---:|---:|---:|---:|---|']
    for r in rows:
        table.append(f"| {r['case']} | {r['n_primitive']} | {r['n_ibz']} | {r['interaction_blocks'][1]} | {r['interaction_blocks'][2]} | {r['ready_for_kernel_validation']} |")
    table+=['','See summary.json for cutoffs, held-out errors, fit times and limitations.',
            'Source data, scripts and complete fitting logs are one level above, in extended_dft/.','']
    (out/'README.md').write_text('\n'.join(table))
    shutil.copy2(ROOT/'zenodo/extraction.json',out/'archive_extraction.json')
    shutil.copy2(ROOT/'sources.json',out/'sources.json')
    hashes={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.rglob('*')) if p.is_file() and p.name!='sha256.json'}
    (out/'sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    archive=ROOT/'extended_ifc_inputs.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob('*')):
            if p.is_file():z.write(p,Path('final')/p.relative_to(out))
    print(json.dumps(rows,indent=2),flush=True)
    print(archive,archive.stat().st_size,'bytes',flush=True)
def verify_and_extract():
    with zipfile.ZipFile(ROOT/'extended_ifc_inputs.zip') as z:
        expected=json.loads(z.read('final/sha256.json'))
        assert set(z.namelist())=={'final/'+p for p in expected}|{'final/sha256.json'}
        for name,digest in expected.items():
            assert hashlib.sha256(z.read('final/'+name)).hexdigest()==digest,name
        for name in z.namelist():
            path=(ROOT/name).resolve()
            assert path.is_relative_to((ROOT/'final').resolve())
            data=z.read(name)
            if path.exists():assert path.read_bytes()==data
            else:path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
        print('Verified and extracted',len(expected),'files')
if __name__=='__main__':
    if '--verify-extract' in sys.argv:verify_and_extract()
    else:main()
