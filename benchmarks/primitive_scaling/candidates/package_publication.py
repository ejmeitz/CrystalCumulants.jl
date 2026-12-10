"""Build the curated publication package; preserve the historical campaign."""
from pathlib import Path
import hashlib, json, shutil, zipfile
ROOT = Path(__file__).resolve().parent
PUBLICATION = ROOT/'publication'
def main():
    summary = json.loads((PUBLICATION/'summary.json').read_text())
    cases = summary['cases']
    assert len(cases) == 8 and 'LJ_Ar_conventional' not in cases
    evidence = PUBLICATION/'evidence'; evidence.mkdir(exist_ok=True)
    original = ROOT/'final'
    audit = json.loads((original/'audit.json').read_text())
    audit['cases'] = [r for r in audit['cases'] if r['case'] in cases]
    assert len(audit['cases']) == 8 and all(r['passed'] for r in audit['cases'])
    audit['scope'] = 'Eight primitive-cell publication cases; historical conventional LJ excluded.'
    (evidence/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    for name in cases:
        src = original/f'{name}.toml'
        assert (PUBLICATION/'data'/src.name).read_bytes() == src.read_bytes()
        shutil.copy2(original/'evidence'/f'{name}_idle.json', evidence/f'{name}_idle.json')
    for filename in ('hardware.json','MgO_fit_diagnostics.json','MgO_fit_validation.toml',
                     'beta_Zr_fit_diagnostics.json','beta_Zr_fit_validation.toml',
                     'LiCoO2_conversion_summary.toml','LiCoO2_harmonic_check.toml',
                     'SnSe_conversion_summary.json','SnSe_harmonic_check.toml','sources.json'):
        shutil.copy2(original/'evidence'/filename, evidence/filename)
    software = summary['software']
    (PUBLICATION/'requirements.lock.txt').write_text(
        f"# Rendered with Python {software['python']}\nnumpy=={software['numpy']}\nmatplotlib=={software['matplotlib']}\n")
    files = sorted(p for p in PUBLICATION.rglob('*') if p.is_file() and p.name!='sha256.json' and '__pycache__' not in p.parts)
    hashes = {p.relative_to(PUBLICATION).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (PUBLICATION/'sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    with zipfile.ZipFile(ROOT/'primitive_scaling_publication.zip','w',zipfile.ZIP_DEFLATED) as archive:
        for p in files+[PUBLICATION/'sha256.json']:
            archive.write(p,Path('publication')/p.relative_to(PUBLICATION))
    print(f'Packaged {len(files)} files plus manifest; eight materials, original data unchanged.')
if __name__=='__main__': main()
