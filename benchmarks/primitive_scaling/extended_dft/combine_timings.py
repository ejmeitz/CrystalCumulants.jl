"""Audit and combine eight historical and ten new cases without altering data."""
from pathlib import Path
import json,hashlib,shutil,subprocess,sys,tomllib,zipfile
from memory_summary import build_report
ROOT=Path(__file__).resolve().parent
NEW=['BeTe','CaF2','LiYS2','Li4NCl','Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2','Ca2NH']
OLD=['LJ_Ar_primitive','LJ_Ne_primitive','beta_Zr','SW_Si_primitive','MgO','GaN_wurtzite','LiCoO2','SnSe']
def main():
    pub=ROOT/'publication';data=pub/'data';evidence=pub/'evidence'
    data.mkdir(exist_ok=True);evidence.mkdir(exist_ok=True)
    original=ROOT.parent/'candidates/publication'
    reference_hashes=None;audit=[];documents=[]
    for name in OLD+NEW:
        src=(original/'data' if name in OLD else ROOT/'timings')/f'{name}.toml'
        d=tomllib.loads(src.read_text())
        documents.append((name,d))
        assert d['status']=='complete' and len(d['records'])==6
        assert d['atoms']==d['primitive_atoms'] and d['full_mesh']==[15]*3
        assert d['threads']==40 and d['blas_threads']==1
        assert d['spectrum']=={'negative_modes':0,'skipped_modes':3}
        assert all(r['compile_seconds']<=.001 for r in d['records'])
        if reference_hashes is None:reference_hashes=d['source_sha256']
        assert d['source_sha256']==reference_hashes
        shutil.copy2(src,data/src.name)
        assert (data/src.name).read_bytes()==src.read_bytes()
        idle_src=original/'evidence'/f'{name}_idle.json' if name in OLD else ROOT/'runs/benchmark'/name/'idle_check.json'
        idle=json.loads(idle_src.read_text());assert idle['idle_fraction']>=.99 and not idle['gpu_compute_processes']
        shutil.copy2(idle_src,evidence/f'{name}_idle.json')
        if name in NEW:
            validation=tomllib.loads((ROOT/name/'validation.toml').read_text())
            assert validation['ready_for_kernel_validation'] and validation['input_sha256']==d['input_sha256']
            shutil.copy2(ROOT/name/'validation.toml',evidence/f'{name}_input_validation.toml')
        audit.append(dict(case=name,passed=True,input_file_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
            reference_checks=len(d['validation']),max_compile_seconds=max(r['compile_seconds'] for r in d['records']),
            idle_fraction=idle['idle_fraction']))
    shutil.copy2(original/'evidence/hardware.json',evidence/'hardware.json')
    input_summary=json.loads((ROOT/'final/summary.json').read_text())
    for name in NEW:
        if any(r['case']==name for r in input_summary['rows']):continue
        v=tomllib.loads((ROOT/name/'validation.toml').read_text())
        c=json.loads((ROOT/name/'conversion.json').read_text())
        input_summary['rows'].append(dict(case=name,n_primitive=v['n_primitive'],n_ibz=v['n_ibz'],
            source='published IFCs',ready_for_kernel_validation=v['ready_for_kernel_validation'],
            negative_modes=v['negative_modes'],skipped_modes=v['skipped_modes'],
            interaction_blocks=v['interaction_blocks'],max_cluster_diameter_A=c['cutoffs_A']))
    (evidence/'extended_input_summary.json').write_text(json.dumps(input_summary,indent=2)+'\n')
    (evidence/'audit.json').write_text(json.dumps(dict(cases=audit,source_sha256=reference_hashes),indent=2)+'\n')
    subprocess.run([sys.executable,str(pub/'plot.py')],check=True)
    subprocess.run([sys.executable,str(pub/'plot.py'),'--runtime-only'],check=True)
    summary=json.loads((pub/'summary.json').read_text());sw=summary['software']
    memory=build_report(documents)
    (pub/'memory_summary.json').write_text(json.dumps(memory,indent=2)+'\n')
    lines=['# Peak process memory','',memory['interpretation'],'',
           '| Material | Primitive atoms | Peak resident memory (GB) |',
           '|---|---:|---:|']
    lines.extend(f"| {r['case']} | {r['n_primitive']} | {r['peak_process_rss_GiB']*2**30/1e9:.3f} |" for r in memory['rows'])
    lines+=['',memory['allocations_note'],'']
    (pub/'memory_summary.md').write_text('\n'.join(lines))
    (pub/'requirements.lock.txt').write_text(f"# Python {sw['python']}\nnumpy=={sw['numpy']}\nmatplotlib=={sw['matplotlib']}\n")
    paths=[p for p in sorted(pub.rglob('*')) if p.is_file() and p.name!='sha256.json' and '__pycache__' not in p.parts]
    manifest={p.relative_to(pub).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (pub/'sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with zipfile.ZipFile(ROOT/'combined_benchmark_publication.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in paths+[pub/'sha256.json']:z.write(p,Path('publication')/p.relative_to(pub))
    print(f'Combined {len(OLD)+len(NEW)} cases, original measurements preserved',flush=True)
if __name__=='__main__':main()
