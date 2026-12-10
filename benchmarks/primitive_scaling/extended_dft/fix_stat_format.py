"""Preserve failed attempts; correct the integer step field in new fit inputs."""
from pathlib import Path
import shutil,numpy as np,tomllib,json,hashlib
ROOT=Path(__file__).resolve().parent
for name in ['LiYS2','Li4NCl']:
    src=ROOT/name/'fit/initial';dest=src.parent/'integer_stat'
    assert tomllib.loads((src/'fit.toml').read_text())['status']=='failed'
    dest.mkdir(exist_ok=False)
    for p in src.glob('infile.*'):shutil.copy2(p,dest/p.name)
    stat=np.loadtxt(dest/'infile.stat')
    np.savetxt(dest/'infile.stat',stat,fmt=['%d']+['%.16e']*12)
    (dest/'input_manifest.json').write_text(json.dumps(dict(
        reason='Fortran requires an integer first column in infile.stat; initial attempt did not reach regression.',
        sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in dest.glob('infile.*')}),indent=2)+'\n')
