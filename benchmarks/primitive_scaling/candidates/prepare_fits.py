"""Create working input folders and recipes; do not execute TDEP."""
from pathlib import Path
import json,shutil
ROOT=Path(__file__).resolve().parent
def main():
    recipes=json.loads((ROOT/'fit_candidates.json').read_text())
    for name,spec in recipes.items():
        base=ROOT/name;dest=base/'fit/initial';dest.mkdir(parents=True,exist_ok=True)
        source=base/spec['input_subdir']
        missing=[]
        for filename in ('infile.ucposcar','infile.ssposcar','infile.positions','infile.forces','infile.stat','infile.meta'):
            src=source/filename;out=dest/filename
            if not src.exists(): missing.append(filename);continue
            if filename=='infile.meta':
                lines=src.read_text().splitlines()
                lines[3]=f"{spec['temperature_K']} # working-copy temperature; see fit_recipe.json"
                out.write_text('\n'.join(lines)+'\n')
            elif not out.exists(): out.symlink_to(src)
        recipe=dict(spec,case=name,status='prepared_not_run' if not missing else 'requires_generated_data',
            missing_inputs=missing,acceptance=['Check rank and sample sufficiency; refit with more frames if needed',
            'No negative/non-Gamma skipped modes on 15^3 grid','Check acoustic sum residuals and nonzero IFC3/IFC4',
            'Small-grid F1/F2 reference parity before full benchmark'])
        (dest/'fit_recipe.json').write_text(json.dumps(recipe,indent=2)+'\n')
        print(name,recipe['status'])
if __name__=='__main__': main()
