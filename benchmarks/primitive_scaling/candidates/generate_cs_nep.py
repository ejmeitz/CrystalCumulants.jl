"""Generate fixed-cell force data for an explicit later CsPbBr3 timing-input fit.

Requires calorine in a separate preparation environment. No MD, relaxation, or
claim of phase stability; stable harmonic phonons are a required later gate.
"""
from pathlib import Path
import argparse,json
import numpy as np
from ase.io import read,write
ROOT=Path(__file__).resolve().parent/'CsPbBr3'
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--frames',type=int,default=512)
    parser.add_argument('--seed',type=int,default=741)
    parser.add_argument('--generate',action='store_true',help='Evaluate the NEP; otherwise only print the recipe')
    args=parser.parse_args()
    if args.frames<=0 or args.frames%2: parser.error('frames must be positive and even for paired displacements')
    recipe=dict(frames=args.frames,seed=args.seed,repeat=[2,2,3],atoms=120,
        amplitudes_A=[.02,.04,.08],paired_displacements=True,model='nep-CsPbBr3-CX.txt',
        ensemble='random fixed-cell displacements, not an equilibrated thermal ensemble')
    print(json.dumps(recipe,indent=2))
    if not args.generate: return
    from calorine.calculators import CPUNEP
    primitive=read(ROOT/'raw/CsPbBr3-CX-tetragonal-P4mbm.xyz')
    reference=primitive.repeat(recipe['repeat']);atoms=reference.copy()
    atoms.calc=CPUNEP(str(ROOT/'raw'/recipe['model']))
    out=ROOT/'generated';out.mkdir(exist_ok=True)
    write(out/'infile.ucposcar',primitive,format='vasp',direct=True,sort=False)
    write(out/'infile.ssposcar',reference,format='vasp',direct=True,sort=False)
    rng=np.random.default_rng(args.seed)
    with (out/'infile.positions').open('w') as pos, (out/'infile.forces').open('w') as forces, (out/'infile.stat').open('w') as stat:
        frame=0
        for pair in range(args.frames//2):
            sigma=recipe['amplitudes_A'][pair%3]
            displacement=rng.normal(scale=sigma,size=atoms.positions.shape)
            displacement-=displacement.mean(axis=0)
            for sign in (-1,1):
                frame+=1;atoms.positions=reference.positions+sign*displacement
                force=atoms.get_forces();energy=atoms.get_potential_energy()
                assert np.all(np.isfinite(force)) and np.isfinite(energy)
                np.savetxt(pos,atoms.get_scaled_positions(wrap=True),fmt='%.16e')
                np.savetxt(forces,force,fmt='%.16e')
                # TDEP stat layout: timestep, time, total/potential/kinetic energy,
                # temperature, pressure, six stress components. Placeholder
                # thermodynamic fields are not used in the force-only fit.
                row=[frame,float(frame),energy,energy,0.,300.,0.,0.,0.,0.,0.,0.,0.]
                stat.write(' '.join(map(str,row))+'\n')
    (out/'infile.meta').write_text(f'{len(atoms)}\n{args.frames}\n1.0\n300.0\n')
    (out/'generation_recipe.json').write_text(json.dumps(recipe,indent=2)+'\n')
if __name__=='__main__': main()
