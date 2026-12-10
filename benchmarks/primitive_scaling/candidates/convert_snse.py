"""Export SnSe model derivatives of orders 2–4 as sparse native TDEP files.

Uses hiPhive orientation tensors and explicit lattice images; no fitting,
dense fourth-order array, or change to the published coefficients.
"""
from pathlib import Path
from itertools import permutations,combinations
import copy,json
import numpy as np
from ase.io import write
from hiphive import ForceConstantPotential
ROOT=Path(__file__).resolve().parent/'SnSe'

def write_tdep(path,prim,blocks,order):
    groups=[[] for _ in prim]
    cutoff=0.
    frac=prim.get_scaled_positions()
    for key,tensor in sorted(blocks.items()):
        ids,images=key
        groups[ids[0]].append((ids,images,tensor))
        positions=np.array([frac[i]+np.array(image) for i,image in zip(ids,images)])@prim.cell.array
        cutoff=max(cutoff,max(np.linalg.norm(positions[i]-positions[j]) for i,j in combinations(range(order),2)))
    with path.open('w') as out:
        out.write(f'{len(prim)}\n{cutoff+1e-8:.15g}\n')
        for group in groups:
            out.write(f'{len(group)}\n')
            for ids,images,tensor in group:
                if order==2:
                    out.write(f'{ids[1]+1}\n')
                    out.write(' '.join(map(str,images[1]))+'\n')
                else:
                    out.write(''.join(f'{i+1}\n' for i in ids))
                    out.write(''.join(' '.join(map(str,image))+'\n' for image in images))
                for row in tensor.reshape(-1,3):
                    out.write(' '.join(f'{x:.16e}' for x in row)+'\n')
        if order==2: out.write('0 # no polar correction\n')
    return cutoff

def main():
    original=ForceConstantPotential.read(str(ROOT/'raw/fcp_SnSe_new.fcp'))
    prim=original.primitive_structure
    blocks={n:{} for n in (2,3,4)}
    for orbit in original.orbits:
        n=orbit.order
        if n not in blocks: continue
        for family in orbit.orientation_families:
            # Same representative cluster used by hiPhive ForceConstantModel.
            cluster=original.cluster_list[family.cluster_indices[0]]
            sites=[original.atom_list[i] for i in cluster]
            for perm in permutations(range(n)):
                atoms=[sites[i] for i in perm]
                origin=np.array(atoms[0].offset)
                key=(tuple(a.site for a in atoms),tuple(tuple(np.array(a.offset)-origin) for a in atoms))
                tensor=family.force_constant.transpose(perm)
                if key in blocks[n]:
                    assert np.allclose(blocks[n][key],tensor,atol=1e-10,rtol=1e-9),'Inconsistent symmetry duplicate'
                else: blocks[n][key]=tensor.copy()
    # Independent check via hiPhive's supercell mapping. Restrict derivative
    # orders only; fifth/sixth derivatives do not contribute to IFC2–4 at zero displacement.
    truncated=copy.deepcopy(original)
    truncated.orbits=[o for o in truncated.orbits if o.order<=4]
    dims=np.array([2,4,4]);sc=prim.repeat(dims)
    native=truncated.get_force_constants(sc)
    primitive_coords=sc.positions@np.linalg.inv(prim.cell.array)
    mapping={}
    for index,pos in enumerate(primitive_coords):
        for site,basis in enumerate(prim.get_scaled_positions()):
            shift=np.rint(pos-basis).astype(int)
            if np.linalg.norm(pos-basis-shift)<1e-6:
                mapping[(site,tuple(shift%dims))]=index;break
        else: raise ValueError('Unmapped supercell atom')
    validation={}
    for n,values in blocks.items():
        keys=list(values)
        sample=np.linspace(0,len(keys)-1,min(64,len(keys)),dtype=int)
        max_error=0.
        for ix in sample:
            ids,images=keys[ix]
            indices=tuple(mapping[(site,tuple(np.array(image)%dims))] for site,image in zip(ids,images))
            error=np.max(np.abs(native[indices]-values[keys[ix]]))
            max_error=max(max_error,float(error))
            assert np.allclose(native[indices],values[keys[ix]],atol=1e-10,rtol=1e-9)
        validation[n]=dict(sampled_blocks=len(sample),max_absolute_error=max_error)
    out=ROOT/'prepared';out.mkdir(exist_ok=True)
    write(out/'infile.ucposcar',prim,format='vasp',direct=True,sort=False)
    names={2:'infile.forceconstant',3:'infile.forceconstant_thirdorder',4:'infile.forceconstant_fourthorder'}
    cutoffs={n:write_tdep(out/names[n],prim,blocks[n],n) for n in blocks}
    result=dict(status='converted_pending_full_grid_harmonic_check',orders=[2,3,4],
        interaction_blocks={n:len(v) for n,v in blocks.items()},cutoffs_A=cutoffs,
        native_hiphive_validation=validation,units='eV/angstrom^order',
        note='Exact model derivatives through fourth order; original model also contains fifth/sixth orders.')
    (ROOT/'conversion_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
