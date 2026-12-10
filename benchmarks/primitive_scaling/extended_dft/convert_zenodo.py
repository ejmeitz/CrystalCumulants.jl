"""Convert published Phonopy/FourPhonon IFC2-4 without fitting or truncation.

IFC2 uses Phonopy's supercell ordering and equally shares degenerate shortest
images. IFC3/4 already contain explicit Cartesian cell translations in angstrom;
retain every stored block and its full Cartesian derivative (no factorials).
"""
from pathlib import Path
from itertools import combinations, permutations
import hashlib, json, sys, time
import numpy as np
import spglib
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.file_IO import parse_FORCE_CONSTANTS
from ase import Atoms
from ase.io import write

ROOT=Path(__file__).resolve().parent
NAMES={2:'infile.forceconstant',3:'infile.forceconstant_thirdorder',4:'infile.forceconstant_fourthorder'}

def parse_high(path,order,cell,natoms):
    lines=iter(s.strip() for s in path.read_text().splitlines() if s.strip())
    count=int(next(lines)); blocks={}; max_image_error=0.
    for sequence in range(1,count+1):
        assert int(next(lines))==sequence
        cart=np.array([[float(x) for x in next(lines).split()] for _ in range(order-1)])
        frac=cart@np.linalg.inv(cell); image=np.rint(frac).astype(int)
        max_image_error=max(max_image_error,float(np.max(np.abs(frac-image))))
        assert np.allclose(frac,image,atol=1e-7,rtol=0),'Nonintegral cell translation'
        ids=tuple(int(x)-1 for x in next(lines).split())
        assert len(ids)==order and all(0<=i<natoms for i in ids)
        images=((0,0,0),)+tuple(map(tuple,image.tolist()))
        tensor=np.full((3,)*order,np.nan); seen=set()
        for _ in range(3**order):
            row=next(lines).split(); ix=tuple(int(x)-1 for x in row[:-1])
            assert len(ix)==order and ix not in seen
            seen.add(ix);tensor[ix]=float(row[-1])
        assert np.isfinite(tensor).all()
        key=(ids,images); assert key not in blocks
        blocks[key]=tensor
    assert next(lines,None) is None
    return blocks,max_image_error

def harmonic_blocks(ph,fc):
    prim=ph.primitive; frac=prim.scaled_positions
    vectors,mults=prim.get_smallest_vectors(); blocks={}
    for a,i in enumerate(prim.p2s_map):
        for j in range(len(ph.supercell)):
            b=prim.p2p_map[prim.s2p_map[j]]
            count,address=mults[j,a]
            for v in vectors[address:address+count]:
                r=v-frac[b]+frac[a]; image=np.rint(r).astype(int)
                assert np.allclose(r,image,atol=1e-7,rtol=0)
                key=((a,b),((0,0,0),tuple(image.tolist())))
                assert key not in blocks
                blocks[key]=fc[i,j]/count
    return blocks

def write_tdep(path,prim,blocks,order):
    groups=[[] for _ in prim]; cutoff=0.
    frac=prim.get_scaled_positions()
    for (ids,images),tensor in sorted(blocks.items()):
        groups[ids[0]].append((ids,images,tensor))
        pos=(frac[list(ids)]+np.array(images))@prim.cell.array
        cutoff=max(cutoff,max(np.linalg.norm(pos[i]-pos[j]) for i,j in combinations(range(order),2)))
    with path.open('w') as f:
        f.write(f'{len(prim)}\n{cutoff+1e-8:.16g}\n')
        for group in groups:
            f.write(f'{len(group)}\n')
            for ids,images,tensor in group:
                if order==2:
                    f.write(f'{ids[1]+1}\n'+' '.join(map(str,images[1]))+'\n')
                else:
                    f.write(''.join(f'{i+1}\n' for i in ids))
                    f.write(''.join(' '.join(map(str,r))+'\n' for r in images))
                for row in tensor.reshape(-1,3):
                    f.write(' '.join(f'{x:.17e}' for x in row)+'\n')
        if order==2:f.write('0 # nonpolar, as in published source\n')
    return cutoff

def symmetry_diagnostics(blocks,order):
    scale=max(np.max(np.abs(t)) for t in blocks.values()); error=0.;missing=0
    # Adjacent transpositions generate all permutations; check all stored blocks.
    for (ids,images),tensor in blocks.items():
        for k in range(order-1):
            perm=list(range(order));perm[k],perm[k+1]=perm[k+1],perm[k]
            r=np.array(images)[perm];r-=r[0].copy()
            key=(tuple(ids[i] for i in perm),tuple(map(tuple,r.tolist())))
            other=blocks.get(key)
            if other is None:
                if np.max(np.abs(tensor))>1e-10:missing+=1
            else:error=max(error,float(np.max(np.abs(other-tensor.transpose(perm)))))
    sums={}
    for (ids,images),tensor in blocks.items():
        key=(ids[:-1],images[:-1])
        if key not in sums:sums[key]=np.zeros_like(tensor)
        sums[key]+=tensor
    asr=max(float(np.max(np.abs(t))) for t in sums.values())
    return dict(max_abs_coefficient=float(scale),permutation_max_abs_error=error,
                permutation_relative_error=error/scale,missing_nonzero_permutations=missing,
                acoustic_sum_max_abs=asr,acoustic_sum_relative=asr/scale)

def check_harmonic_mapping(ph,blocks):
    qs=np.array([[0,0,0],[.137,.219,.311],[.25,0,.5],[.499,.151,.025]])
    ph.run_qpoints(qs,with_dynamical_matrices=True)
    native=ph.qpoints.dynamical_matrices; prim=ph.primitive
    frac=prim.scaled_positions; masses=prim.masses; maxerr=0.
    eigs=[]
    for q,expected in zip(qs,native):
        matrix=np.zeros(expected.shape,complex)
        for (ids,images),t in blocks.items():
            a,b=ids;r=np.array(images[1])+frac[b]-frac[a]
            matrix[3*a:3*a+3,3*b:3*b+3]+=t*np.exp(2j*np.pi*q@r)/np.sqrt(masses[a]*masses[b])
        hermitian=(matrix+matrix.conj().T)/2
        err=float(np.max(np.abs(hermitian-expected)));maxerr=max(maxerr,err)
        assert np.allclose(hermitian,expected,atol=1e-10,rtol=1e-9),(q,err)
        eigs.append(np.linalg.eigvalsh(expected).tolist())
    return dict(qpoints=qs.tolist(),max_dynamical_matrix_error=maxerr,eigenvalues_eV_A2_amu=eigs)

def main(name):
    start=time.monotonic(); base=ROOT/name;raw=base/'zenodo_raw'
    p,=raw.glob('POSCAR*'); unit=read_vasp(p)
    sc=np.loadtxt(raw/'sc.txt',dtype=int)
    ph=Phonopy(unit,sc,primitive_matrix=np.eye(3),calculator='vasp',lang='C')
    prim=ph.primitive
    assert np.allclose(unit.cell,prim.cell) and unit.symbols==prim.symbols
    assert np.allclose(unit.scaled_positions,prim.scaled_positions)
    reduced=spglib.find_primitive((unit.cell,unit.scaled_positions,unit.numbers))
    assert len(reduced[1])==len(unit),'Input is not primitive'
    fc=parse_FORCE_CONSTANTS(filename=raw/'FORCE_CONSTANTS_2ND')
    assert fc.shape==(len(ph.supercell),len(ph.supercell),3,3)
    ph.force_constants=fc
    blocks={2:harmonic_blocks(ph,fc)};image_errors={}
    for order,suffix in [(3,'3RD'),(4,'4TH')]:
        blocks[order],image_errors[order]=parse_high(raw/f'FORCE_CONSTANTS_{suffix}',order,unit.cell,len(unit))
    mapping=check_harmonic_mapping(ph,blocks[2])
    checks={order:symmetry_diagnostics(b,order) for order,b in blocks.items()}
    assert all(v['max_abs_coefficient']>0 for v in checks.values())
    assert all(v['missing_nonzero_permutations']==0 for v in checks.values()),checks
    assert all(v['permutation_relative_error']<1e-7 for v in checks.values()),checks
    atoms=Atoms(symbols=unit.symbols,cell=unit.cell,scaled_positions=unit.scaled_positions,pbc=True)
    out=base/'prepared';out.mkdir(exist_ok=True)
    write(out/'infile.ucposcar',atoms,format='vasp',direct=True,sort=False)
    cutoffs={order:write_tdep(out/NAMES[order],atoms,b,order) for order,b in blocks.items()}
    # Deterministic coefficient probes independently checked by Julia's reader.
    probes=[]
    for order,b in blocks.items():
        keys=list(b)
        for ix in np.linspace(0,len(keys)-1,min(24,len(keys)),dtype=int):
            key=keys[ix];tensor=b[key];component=np.unravel_index(np.argmax(np.abs(tensor)),tensor.shape)
            probes.append(' '.join(map(str,[order,*[i+1 for i in key[0]],*[x for r in key[1] for x in r],*[i+1 for i in component],float(tensor[component]) ])))
    (base/'coefficient_probes.txt').write_text('\n'.join(probes)+'\n')
    sg=spglib.get_symmetry_dataset((unit.cell,unit.scaled_positions,unit.numbers))
    report=dict(case=name,status='converted_pending_Julia_validation',n_primitive=len(unit),
        space_group=int(sg.number),supercell_atoms=len(ph.supercell),supercell_matrix=sc.tolist(),
        interaction_blocks={o:len(b) for o,b in blocks.items()},cutoffs_A=cutoffs,
        coefficient_diagnostics=checks,harmonic_mapping_check=mapping,translation_errors=image_errors,
        harmonic_source='Bare HA FORCE_CONSTANTS_2ND; SCPH not used',units='eV/angstrom^order',
        source='https://doi.org/10.5281/zenodo.17247230',elapsed_seconds=time.monotonic()-start,
        prepared_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()})
    (base/'conversion.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:main(name)
