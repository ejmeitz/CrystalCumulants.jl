"""Convert original VASP random displacement snapshots to TDEP input.

Preserve YAML atom ordering and Cartesian frame. Reserve every tenth snapshot
for validation. Temperature/time/kinetic/stress entries are documented placeholders
for force-only regression, not an MD trajectory or a finite-temperature fit.
"""
from pathlib import Path
from itertools import product
import hashlib,json,sys
import numpy as np
import yaml,spglib
from ase import Atoms
from ase.io import write
ROOT=Path(__file__).resolve().parent

def atoms(d):
    return Atoms(symbols=[p['symbol'] for p in d['points']],cell=d['lattice'],
        scaled_positions=[p['coordinates'] for p in d['points']],pbc=True)

def main(name):
    base=ROOT/name;source=base/'raw/phonopy_training_dataset.yaml'
    doc=yaml.load(source.read_text(),Loader=yaml.CSafeLoader)
    prim=atoms(doc['primitive_cell']);sc=atoms(doc['supercell']);unit=atoms(doc['unit_cell'])
    spec=json.loads((ROOT/'sources.json').read_text())[name]
    assert len(prim)==spec['n_primitive']
    reduced=spglib.find_primitive((prim.cell.array,prim.get_scaled_positions(),prim.numbers))
    assert len(reduced[1])==len(prim)
    assert np.allclose(sc.cell.array,np.array(doc['supercell_matrix']).T@unit.cell.array)
    ds=doc['dataset'];u=np.array(ds['displacements']);f=np.array(ds['forces'])
    e=np.array(ds['supercell_energies'])
    assert u.shape==f.shape and u.shape[1:]==(len(sc),3) and len(e)==len(u)
    assert all(np.isfinite(a).all() for a in (u,f,e))
    # Establish an unambiguous same-species primitive mapping for every SC atom.
    pfrac=prim.get_scaled_positions();sfrac=sc.positions@np.linalg.inv(prim.cell.array)
    for z,x in zip(sc.numbers,sfrac):
        d=x-pfrac;d-=np.rint(d)
        assert np.count_nonzero((prim.numbers==z)&(np.linalg.norm(d@prim.cell.array,axis=1)<1e-6))==1
    shifts=np.array(list(product(range(-4,5),repeat=3)))
    distances=[]
    for a in range(len(prim)):
        for b in range(len(prim)):
            r=(shifts+pfrac[b]-pfrac[a])@prim.cell.array
            distances.extend(np.linalg.norm(r,axis=1).tolist())
    shells=[]
    for d in sorted(x for x in distances if 1e-6<x<5.5):
        if not shells or abs(d-shells[-1])>1e-3:shells.append(d)
    inradius=min(np.linalg.norm(s@sc.cell.array) for s in shifts if np.any(s))/2
    train=np.array([i for i in range(len(u)) if i%10!=9]);hold=np.array([i for i in range(len(u)) if i%10==9])
    assert len(hold)>=5
    out=base/'fit/initial';out.mkdir(parents=True,exist_ok=True)
    assert not (out/'fit.toml').exists(),'Do not overwrite an existing fit'
    write(out/'infile.ucposcar',prim,format='vasp',direct=True,sort=False)
    write(out/'infile.ssposcar',sc,format='vasp',direct=True,sort=False)
    inv=np.linalg.inv(sc.cell.array)
    positions=(sc.positions[None,:,:]+u[train])@inv
    # Reconstruct displacements after the coordinate conversion.
    assert np.max(np.abs(positions@sc.cell.array-sc.positions-u[train]))<1e-12
    np.savetxt(out/'infile.positions',(positions%1).reshape(-1,3),fmt='%.16e')
    np.savetxt(out/'infile.forces',f[train].reshape(-1,3),fmt='%.16e')
    (out/'infile.meta').write_text(f'{len(sc)}\n{len(train)}\n1.0\n300.0\n')
    stat=np.zeros((len(train),13));stat[:,0]=np.arange(len(train));stat[:,1]=np.arange(len(train))
    stat[:,2]=e[train];stat[:,3]=e[train];stat[:,5]=300.
    np.savetxt(out/'infile.stat',stat,fmt=['%d']+['%.16e']*12)
    np.savez_compressed(base/'training_arrays.npz',displacements=u,forces=f,energies=e,
        training_indices=train,holdout_indices=hold,cell=sc.cell.array,positions=sc.positions,numbers=sc.numbers)
    rc3,rc4=(4.1,3.2) if name in ('LiYS2','KTaO3') else (3.4,2.9)
    assert rc4<inradius and rc3<inradius
    report=dict(case=name,n_primitive=len(prim),n_supercell=len(sc),n_snapshots=len(u),
        training_snapshots=len(train),holdout_snapshots=len(hold),training_indices_0based=train.tolist(),
        holdout_indices_0based=hold.tolist(),force_equations=3*len(sc)*len(train),
        force_units='eV/angstrom',displacement_units='angstrom',energy_units='eV',
        unit_basis='VASP/PBEsol source description; phonopy VASP convention',
        neighbor_shells_A=shells,supercell_inradius_A=inradius,
        cutoffs_A=[100.,rc3,rc4],mpi_ranks=8,
        displacement_norm_quantiles_A=np.quantile(np.linalg.norm(u,axis=-1),[0,.25,.5,.75,1]).tolist(),
        force_component_rms=float(np.sqrt(np.mean(f*f))),max_net_force_per_atom=float(np.max(np.linalg.norm(f.mean(axis=1),axis=1))),
        note='Random DFT snapshots, not MD. Force-only fit; no NAC. Meta/stat time, T, kinetic energy and stresses are placeholders. Energies are original DFT values.',
        yaml_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        status='prepared_for_fit',input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir()})
    (base/'preparation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(name, json.dumps({k:report[k] for k in ['n_primitive','n_supercell','training_snapshots','force_equations','neighbor_shells_A','supercell_inradius_A','cutoffs_A']}),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:main(name)
