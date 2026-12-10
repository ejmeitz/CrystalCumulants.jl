"""Evaluate fitted TDEP IFCs on withheld original DFT forces and stage inputs."""
from pathlib import Path
import json,sys,shutil,math,tomllib,hashlib,re
import numpy as np
from ase.io import read
from convert_zenodo import symmetry_diagnostics
ROOT=Path(__file__).resolve().parent

def parse(path,order):
    rows=iter(s.strip().split('#')[0] for s in path.read_text().splitlines() if s.strip())
    nat=int(next(rows).split()[0]);header=float(next(rows).split()[0]);blocks={}
    def image():
        r=np.array([float(s) for s in next(rows).split()[:3]]);ir=np.rint(r).astype(int)
        assert np.allclose(r,ir,atol=1e-7,rtol=0)
        return tuple(ir.tolist())
    for a in range(nat):
        for _ in range(int(next(rows).split()[0])):
            if order==2:ids=(a,int(next(rows).split()[0])-1);images=((0,0,0),image())
            else:
                ids=tuple(int(next(rows).split()[0])-1 for _ in range(order))
                images=tuple(image() for _ in range(order));assert ids[0]==a
            tensor=np.array([[float(s) for s in next(rows).split()[:3]] for _ in range(3**(order-1))]).reshape((3,)*order)
            key=(ids,images);assert key not in blocks;blocks[key]=tensor
    if order==2:assert int(next(rows).split()[0])==0
    assert next(rows,None) is None
    return blocks,header

def predict(atoms,sc,blocks,u):
    frac=atoms.get_scaled_positions();inv=np.linalg.inv(sc.cell.array)
    sx=sc.get_scaled_positions()%1
    cache={}
    def locate(pos,z):
        x=(pos@inv)%1;key=(z,*np.round(x,9))
        if key not in cache:
            d=sx-x;d-=np.rint(d)
            matches=np.where((sc.numbers==z)&(np.linalg.norm(d@sc.cell.array,axis=1)<1e-6))[0]
            assert len(matches)==1;cache[key]=int(matches[0])
        return cache[key]
    grouped={n:[[] for _ in atoms] for n in blocks}
    for n,b in blocks.items():
        for (ids,images),t in b.items():grouped[n][ids[0]].append((ids,images,t))
    out=np.zeros_like(u);order_predictions={}
    for n in blocks:
        term=np.zeros_like(u)
        for a,pos in enumerate(sc.positions):
            r=pos@np.linalg.inv(atoms.cell.array);delta=r-frac;shift=np.rint(delta)
            matches=np.where((atoms.numbers==sc.numbers[a])&(np.linalg.norm((delta-shift)@atoms.cell.array,axis=1)<1e-6))[0]
            assert len(matches)==1;p=int(matches[0]);origin=shift[p]
            indices=[];tensors=[]
            for ids,images,t in grouped[n][p]:
                mapped=[locate((frac[b]+im+origin)@atoms.cell.array,atoms.numbers[b]) for b,im in zip(ids,images)]
                assert mapped[0]==a
                indices.append(mapped);tensors.append(t)
            ix=np.array(indices);t=np.array(tensors)
            args=[t]+[u[:,ix[:,k],:] for k in range(1,n)]
            eq={2:'bij,tbj->ti',3:'bijk,tbj,tbk->ti',4:'bijkl,tbj,tbk,tbl->ti'}[n]
            term[:,a,:]=-np.einsum(eq,*args,optimize=True)/math.factorial(n-1)
        out+=term;order_predictions[n]=out.copy()
    return order_predictions

def main(name):
    base=ROOT/name;folder=base/'fit/integer_stat'
    if not folder.exists():folder=base/'fit/initial'
    meta=tomllib.loads((folder/'fit.toml').read_text());assert meta['status']=='fit_completed_pending_validation'
    atoms=read(folder/'infile.ucposcar',format='vasp');sc=read(folder/'infile.ssposcar',format='vasp')
    blocks={};headers={}
    files={2:'outfile.forceconstant',3:'outfile.forceconstant_thirdorder',4:'outfile.forceconstant_fourthorder'}
    for n,f in files.items():blocks[n],headers[n]=parse(folder/f,n)
    arrays=np.load(base/'training_arrays.npz');hold=arrays['holdout_indices'];u=arrays['displacements'][hold]
    target=arrays['forces'][hold]
    predicted=predict(atoms,sc,blocks,u)
    metrics={n:dict(component_rmse_eV_A=float(np.sqrt(np.mean((f-target)**2))),
                   relative_rmse=float(np.sqrt(np.sum((f-target)**2)/np.sum(target**2))),
                   r_squared=float(1-np.sum((f-target)**2)/np.sum((target-target.mean(axis=(0,1)))**2))) for n,f in predicted.items()}
    diagnostics={n:symmetry_diagnostics(b,n) for n,b in blocks.items()}
    actual_cutoffs={}
    for n,b in blocks.items():
        max_distance=0.
        for (ids,images) in b:
            positions=(atoms.get_scaled_positions()[list(ids)]+np.array(images))@atoms.cell.array
            max_distance=max(max_distance,float(np.max(np.linalg.norm(positions[:,None,:]-positions[None,:,:],axis=-1))))
        actual_cutoffs[n]=max_distance
    log=(folder/'extract_forceconstants.log').read_text()
    prepared=base/'prepared';prepared.mkdir(exist_ok=True)
    shutil.copy2(folder/'infile.ucposcar',prepared/'infile.ucposcar')
    for n,f in files.items():shutil.copy2(folder/f,prepared/f.replace('outfile.','infile.'))
    probes=[]
    for n,b in blocks.items():
        keys=list(b)
        for ix in np.linspace(0,len(keys)-1,min(24,len(keys)),dtype=int):
            key=keys[ix];tensor=b[key];comp=np.unravel_index(np.argmax(np.abs(tensor)),tensor.shape)
            probes.append(' '.join(map(str,[n,*[i+1 for i in key[0]],*[x for r in key[1] for x in r],*[i+1 for i in comp],float(tensor[comp])])))
    (base/'coefficient_probes.txt').write_text('\n'.join(probes)+'\n')
    counts={n:len((folder/f'outfile.irrifc_{label}order').read_text().splitlines()) for n,label in [(2,'second'),(3,'third'),(4,'fourth')]}
    cumulative={int(n):int(c) for n,c in re.findall(r'number of FC up (\d)\. order:\s+(\d+)',log)}
    result=dict(case=name,fit=meta,holdout_snapshots=len(hold),holdout_metrics=metrics,
        interaction_blocks={n:len(b) for n,b in blocks.items()},coefficient_diagnostics=diagnostics,
        actual_max_cluster_diameter_A=actual_cutoffs,
        irreducible_output_rows=counts,cumulative_fit_parameters=cumulative,
        force_equations=int(re.search(r'total number of equations:\s+(\d+)',log)[1]),
        rank_note='TDEP solver completed. Explicit numerical design-matrix rank and condition number not reported; row counts alone do not establish rank.',
        force_diagnostics=log[log.index(' FORCES (eV/A):'):].split(' BASELINE')[0],
        input_scope='DFT random-displacement, short-range force-only timing fit; no physical cutoff convergence claimed.',
        prepared_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in prepared.iterdir()})
    (base/'fit_diagnostics.json').write_text(json.dumps(result,indent=2)+'\n')
    print(name,json.dumps(result,indent=2),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:main(name)
