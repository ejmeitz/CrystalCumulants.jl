"""Inventory and geometry checks only: no fitting, dynamics, or F1/F2 timing."""
from pathlib import Path
import json,collections,tarfile
import numpy as np
from ase.io import read,write
from ase.db import connect
import spglib
from hiphive import ForceConstantPotential
ROOT=Path(__file__).resolve().parent

def geometry(atoms):
    cell=(atoms.cell.array,atoms.get_scaled_positions(),atoms.numbers)
    ds=spglib.get_symmetry_dataset(cell,symprec=1e-4)
    primitive=spglib.find_primitive(cell,symprec=1e-4)
    grid=spglib.get_ir_reciprocal_mesh([15]*3,cell,is_shift=[0]*3,symprec=1e-4)
    return dict(atoms=len(atoms),primitive_atoms=len(primitive[2]),spacegroup=ds.number,
        international=ds.international,symmetry_operations=len(ds.rotations),n_ibz=len(np.unique(grid[0])),
        cell_A=atoms.cell.array.tolist(),scaled_positions=atoms.get_scaled_positions().tolist(),
        symbols=atoms.get_chemical_symbols())

def main():
    for name in ('beta_Zr','MgO'):
        folder=ROOT/name;raw=folder/'raw'
        uc=read(raw/'infile.ucposcar',format='vasp');sc=read(raw/'infile.ssposcar',format='vasp')
        meta=[line.split('#')[0].strip() for line in (raw/'infile.meta').read_text().splitlines() if line.strip()]
        n,frames=int(meta[0]),int(meta[1])
        row=geometry(uc);row.update(supercell_atoms=len(sc),frames=frames,metadata_temperature_K=float(meta[3]))
        for file in ('infile.positions','infile.forces'):
            count=sum(1 for line in (raw/file).open() if line.strip())
            assert count==n*frames,(name,file,count,n*frames)
            row[file+'_rows']=count
        assert n==len(sc)
        # First-shell geometry is for proposing fit cutoffs, not convergence.
        from ase.neighborlist import neighbor_list
        distances=neighbor_list('d',uc,6.5)
        row['neighbor_shells_A']=np.unique(np.round(distances,4)).tolist()
        (folder/'inspection.json').write_text(json.dumps(row,indent=2)+'\n')
        print(name, row['primitive_atoms'],row['spacegroup'],row['n_ibz'],frames,flush=True)
    folder=ROOT/'SnSe'
    fcp=ForceConstantPotential.read(str(folder/'raw/fcp_SnSe_new.fcp'))
    prim=fcp.primitive_structure
    row=geometry(prim)
    row['model_summary']=str(fcp)
    row['orbit_orders']=dict(collections.Counter(orbit.order for orbit in fcp.orbits))
    write(folder/'prepared/infile.ucposcar',prim,format='vasp',direct=True,sort=False)
    (folder/'inspection.json').write_text(json.dumps(row,indent=2)+'\n')
    print('SnSe',row,flush=True)
    folder=ROOT/'CsPbBr3';raw=folder/'raw'
    atoms=read(raw/'CsPbBr3-CX-tetragonal-P4mbm.xyz')
    row=geometry(atoms)
    db=connect(raw/'CsPbBr3-CX.db')
    rows=list(db.select())
    row['database_rows']=len(rows)
    row['atom_count_distribution']=dict(collections.Counter(len(x.numbers) for x in rows))
    row['db_key_names']=sorted({key for x in rows for key in x.key_value_pairs})
    row['rows_with_forces']=sum(x.forces is not None for x in rows)
    write(folder/'prepared/infile.ucposcar',atoms,format='vasp',direct=True,sort=False)
    (folder/'inspection.json').write_text(json.dumps(row,indent=2)+'\n')
    print('CsPbBr3',row,flush=True)

if __name__=='__main__': main()
