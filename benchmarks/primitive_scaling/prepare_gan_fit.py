"""Inspect GaN neighbor shells and stage a nonpolar timing-input fit."""
from pathlib import Path
from itertools import product
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "data/external/GaN/raw"

def poscar(path):
    lines = path.read_text().splitlines()
    lattice = np.array([list(map(float, line.split())) for line in lines[2:5]]).T * float(lines[1])
    counts = list(map(int, lines[6].split()))
    frac = np.array([list(map(float, line.split()[:3])) for line in lines[8:8+sum(counts)]])
    return lattice, frac

def main():
    lattice, basis = poscar(RAW / "infile.ucposcar")
    sc, positions = poscar(RAW / "infile.ssposcar")
    shifts = np.array(list(product(range(-4,5),repeat=3)))
    ds = []
    for q in basis:
        ds.extend(np.linalg.norm((shifts + q - basis[0]) @ lattice.T,axis=1).tolist())
    shells = []
    for d in sorted(d for d in ds if 1e-5 < d < 6.1):
        if shells and abs(d-shells[-1]["distance_A"]) < 1e-3:
            shells[-1]["multiplicity"] += 1
        else:
            shells.append(dict(distance_A=d,multiplicity=1))
    translations = np.linalg.norm(shifts[np.any(shifts!=0,axis=1)] @ sc.T,axis=1)
    cutoff_notes = dict(neighbor_shells_from_Ga=shells,
        supercell_atoms=len(positions),shortest_supercell_translation_A=float(translations.min()),
        wigner_seitz_inradius_A=float(translations.min()/2),
        cell_volume_ratio=float(abs(np.linalg.det(sc)/np.linalg.det(lattice))))
    out = ROOT / "preflight/gan_cutoff_geometry.json"
    out.write_text(json.dumps(cutoff_notes,indent=2)+"\n")
    print(json.dumps(cutoff_notes,indent=2),flush=True)

if __name__ == "__main__":
    main()
