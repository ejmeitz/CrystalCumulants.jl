from pathlib import Path
import json
from ase.io import read
from inspect_sources import geometry
folder=Path(__file__).resolve().parent/'LiCoO2'
result=geometry(read(folder/'prepared/infile.ucposcar',format='vasp'))
(folder/'inspection.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
