from pathlib import Path
from collections import Counter,defaultdict
import json
import numpy as np
from ase.db import connect
root=Path(__file__).resolve().parent/'CsPbBr3'
groups=defaultdict(list)
for row in connect(root/'raw/CsPbBr3-CX.db').select():
    key=(len(row.numbers),tuple(np.round(np.array(row.cell).ravel(),6)))
    groups[key].append(dict(id=row.id,filename=row.filename))
report=[dict(atoms=k[0],cell_A=np.array(k[1]).reshape(3,3).tolist(),count=len(rows),examples=rows[:3]) for k,rows in groups.items()]
report.sort(key=lambda x:x['count'],reverse=True)
(root/'database_groups.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report[:8],indent=2))
