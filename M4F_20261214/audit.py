import json,csv,hashlib,collections,numpy as np
from pathlib import Path
d=Path(__file__).resolve().parent
cad=next(d.glob('CAD_*')); rows=[json.loads(x) for x in (cad/'events.jsonl').read_bytes().splitlines()]
op=collections.defaultdict(list)
for r in rows:op[r['op']].append(r['data'])
assert op['done']==[True] and op['exit']==[True] and not op['error']
assert len(op['part'])==21 and len(op['assembly'])==3 and len(op['hits'])==len(op['reopen'])==3
assert all(x['n']==0 for x in op['hits']) and all(x['status']==0 for x in op['regen']) and all(x['e']==0 for x in op['reopen'])
assert all(x['ok'] and x['e']==x['w']==0 for x in op['save'])
assert len(op['position'])==len(op['readback'])==77*3
for a in op['readback']:assert a['fix'] and a['file'].lower().startswith(str(cad).lower())
for r in op['item']:assert r['g']>=0
mass=[x for x in op['mass']];assert len(mass)==3 and max(x['g'] for x in mass)-min(x['g'] for x in mass)<1e-5
with (d/'cad_audit.json').open('w') as f:json.dump({'pid':op['new_process'][0],'part':len(op['part']),'assemblies':len(op['assembly']),'instances':len(op['position']),'zero_interference':all(x['n']==0 for x in op['hits']),'masses':[x['g'] for x in mass],'reopens':len(op['reopen'])},f,indent=2)
print(json.dumps(json.load((d/'cad_audit.json').open()),indent=2))


