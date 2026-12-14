from pathlib import Path
import json,csv
base=Path(__file__).parent
p=base/'CAD_212334'
meshes=[json.loads((p/('C12R_'+r['part']+'.mesh.json')).read_bytes()) for r in csv.DictReader((base/'BOM.csv').open(encoding='utf-8-sig'))]
poses=[r['data'] for r in map(json.loads,(p/'events.jsonl').read_bytes().splitlines()) if r['op']=='position']
(base/'C12R.html').write_text((base/'template.html.in').read_text('utf8').replace('__MESH__',json.dumps(meshes,separators=(',',':'))).replace('__POSE__',json.dumps(poses)),encoding='utf8')
