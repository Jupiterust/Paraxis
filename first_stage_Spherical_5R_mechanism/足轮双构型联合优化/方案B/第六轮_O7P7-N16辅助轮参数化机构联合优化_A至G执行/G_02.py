from meter import *
import numpy as np
g=j('G',P/'G_endpoint.json');d=j('G',P/'D_sensitivity.json')
for t,y in g.items():
 print(t,y['E_seed']['id']);print([(k,v.get('objective'),v.get('loads'),v.get('axes12_Nm'),v.get('twelve_min_margin_Nm')) for k,v in y['checks'].items() if k.endswith('DS') or k=='F']);print('cross',[(r['id'],r['rows'][0]['gap_mm'],r['rows'][1]['gap_mm'],[p['problems'] for p in r['rows']]) for r in y['samples'] if 'rows'in r])
source=Path(j('G',P/'signed.json')['A_450端点原键重建.json']);a=j('G',source); print('sup',str(a['complete']['support'])[:700], 'cg',str(a['complete']['floating'])[:800], 'tor',a['torque'])
print('counts',[(st,sum(e.get('qty',0) for e in events() if e['stage']==st and e['event']=='reserve' and e['category'].endswith('explicit')),sum(e.get('qty',0) for e in events() if e['stage']==st and e['event']=='reserve' and e['category'].endswith('tangent')),sum(e.get('qty',0) for e in events() if e['stage']==st and e['event']=='reserve' and e['category'].endswith('static'))) for st in 'ABCDEFG'])
