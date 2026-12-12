from meter import *
from collections import Counter
import numpy as np
s=j('G',P/'E_screen.json');p=j('G',P/'G_endpoint.json'); stat={}
for typ,w in p.items():
 for k,x in w['checks'].items():
  if k.endswith('DS'):
   y=w['checks'][k.replace('DS','IPM')];print(typ,k,max(abs(a-b) for a,b in zip(x['axes12_Nm'],y['axes12_Nm'])),x['eq_inf'],y['eq_inf'],x['ub_violation'],y['ub_violation'])
 for cc in ['C','E']:
  gs=j('G',P/f'{cc}_{typ}_geometry.json');stats=Counter(reason for r in gs for reason in set(key for point in r['rows'] for key in point['problems']));stat[cc+typ]=dict(sample=len(gs),eligible=sum(x['geom_ok'] for x in gs),reasons=stats); 
print(stat);m=j('G',P/'signed.json');pp=Path(m['C_同点原始向量.npz']).parent;v=j('G',pp/'B_唯一端点四项改善与滚动.json');print('perr',v['position_input_error_m'],v['rotation_input_error_rad'])

