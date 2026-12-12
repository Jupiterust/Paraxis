from ledger import *
from inputs_a import G,F
import sys
sys.stdout.reconfigure(encoding='utf8')
m=Meter('D')
with m.package('候选归档静力接触键与原边界状态读回'):
 with m.op('read',None,'已登记G、W0源与C/D缓存'):
  h=load(G/'G_endpoint.json')
  for k,v in h.items():
   print(k,'checks',[(a,type(b).__name__, list(b)[:15] if isinstance(b,dict) else len(b)) for a,b in v['checks'].items()] if isinstance(v['checks'],dict) else str(v['checks'][0])[:7000])
   for name,j in v.items():
    if name not in ('E_seed','samples','checks'):print(name,j)
  x=load(O/'B_W3具名接触端点失配.json'); print('W3',x)
  c=load(O/'C_逐槽结果及原向量索引.json')
  for x in c:
   if x['slot'] in (3,4,5,7,8) and (w:=x['witness']):
    print(x['model'],x['slot'],w['nominal_dual_lower'],w['objective'],w['residuals'])
