from ledger import *
from inputs_a import G,F,S
import sys
sys.stdout.reconfigure(encoding='utf8')
m=Meter('A')
with m.package('候选E0原样点、载荷索引及支路定位'):
 with m.op('read',None,'候选档精确键及旧比较路径'):
  a=load(O/'A_输入与坐标注册.json'); d=a['direct']
  q=load(Path(d['02_坐标与运动副表.json']))
  print('groups',q['groups'])
  h=load(G/'G_endpoint.json')
  for k,v in h.items():
   print(k,'seed keys',list(v['E_seed']),str(v['E_seed'])[:3000],'samples',list(v['samples'])[:1] if isinstance(v['samples'],dict) else len(v['samples']))
   for p in (v['samples'].values() if isinstance(v['samples'],dict) else v['samples']):
    if 'Q1' in str(p)[:300]:
     print('Q1',str(p)[:5600]);break
  j=load(F/'B_唯一端点四项改善与滚动.json')
  print('body',j['body'],j['body_world_ref_m'],j['window']['body_rotation_deg'],j['N16_angle_deg'])
  print('archive registry', [x for x in a['files'] if x['path'].endswith(('geojson','A_状态与指纹.json'))])
