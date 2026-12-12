from pathlib import Path
import json
p=Path.cwd();c=p.parent/'C_十配置';b=p.parent/'B_共同E0'
load=lambda name:json.loads(Path(name).read_text('utf-8-sig'))
names={};base=load(b/'B_实例原生读回.json');m=load(c/'C_逐配置数学回测目标.json')
for k in m:
 names[k]={r:x['component'] for r,x in base.items()} if k=='E0' else load(c/('C_实例名_'+k+'.json'))
pairs={}
for k in m:
 rows=load(b/'JP_E0/E0_白名单36槽.json') if k=='E0' else load(c/('C_白名单_'+k+'.json'))
 q=[]
 for side in 'LR':
  avail=[v for v in rows if v['a'].startswith(side+'.') and v.get('distance_mm') is not None and v['slot']!=1]
  use=[next(v for v in rows if v['a'].startswith(side+'.') and v['slot']==1),*sorted(avail,key=lambda v:(v['distance_mm'],v['slot']))[:3]]
  q.extend([[v['a'],v['b'],str(v['distance_mm']),str(v['slot'])] for v in use])
 pairs[k]=q
keep='CPE wheel aux_wheel Pitch_axis Roll_axis footplate clamp1 clamp2 C P DP N1_Ueye N1_Veye N1_shaft N1_case N2_Ueye N2_Veye N2_shaft N2_case L1 L4 G2_L1 G2_L4 bridge bridge_cross N1_rod N2_rod CPE_other hub yaw_key'.split()
sel=['Body.hip_reference']+[s+'.'+role for s in 'LR' for role in keep]
for k,v in [('names',names),('pairs',pairs),('selected',sel),('root',load(c/'C_根配置组件.json'))]:
 (p/('D_input_'+k+'.json')).write_text(json.dumps(v,ensure_ascii=False),'utf8')
print('geometric instances',len(sel))
