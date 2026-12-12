from meter import *
r=read(O/'A_授权及冻结源原件.json')['index'];d=read(O/'A_同帧源数据.json')
with op('read','补核地面坐标及档案侧别'):
 for side in ('L','R'):
  a=d['anchors']['Q1_K012']['sides'][side]
  print(side,[(k,a[k]) for k in ['C_world_mm','E_world_mm','WA_world_mm','R_W_from_CPE_native','R_CPE_comp_to_world']])
 print('math',[(i, {k:x for k,x in y.items() if k in ['A','C','E','W']}) for i,y in enumerate(d['mechanics']['model_points'])])
 print('source q',d['mechanics']['proof'].keys(),d['mechanics']['nominal_phases'])
 for i in d['archive']['checks']:
  if i.startswith('Wheel'):print(i,[(s['wheel'],s['slot'],s['point_m']) for s in d['archive']['checks'][i]['slotted_forces']])
 j=read(Path(r['B_W0_物理矩阵.json']['path']));print('matrix',j['ek'],j['contact']);print('geom',j['geom'][1].keys(),j['geom'][1]['P'].keys());print('independ',j['independent_discrepancy'])
 z=read(Path(r['A_Q1速度和三域.json']['path']));print('z keys',z.keys())
 print('static',d['archive']['checks']['Q1_K012_DS']['full_matrices'].keys())
 print('source static scripts:',[x.name for x in Path(r['engine.py']['path']).parent.glob('*.py')])
 print('source math scripts:',[x.name for x in Path(r['physical.py']['path']).parent.glob('*.py')])