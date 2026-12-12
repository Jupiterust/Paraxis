from ledger import *
from inputs_a import G
import math
m=Meter('D')
with m.package('W3原有载荷槽与母线身份只读诊断'):
 with m.op('read','W3','G档原两后端载荷槽'):
  x=load(G/'G_endpoint.json')['W3']
  b=load(O/'B_W3具名接触端点失配.json')
  owner=x['E_seed']['rows'][0]
  axis=owner['features'][0]['axes'][1]['unit']
  centers=b['roof_midpoint_mm']
  def axial(p):
   return sum((a-c)*v for a,c,v in zip(p,centers,axis))
  out=dict(key='G_endpoint.json::W3/E_seed/rows[side=R]/features[index=0]',
    radius_mm=x['E_seed']['g']['R']*x['E_seed']['g']['r_frac'],length_mm=x['E_seed']['g']['length'],
    closest_original_parameters_mm=[axial(p) for p in b['archived_points_mm']],
    correct_physical_end_parameters_mm=[axial(p) for p in b['reconstructed_endpoints_mm']],
    source_slots={k:[dict(v,shaft_coordinate_mm=axial([a*1000 for a in v['point_m']])) for v in x['checks'][k]['slotted_forces'] if v['wheel']=='WA-R']
         for k in ('Q1_K012_DS','Q1_K012_IPM')},
    observation='沿同一理想刚体直线，速度仿射。两不同坐标的零速度行可条件性导出整线零速度。它不能完成有向单边接替或旧载荷对物理端点的身份证明。',
    minimal_missing='同一Q1、同一相位的右滚子实际两个母线端点（点坐标、有向轴、原始零位）以及按正确物理端点或等效非负合力作用点归档的旧载荷；另给原邻接滚子正负向间隙供分片核对。')
  save('D_W3母线与原载荷错位诊断.json',out)
  print(out)
