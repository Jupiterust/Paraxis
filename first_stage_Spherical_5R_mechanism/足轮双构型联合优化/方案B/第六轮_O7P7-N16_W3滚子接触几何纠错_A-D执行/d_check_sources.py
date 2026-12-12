from meter import *
r=read(O/'A_授权及冻结源原件.json')['index']
with op('read','固定收差代数下界的归档外包系数'):
 p=Path(r['A_Q1速度和三域.json']['path']);assert digest(p)==r[p.name]['sha256'];x=read(p)
 print(x['metric_coeff_enclosure'].keys())
 for k,y in x['metric_coeff_enclosure'].items():
    if k in ('k','roll','r','ell'):print(k,y)
 print('actuator common caps:',x['input_caps'])
 for k in ('B1_纠正W3物理矩阵.json','C3_结果.json','D-LP3_结果.json'):
  z=read(O/k)
  print(k,z['task'][5][:6] if 'task' in z else [z['raw']['objective'],z['dual_value'],z['stat_error'],z['eq_error'],z['ineq_excess']])
 print('proof keys')
 d=read(O/'A_同帧源数据.json');print(d['mechanics']['proof']['source_error_material'])