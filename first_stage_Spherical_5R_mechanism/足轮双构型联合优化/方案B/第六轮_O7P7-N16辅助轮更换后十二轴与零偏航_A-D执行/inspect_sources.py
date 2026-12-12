from ledger import *
from inputs_a import G,F,S
import sys,csv
sys.stdout.reconfigure(encoding='utf8')
m=Meter('A')
with m.package('源结构、铰轴身份和候选编号定位'):
 with m.op('read',None,'原始轴、坐标卡和候选档案结构'):
  d=load(O/'A_输入与坐标注册.json')['direct']
  for n in ['02_坐标与运动副表.json','G_endpoint.json','P0_02_关节安装面与质量.json']:
   q=load(Path(d[n]));print(n,[(k,type(v).__name__,len(v) if isinstance(v,(list,dict,str)) else None) for k,v in q.items()])
   for k,v in q.items():
    if isinstance(v,dict):print(k,list(v)[:30])
    if isinstance(v,list) and v:print(k,str(v[0])[:1800])
  print(Path(d['P0_02_关节轴线.csv']).read_text(encoding='utf-8-sig')[:4600])
  print(Path(d['base.py']).read_text(encoding='utf-8-sig')[:9500])
