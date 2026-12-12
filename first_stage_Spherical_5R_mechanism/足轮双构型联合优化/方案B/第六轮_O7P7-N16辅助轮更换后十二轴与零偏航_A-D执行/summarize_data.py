from ledger import *
import sys
sys.stdout.reconfigure(encoding='utf8')
m=Meter('D')
with m.package('交付数值压缩与槽逐一交叉核对'):
 with m.op('check',None,'原向量、载荷点及正负支摘要'):
  C=load(O/'C_逐槽结果及原向量索引.json')
  for c in C:
   if c['slot'] in (3,4,5,7,8) and (w:=c['witness']):
    print(c['model'],c['slot'],w['primal']['six_observed'], max(map(abs,w['resource_anchor'])),w['primal']['passives'])
  d=load(O/'D_归档载荷与同点速度相容.json')
  for r in d:
   if 'force_original' in r:print(r['model'],str(r['force_original'][0])[:2900])
