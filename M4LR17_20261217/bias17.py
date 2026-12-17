from load17 import *
a=[];z=[]
for v in ['one','wide','five','fiveHi','current']:
 for c,F in cat:
  for clock in range(0,360,60):
   for az in range(0,360,45):
    angle={'one':1.10,'wide':1.20,'five':0,'fiveHi':0,'current':0.615}[v]
    p={'current':2450,'fiveHi':2900}.get(v,2730)
    h=5 if v.startswith('five')else 2
    log='extra_'+v if c['tag']=='RE'and c['key']=='LC'and clock==240 and az==0 else None
    a.append(row(c,F,v,p,h,angle,4,az,clock,log=log))
 print(v,len(a),flush=True)
write('bias',a);write('biasCal',cals)
print(init.cache_info(),free.cache_info())
