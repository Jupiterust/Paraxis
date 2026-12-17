from locate import *
f=loadset('L13C_E0')
r=[]
for key,t in scenes.items():
 for side in ['L','R']:
  group='C'
  T=move(t,side,group)@np.linalg.inv(axis(side,group))
  for part in ['monobloc','cap','pull','tab']:
   i=side+group+'_'+part
   a=g.tx(f[i][0],T);b=f[side+'M1_1'][0]
   v=common6(a,b);r.append(dict(scene=key,side=side,part=part,gap=g.dist(a,b),V=v))
out10('host.csv',r);print(len(r),max(x['V'] for x in r))
for k in ['monobloc','cap','pull','tab']:
 print(min([x for x in r if x['part']==k],key=lambda x:x['gap']))


