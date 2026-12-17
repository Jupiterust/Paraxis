from make4 import *
from solver import rd,wr
from profile4 import depth
import math
stage=rd('readR_E0');out=[]
for name in ['stock','P3','P4']:
 a=get('motor/'+name+'.step')
 assert len(a)==1 and valid(a[0])[:2]==(1,True)
 m=precision(a[0])[0]*.0027
 if name=='stock':
  base=m
  assert len([q for q in stage if q['id'] in [k[0]+'M'+k[1]+'_1' for k in A] and abs(float(q['V'])*.0027-base)<1e-5])==8
 else:
  assert abs(sum(float(t['grams_saved']) for t in rd('motor/map'+name))-8*(base-m))<1e-5
  assert abs(sum(float(t['removed_mm3'])*.0027 for t in rd('motor/pockets') if t['version']==name)-(base-m))<1e-5
 print(name,m,8*(base-m))
for n3,n4 in [(0,0),(4,0),(8,0),(0,8)]:
 credit=(n3*sum(float(t['grams_saved']) for t in rd('motor/mapP3'))+n4*sum(float(t['grams_saved']) for t in rd('motor/mapP4')))/8
 for x in [210,220,230,250]:
  bal=651.4067310517646-620.8938478437008+credit-4*(x-210)
  out.append(dict(stock=8-n3-n4,P3=n3,P4=n4,motor_g=x,trial_credit=credit,grams_for_omitted=bal))
wr('options',out)
W=9.81*(.65+.05426343799836)
R2=-9.81*(.65*28.559+.05426343799836*(28.559-20.263))/(2*(68.562-28.559))
u=np.linspace(0,1,1000001);h=.7*u**3*(10-15*u+6*u*u)
i=np.flatnonzero(h>=.30)[0]
q=.7*30*u[i]**2*(1-u[i])**2/4
print(W,W/2-R2,R2,h[575000]-.3,8.3-6-4*u[i],q,W/q,6*(W/q+W/2-R2)*2.65/5/.5**2)
for f in ['R','P']:
 z=np.load(f+'sol.npz')
 print('cases',f,z['D'].shape)

