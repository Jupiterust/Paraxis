from common8 import *
from itertools import product
from math import sqrt,hypot
from collections import Counter
def d(r,k):return float(r[k])
w=readcsv('seat_witness.csv');assert len(w)==1440
p=np.arange(570)*.05+.025
outer=np.where(p<27.6,np.clip(4.4-(p-4.5)*.4/1.5,4.,4.4),3.4)
inner=np.where(p<27.6,2.9,1.8)
ei=(outer**4-inner**4)*math.pi*69000/4
rr=[]
for a in range(0,len(w),6):
 part=w[a:a+6];ix=int(part[0]['idx']);f=np.zeros(3);m=np.zeros(3)
 for q in part:
  j=int(q['j']);angle=j*math.pi/3
  pair=lambda x,z:np.array([d(q,x),d(q,z)])
  S=pair('Fx','Fz');T=pair('Mx','Mz')
  Q=np.array([S[0],d(q,'Fy'),S[1]])
  f+=Q;m+=np.cross([53*math.cos(angle),-32.5,53*math.sin(angle)],Q)+[-T[1],0,T[0]]
  curv=((28.5-p)[:,None]*S+(p<27.6)[:,None]*T)/ei[:,None]
  angle1=.05*curv[p<27.6].sum(0);defl=.05*(28.5-p)@curv
  gap=.02 if q['tag']=='tight' else .04
  z=pair('xx','zz')-defl-pair('ox','oz')
  pred=2e4*z*max(0,1-gap/max(np.linalg.norm(z),1e-16))
  rr.append(max(abs(pred-S)));rr.append(max(abs(T-d(q,'K')*(pair('s1','s2')-angle1))))
 rr.extend([max(abs(f-F[ix])),max(abs(m-M[ix]))])
print('six-pilot residual',max(rr));assert max(rr)<6e-5
cases={q['name']:q for q in readcsv('key/cases.csv')};ws=readcsv('key/witness.csv')
assert len(ws)==696
err=0.
for q in ws:
 x=lambda k:d(q,k)
 r=cases[q['name']];z=lambda k:d(r,k)
 n=int(z('m'));R=z('R');b=z('width')
 u=np.array([x('dx'),x('dz')])
 v=u-[z('ex'),z('ez')]
 Q=z('C')*v*max(0,1-z('h')/max(np.linalg.norm(v),1e-16))
 an=np.radians([90,210,330]);T=np.c_[np.sin(an),-np.cos(an)]
 eps=np.array(list(product([-1,1],repeat=3))[int(q['corner'])])*z('dev')*.001
 l=(np.arange(n)/n+.5/n-.5)*b
 t=T@u-eps
 raw=t[:,None]+x('theta')*(R+l)-l*z('tilt');g=z('g')+l*z('slope')
 ff=(raw-np.clip(raw,-g,g))*z('K')/n
 err=max(err,max(abs(T.T@ff.sum(1)+Q-[x('Fx'),x('Fz')])),abs(ff.sum(0)@(R+l)-x('T')))
print('keys',err);assert err<1e-6
z=readcsv('pin/detail.csv');assert len(z)==72
err=0.
for q in z:
 x=lambda k:d(q,k)
 err=max(err,abs(x('out_X1')+x('out_X2')+x('out_sh1')+x('out_sh2')-x('sign')*abs(x('src_N'))),abs(7*(x('out_Y2')-x('out_Y1'))+x('src_side')*(sqrt(65)+sqrt(14.25))/2*x('out_dog')-x('src_T')))
print('pin',err);assert err<1e-6
p=readcsv(k7/'dp/secondary.csv')
for q in readcsv('pin/pin.csv'):
 i=int(q['idx']);v=p[i];b=d(q,'b')
 w0=max(hypot(d(v,'X'+j),d(v,'Y'+j))for j in '12')
 assert abs(w0-d(q,'wall'))<1e-5 and abs(32*w0*(d(v,'r')-b)/(math.pi*27)-d(q,'bend3'))<1e-5
print('pin bending checked')
print('C arm, totals')
for table in ('before','after'):
 a=readcsv(table+'.csv')
 for tag in ('foot','challenge'):
  print(table,tag,max((float(r['sig']),r['r'])for r in a if r['group']==tag and r['j']=='C' and float(r['r'])<23))
a=readcsv('Avolume.csv')
mass=[sum(d(r,'V')*rho*.001 for r in a if r['k']==n) for n,rho in [('M1_1',2.7),('X1_0',2.7),('X1_1',1.4)]]
mass.append(sum(d(r,'V')*.00785 for r in a if r['k'].startswith('X1_') and int(r['k'][3:])>=2))
print(mass,sum(mass))
print('variation per leg',sum(d(q,'grams')for q in readcsv('K08_parts.csv'))-sum(d(q,'grams')for q in readcsv(k7/'K07_parts.csv'))+4*(sum(mass[1:])-sum(d(q,'grams')for q in readcsv(k7/'light/P7A.csv'))-.0237063673))
