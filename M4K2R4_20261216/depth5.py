from datum import *
from math import pi
from itertools import product
r=readcsv(k4/'locks/relief.csv')
def clip(v):return np.maximum(0,v)
out=[]
for z in r:
 if z['kind']!='end':continue
 for err in ([2,3,4] if z['err']=='0.002' else [5]):
  for n in ([120,240]if err in [2,5]else [240]):
   X=(np.arange(n)+.5)/n;D=X[:,None];W=math.sqrt(65)-math.sqrt(14.25)-.30;L=4.6
   R=(math.sqrt(65)+math.sqrt(14.25))/2+W*(D-.5)
   k=float(z['k']);M=float(z['M']);A=W*L/n**2
   dr,dx=[np.sign(float(z[y]))*(abs(float(z[y]))-float(z['err'])+.001*err)for y in ['dr','dx']]
   E=clip((abs(X-.5)-.3)*5)**2
   G=dr*D+dx*X+.003*E[:,None]+.006*E
   active=np.ones_like(G,bool)
   for j in range(30):
    h=(M/(k*A)+(G*R*active).sum())/(R*active).sum()
    if np.all(active==(G<h)):break
    active=G<h
   Q=k*clip(h-G);assert abs((Q*R).sum()*A-M)<1e-6
   edge=max(Q[0].max(),Q[-1].max(),Q[:,0].max(),Q[:,-1].max())
   if n==120:assert abs(Q.max()-float(z['peak']))<1e-5 and abs(edge-float(z['edge']))<1e-5
   out.append(dict(foot=z['foot'],end=z['end'],share=z['share'],k=k,M=M,err=err,n=n,dr=dr,dx=dx,peak=Q.max(),edge=edge,contact=active.mean()))
save5('DP.csv',out)
for f,s in product(['True','False'],['pair','single']):
 print(f,s,[(err,*[round(max(q[u]for q in out if q['foot']==f and q['share']==s and q['err']==err and q['n']==240),2) for u in ['peak','edge']])for err in [2,3,4,5]])
a=readcsv(k4/'locks/heads.csv');o=[]
for tol,arc in product([.01,.02,.025],[1,.5,.25]):
 F=max(float(q['thrust']) for q in a);R=6.75;r=6.03;t=1.6;rr=4.98
 o.append(dict(tol=tol,arc=arc,F=F,bearing=F/(pi*(R**2-r*r)*arc),bending=6*F*(R-rr)/(2*pi*rr*t*t*arc),ret=.7-.15-12*tol,free=.15-7*tol))
save5('pin.csv',o);print('pin',o[5])
print('OC drift um',[(k,min(1000*float(x['head'])+20 for x in readcsv(k4/'locks/oc.csv')if x['mode']=='retained' and x['k']==str(k)))for k in [20000,100000]])
a=readcsv('loads5.csv')
R=17.4
# rigid contact patch minus rounded slots, use circumscribed rectangles for I lower bound
A0=1100.1072074708056;I0=163890.9093935693
A=A0-3*(4.96*4.46-(4-pi)*.4**2);I=I0-1.5*(4.96*4.46)*(R**2+(4.96**2+4.46**2)/12)
print('key patch',A,I)
o=[]
for (h,j,l,f,F,M),z in zip(loads(),a):
 B=np.linalg.norm((M-np.cross([0,1,0],F))[::2]);T=abs(M[1]);V=np.linalg.norm(F[::2])
 stick=(abs(F[1])+A*22*B/I+(V+A*11*T/I)/.18)/6
 ext=max(abs(F[1]/6+((M[2]-np.cross([0,1,0],F)[2])*p[0]-(M[0]-np.cross([0,1,0],F)[0])*p[2])/(3*16**2)) for p in boltgroup())
 S=T/R
 for K,err in product([20000,80000,200000],[.002,.005]):
  pk=min(S,(S+4*K*err)/3)
  o.append(dict(i=h,j=j,k=l,share=f,group=z['group'],K=K,um=err*1000,stick=stick,ext=ext,shear=(2100+ext)/(.5*pi*3.5*2.3),sumF=S,peak=pk,ratio=pk/S if S>0 else None,bearing=pk/(3.6*2.4),bend=pk*1.2*6/(3.6*4.4**2),singlePressure=S/(3.6*2.4),singleBend=S*1.2*6/(3.6*4.4**2)))
save5('K05T.csv',o)
for group in ['foot','challenge']:
 for err in [2,5]:
  q=[x for x in o if x['group']==group and x['K']==80000 and x['um']==err]
  print(group,err,{k:round(float(max(x[k]for x in q)),2)for k in list(q[0])[7:] if k!='ratio'})

