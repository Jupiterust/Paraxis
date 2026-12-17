from joint7 import *
from joint7 import line
G7=Path('E:/Paraxis/M4LR7_20261217')
stations=('LC','LD','RC','RD')
float_ids=[1,3,4,6]
options={
 'A7':dict(arm='A',free=.30),'AN':dict(arm='A'),'NN':{},'N7':dict(free=.30),
 'NS':dict(soft=True),'NF':dict(mu=.05),'NE':dict(mu=.05,law='edge'),
 'tight':dict(loc=.07616,free=.53384,play=.025),'tightSoft':dict(loc=.07616,free=.53384,play=.025,soft=True),
 'small':dict(loc=.02384,free=.53384,play=.015),'smallSoft':dict(loc=.02384,free=.53384,play=.015,soft=True),
 'P3':dict(board='L1R2'),'c2only':dict(arm='X'),'c3only':dict(arm='Y')}
for mu0 in [.002,.005,.01,.015,.02]:
 for law0 in ('edge','strip'):options[law0+str(mu0)]=dict(law=law0,mu=mu0)
@lru_cache(None)
def matrix(q):
 return np.load((Path('.') if q[0] in 'NP' else G7)/'arm'/(q+'_2.4.npz'))['H']
def parts(arm):
 return [(('A' if (arm=='A' or arm in ('X','U') and q=='C3' or arm in ('Y','V') and q=='C2') else ('P' if arm in ('P','U','V') else 'N'))if q[0]=='C' else '')+q for q in types]
def groove(w,old=False):
 data=[]
 for k in range(4):
  fx,fy,fz,_,my,mz=w[2*k+1];F=np.maximum(abs(fx),abs(fx+w[2*k,0]))
  A=np.pi/4*(13**2-8**2);Z=np.pi/32*(13**4-8**4)/13
  ss=([(80.75,81.97),(80.48,81.70)] if old else [(80.58,81.97),(80.03,81.42)])[k//2]
  for s in ss:
   M=np.hypot(my+(s-73)*fz,mz-(s-73)*fy)
   data.append((s,M/Z,np.hypot(M/Z+F/A,2*np.sqrt(3)*np.hypot(fy,fz)/A)))
 return data
def edge(w,b=2):
 F=w[:,1:3];D=np.stack([w[:,5],-w[:,4]],axis=1)
 T=F/2+D/(14-2*b/3);R=F-T
 return 2*np.maximum(norm(T),norm(R))/(14*b),norm(R)+norm(T)
def case(pose,mir,arm='N',free=.58,loc=.05,play=.02,soft=False,board='',mu=0.,law='strip'):
 H=base(1.85,1e4,1e3)if soft else base()
 B=trans(pose,mir)
 S=H[0]+plate(board)+block_diag(*[b.T@matrix(q)@b for q,b in zip(parts(arm),B)])
 drag=np.zeros_like(model(pose,mir)[2])
 for n in range(150):
  a=run(S,pose,mir,12,loc,free,drag,play)
  w=B@a['f'].reshape(8,6,-1)
  p,Q=(edge if law=='edge' else line)(w)
  err=abs(drag-mu*Q[float_ids]).max()
  if err<1e-6:break
  drag=.5*(drag+mu*Q[float_ids])
 else:raise ArithmeticError(err)
 y,dets=detail(H,a,12)
 old=free==.30;gs=groove(w,old)
 kt=float(rd('kt8')[-1]['vmK']) if not old else 2.510109840018
 if old:assert abs(max(np.max(t[2])for t in gs)-y['groove'])<1e-6
 y.update(groove=max(np.max(t[2])for t in gs),notch=max(np.max(t[1])for t in gs)*kt,pressure=p.max(),N=abs(w[float_ids,0]).max(),Q=Q.max(),err=err,it=n,**{k:(a['spare'][i]<1e-8).sum() for i,k in enumerate(stations)})
 return y,dict(**a,w=w,drag=drag,peak=p,Q=Q),S
optionsP={('P'+k[1:] if k.startswith('N') else 'P_'+k):dict(kw,arm='P')for k,kw in options.items()if 'arm' not in kw}
optionsP.update(P2only=dict(arm='U'),P3only=dict(arm='V'))
if __name__=='__main__':
 import sys
 suffix='P' if 'P' in sys.argv else '8'
 if suffix=='P':options=optionsP
 rows=[];eyes=[];trace=[]
 for tag,o in options.items():
  pack={}
  for pose,i,j in poses:
   for mir in (0,1):
    y,a,S=case(pose,mir,**o)
    rows.append(dict(tag=tag,pose=pose,flip=mir,**y))
    for k,t in dict(**a,flip=mir+np.zeros(len(a['ix']))).items():
     if k!='r':pack.setdefault(k,[]).append(t)
    for col,ix in enumerate(a['ix']):
     for m in range(8):
      eyes.append(dict(tag=tag,pose=pose,mirror=mir,ix=ix,scene=v[8*ix]['scene'],fit=v[8*ix]['fit'],motor=mot[m],part=types[m],E=norm(a['tip'][:,:,col:col+1]).max(),**dict(zip(['Fx','Fy','Fz','Mx','My','Mz'],a['w'][m,:,col])),projected=a['peak'][m,col],radialSum=a['Q'][m,col],drag=a['drag'][m//2,col],slide=a['z'][m//2,col],spare=a['spare'][m//2,col]))
  z={k:np.concatenate(v0,axis=-1)for k,v0 in pack.items()}
  np.savez_compressed(tag+'.npz',**z)
  if tag=='A7':
   prev=np.load(G7/'both.npz')
   for k in ('f','u','tip','q','a','b'):assert abs(prev[k]-z[k]).max()<1e-6
  if tag in ('AN','NN','NF','NE','NS','PN','PS','PF','PE'):
   B=base(1.85,1e4,1e3)if o.get('soft')else base()
   np.savez_compressed(tag+'_tray.npz',X=B[2],D=B[4]@z['f'],ix=z['ix'],flip=z['flip'])
  rr=rows[-6:]
  print(tag,*[round(float(max(x[k]for x in rr)),4) for k in ('E','F','T','groove','notch','pressure','N')],sum(x['hit']for x in rr),round(min(x['spare']for x in rr),5),flush=True)
 wr('summary'+suffix,rows);wr('eyes'+suffix,eyes)
