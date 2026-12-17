from sweep6 import *
types=['C2','C3','D2','D3']*2
@lru_cache(None)
def fe(q,h):
 d=np.load(f'arm/{q}_{h}.npz')
 H=d['H']
 assert np.linalg.eigvalsh(H).min()>0 and np.max(abs(H-H.T))<1e-9
 return H
@lru_cache(None)
def trans(pose,mir):
 r=model(pose,mir)[-1];L=[xyz(t,'u')for t in axes if t['pose']==pose];B=[]
 for m in range(8):
  u=Y@L[perm[m]]if mir else L[m]
  x=r[m//2];y=unit(u-x*(x@u));z=np.cross(x,y)
  T=block_diag(*[np.stack([x,y,z])]*2)
  O=np.r_[0,-125 if m<4 else 125,0];s=73 if m%2 else 89
  B.append(T@shift(P[m]-O-s*x).T)
 return np.array(B)
def line(w,l=14):
 R=w[:,1:3]/l;D=np.stack([w[:,5],-w[:,4]],axis=1)*12/l**3
 norm2=lambda t: np.linalg.norm(t,axis=1)
 peak=np.maximum(norm2(R-D*l/2),norm2(R+D*l/2))/14
 z,t=np.polynomial.legendre.leggauss(80)
 Q=norm2(R[...,None]+D[...,None]*z*l/2)@t*l/2
 return peak,Q
def trial(pose,mir,strength='',h='2.4',mu=0,loc=.05,free=.30,soft=False,liner=0,board='',mask=12):
 base0=base(1.85,1e4,1e3) if soft else base()
 B=trans(pose,mir)
 sel=[(('B' if strength.startswith('B') else 'A') if q in strength else '')+q for q in types]
 pad=np.diag([0,1,1,0,12/14**2,12/14**2])/(14*liner)if liner else 0
 D=block_diag(*[b.T@(fe(q,h)+pad)@b for b,q in zip(B,sel)])
 S=base0[0]+plate(board)+D
 n=model(pose,mir)[0].size;drag=np.zeros((4,n));ids=[2*k+int(bool(mask&(8>>k)))for k in range(4)]
 for it in range(160):
  a=run(S,pose,mir,mask,loc,free,drag)
  w=B@a['f'].reshape(8,6,-1);peak,Q=line(w)
  err=np.max(abs(drag-mu*Q[ids]))
  if err<1e-6:break
  drag=.5*(drag+mu*Q[ids])
 else: raise ValueError((pose,mir,mu,err))
 y,ps=detail(base0,a,mask)
 w0=base0[0]@a['f']
 y.update(peak=peak.max(),sumR=Q.max(),slipN=drag.max(),iter=it,slider=abs(a['z']).max(),frame=norm(w0.reshape(8,6,-1)[:,:3]).max(),L3=ps[2]['F'],L4=ps[3]['F'])
 for k,tag in enumerate(('LC','LD','RC','RD')):
  y[tag]=int((a['spare'][k]<1e-8).sum())
 return y,dict(**a,w=w,drag=drag,peak=peak,Q=Q),S
options7={'old3':dict(h='3'),'original':{},'C2':dict(strength='C2'),'C3':dict(strength='C3')}
for k,d in dict(both={},coarse=dict(h='3'),mu02=dict(mu=.02),mu05=dict(mu=.05),mu10=dict(mu=.10),liner=dict(liner=80000),soft=dict(soft=True),P3=dict(board='L1R2'),tight=dict(loc=.07616,free=.25384),wide=dict(loc=.02384,free=.34616),other=dict(mask=15)).items():options7[k]=dict(strength='C2C3',**d)
options7['round']=dict(strength='BC2C3')
options7['round05']=dict(strength='BC2C3',mu=.05)
if __name__=='__main__':
 import sys
 rows=[];allp=[];snap={}
 def calc(tag,**kwargs):
  pack={}
  for pose,i,j in poses:
   for mir in (0,1):
    y,a,S=trial(pose,mir,**kwargs)
    rows.append(dict(tag=tag,pose=pose,flip=mir,**y))
    for k,t in dict(**a,flip=mir+np.zeros(len(a['ix']))).items():
     if k!='r':pack.setdefault(k,[]).append(t)
    for col,ix in enumerate(a['ix']):
     for m in range(8):
      allp.append(dict(tag=tag,pose=pose,mirror=mir,ix=ix,scene=v[8*ix]['scene'],fit=v[8*ix]['fit'],motor=mot[m],part=types[m],E=norm(a['tip'][:,:,col:col+1]).max(),**dict(zip(['Fx','Fy','Fz','Mx','My','Mz'],a['w'][m,:,col])),projected=a['peak'][m,col],radialSum=a['Q'][m,col],drag=a['drag'][m//2,col],slide=a['z'][m//2,col],spare=a['spare'][m//2,col]))
  t=rows[-6:]
  print(tag,*[round(max(x[k]for x in t),4)for k in ('E','F','groove','peak','sumR','slide','slipN','iter')],sum(x['hit']for x in t),[sum(x[k]for x in t)for k in ('LC','LD','RC','RD')],flush=True)
  if tag in ['round','round05','original','both','mu02','mu05','mu10','liner','C2','C3','soft','P3','coarse','old3']:np.savez_compressed(tag+'.npz',**{k:np.concatenate(v0,axis=-1)for k,v0 in pack.items()})
 for tag,kw in options7.items():
  if len(sys.argv)>1 and tag not in sys.argv:continue
  calc(tag,**kw)
 wr('summary7',rows);wr('eyes7',allp)


