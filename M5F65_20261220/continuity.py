from physics import *
c=base/'center';area=np.tile(np.load(root/'M5F61_20261220/mid/area.npy'),2)
def peak(x):return abs(x).max()
def guard(n,tau,a):
 v=.99*9.99998-1.01*abs(tau)
 v[:,cols]=.99*n*.799*.899*.93-1.01*(abs(tau[:,cols])+(.799*1.1*n*n*JR+.00024091)*abs(a[:,cols]))
 return v
def check(n,suffix=''):
 data=[];z=flat(np.load(c/f'R{n}_input.npz'))
 for j in range(515):
  f=next(c/f'{k}{n}/{j}.npz' for k in (['Y','R','V','X']if suffix else ['R','V','X']) if(c/f'{k}{n}/{j}.npz').exists())
  with np.load(f)as v:data.append([v[k]for k in ('center','R','q','tau','W','P','cg')])
 X,U,q,tau,w,p,g=map(np.array,zip(*data))
 f=ret(X,U,n)
 assert peak(mass@X/M-g)<1e-7
 H=U@Ib@U.swapaxes(-1,-2);V=np.diff(X,axis=0)*mass[:,None]*.1
 om=Rotation.from_matrix((U[1:]@U[:-1].swapaxes(-1,-2)).reshape(-1,3,3)).as_rotvec().reshape(-1,45,3)*100
 L=(np.cross(.001*X[:-1],V)+np.einsum('ngij,ngj->ngi',.5*(H[1:]+H[:-1]),om)).sum(1)
 L+=np.einsum('ngi,ng->ni',.5*(U[1:,S]+U[:-1,S])@axis,JR*n*np.diff(np.deg2rad(q[:,cols]),axis=0)*100)
 F=np.diff(V.sum(1),axis=0)*100;T=np.diff(L,axis=0)*1e5-np.cross(g[1:-1],F)
 df=np.max(abs(w.sum(1)[1:-1]-F-[0,0,M*9.81]),axis=1);dh=np.max(abs(np.cross(p-g[:,None],w).sum(1)[1:-1]-T),axis=1)
 assert peak(T-f[1:-1,270:])<1e-6
 a=np.diff(np.deg2rad(q),axis=0,n=2)*10000;G=guard(n,tau[1:-1],a)
 r=[]
 for i in range(513):
  j=i+1;v=G[i]
  r.append(dict(n=n,tick=j,df=df[i],dh=dh[i],ok=int(df[i]<=.0001 and dh[i]<.01),margin=min(v),axis=axes[v.argmin()],pk=max(w[j,:1440,2]/np.maximum(1,area))*1000,mu=max(np.linalg.norm(w[j,:720,:2],axis=1)/np.maximum(w[j,:720,2],1.e-12)),gap=min(p[j,720:1440,2]),right=w[j,720:1440,2].sum(),maxdeg=peak(q[j,cols]),**dict(zip(axes,v))))
 save(f'whole{suffix}{n}.csv',r)
 bad=[x['tick']for x in r if not x['ok']]
 print(n,len(bad),bad[:25],bad[-6:],df.max(),dh.max(),G.min(),r[G.min(1).argmin()]['tick'],max(x['pk']for x in r),flush=True)
if __name__=='__main__':
 for n in [17,19]:check(n,sys.argv[1]if len(sys.argv)>1 else '')
