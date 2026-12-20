import sys
sys.path.insert(0,'E:/Paraxis/M5F64_20261220')
from physics import *
sched=rows('plan.csv')
L=len(sched)
area=np.load(root/'M5F61_20261220/mid/area.npy')
peak=lambda x:np.max(abs(x))
def read(label,ids,fields=('center','R','q','tau')):
 data=[]
 for j in ids:
  with np.load(f'{label}/{j}.npz') as v:
   data.append([v[h]for h in fields])
 return {k:np.array(a) for k,a in zip(fields,zip(*data))}
def margin(q,tau,n):
 al=np.deg2rad(np.diff(q,2,axis=0))*10000
 g=.99*9.99998-1.01*abs(tau)
 g[:,cols]=.99*.93*.799*.899*n-1.01*(abs(tau[:,cols])+(.799*n*n*JR*1.1+.00024091)*abs(al[:,cols]))
 return g
def measure(label,j):
 with np.load(f'{label}/{j}.npz')as v:
  P,W,cg=v['P'],v['W'],v['cg']
  assert peak(mass@v['center']/M-cg)<1e-6
  assert abs(W[720:1440,2].sum()-float(sched[j]['RN']))<1e-9
  assert W[:,2].min()>-1e-10 and peak(W[1440:])<1e-12
  assert peak(W[:1440][np.tile(area,2)==0])<1e-12
  T=np.cross(P-cg,W).sum(0);F=W.sum(0)-[0,0,9.81*M]
  return F,T,dict(tick=j,label=sched[j]['label'],N=W[720:1440,2].sum(),gap=min(P[720:1440,2]),wheel=min(P[1440:,2]),pk=1000*max(W[:1440,2]/np.maximum(np.tile(area,2),1)),mu=np.max(np.linalg.norm(W[:720,:2],axis=1)/np.maximum(W[:720,2],1e-12)),deg=peak(v['q'][cols]),w03=float(v['rx_w0']+v['rx_w3']),w1=float(v['rx_w1']))
def calc(n,z):
 X=z['center'];R=z['R']
 d60=root/'M5F60_20261220/center'
 tab=rows(d60/'map.csv')
 src=[1,11,21,31,41,50,60,70,80,90,100,110,113]
 def phase(r):
  if r['label']=='back':return 0
  return float(r['u']) if r['label']=='move'else 1+float(r['RN'])/1.5
 t=np.array([phase(r)for r in sched[:len(X)]])
 loc=[float(tab[k]['land'])+float(tab[k]['RN'])/1.5 for k in src]
 D=[np.load(d60/f'tangent{k}.npy') for k in src]
 weights=np.array([np.interp(t,loc,a)for a in np.eye(len(src))])
 # Map negative inertial load into displacement via the historical compliance responses.
 def iterate(y):
  dx=np.zeros((len(y),270))
  for w,d in zip(weights,D):
   i=w>0;dx[i]+=w[i,None]*(y[i]@d.T)
  U=Rotation.from_rotvec(dx[:,135:].reshape(-1,3)).as_matrix().reshape(R.shape)@R
  return ret(X+dx[:,:135].reshape(X.shape),U,n)
 u=ret(X,R,n);y=u.copy();score=[]
 for i in range(36):
  a=iterate(y);e=peak(a-y)
  if not score or e<min(score):best=y.copy()
  score.append(e)
  if e<1e-7:break
  y=a
 print(n,len(X),'peak',peak(u[:,:135].reshape(-1,45,3).sum(1)),peak(u[:,270:]),'score',score[:3],min(score),score.index(min(score)),flush=True)
 return u,best,iterate(best)-best
def pack(y):
 return dict(F=y[:,:135].reshape(-1,45,3),B=y[:,135:270].reshape(-1,45,3),T=y[:,270:])
if __name__=='__main__':
 N=int(sys.argv[1])if len(sys.argv)>1 else L
 z=read('QS',range(N));tr=[];targets=[]
 for n in [17,19]:
  u,b,d=calc(n,z)
  if N==L:np.savez_compressed(f'V{n}_input.npz',**pack(b),raw=u,lin_err=d)
  for lo,hi in [(3,123),(124,161),(162,211),(212,511)]:
   if lo>=N-1:continue
   v=slice(lo,min(hi+1,N-1));ids=np.arange(N)[v]
   for name,a in [('df',abs(u[v,:135].reshape(-1,45,3).sum(1)).max(1)),('dh',abs(u[v,270:]).max(1)),('g',-margin(z['q'][lo-1:ids[-1]+2],z['tau'][v],n).min(1))]:
    j=ids[a.argmax()];print(lo,hi,name,j,max(a))
    targets.append(j)
  for j in range(1,N-1):
   g=margin(z['q'][j-1:j+2],z['tau'][j:j+1],n)[0]
   tr.append(dict(n=n,tick=j,df=peak(u[j,:135].reshape(45,3).sum(0)),dh=peak(u[j,270:]),dfPred=peak(b[j,:135].reshape(45,3).sum(0)),dhPred=peak(b[j,270:]),predictError=peak(d[j]),screen=min(g),axis=axes[g.argmin()]))
 if N==L:
  save('inertia.csv',tr)
  targets=list(dict.fromkeys([*targets,90,123,161,200,211,361,511,3]))
  Path('windows.txt').write_text(' '.join(map(str,targets)))
  print('windows',targets)
  checks=[]
  for j in range(L):
   F,T,r=measure('QS',j);r.update(df=peak(F),dh=peak(T))
   for n in [17,19]:
    g=margin(np.zeros((3,12)),z['tau'][j:j+1],n)[0]
    r.update({f'min{n}':min(g),f'axis{n}':axes[g.argmin()]})
   checks.append(r)
  save('static.csv',checks)

