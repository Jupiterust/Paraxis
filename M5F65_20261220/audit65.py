from continuity import *
from collections import Counter
rail=np.load(root/'M5F35_20261219/rail/frame.npz')['C'][:24,:24]
prev=root/'M5F64_20261220/drive'
def estimate(z,y):
 R=z['R'][-1]@d['R'][-1];Y=R[:,1];Q=np.kron(np.eye(8),R)
 u=z['x'][0,-24:].reshape(4,6).copy();u[:,3:]/=100
 a=u[1,3:];th=np.linalg.norm(a);sk=np.cross(a,np.eye(3)).T
 L=np.eye(3)+((1-np.cos(th))/th**2)*sk+((th-np.sin(th))/th**3)*(sk@sk)
 b=Q@np.linalg.solve(rail,Q.T@u.ravel());mom=np.linalg.solve(L.T,b[9:12])
 ax=z['R'][19]@axis
 offset=z['center'][19]-(y[:3]-125*Y+u[1,:3])
 return (mom+np.cross(offset,y[3:6]+[0,0,9.81*mass[19]])+y[6:9])@ax/1000
def test(z,r,inp):
 y=np.r_[[float(r['q'+str(i)])for i in range(3)],inp[57:60],inp[192:195]]
 return abs(estimate(z,y)-z['tau'][1])
def process():
 D={};a=rows('align/plan.csv')
 for j,r in enumerate(a):
  f=Path('align/A')/f'{j}.npz'
  if j==8:f=Path('joint/C/221.npz')
  if f.exists():
   z=dict(np.load(f));D[int(r['tick']),float(r['shift'])]=(z['tau'][1],test(z,r,np.zeros(273)))
 print('rail',len(D),max(x[1] for x in D.values()))
 ref=np.deg2rad(np.load(prev/'safe_loads.npz')['qdeg'])
 al=np.diff(ref,n=2,axis=0)*10000;out=[];T=rows('joint/C_plan.csv')
 for label,m in [('C',32),('H',26),('I',39),('N',26),('J',39),('K',26)]:
  v=dict(np.load('joint/'+label+'_in.npz'));key=label in 'CHI'
  plan=T if key else rows('joint/'+label+'_plan.csv')
  for j in v['ids']:
   if label=='C' and j not in (241,242,245,246):continue
   n=(17 if j<243 else 19)if key else int(plan[j]['n'])
   t=4657 if label=='C' else 1733
   k=25 if label=='C' else 10*m//13 if key else int(plan[j]['tick'])
   shift=float(plan[j]['shift'])
   f=Path(f'joint/{label}/{j}.npz')
   if not f.exists():continue
   z=dict(np.load(f));y=v['input'][j]
   alpha=al[t-1]if label=='C'else v['alpha']if key else v['alpha'][j]
   G=guard(n,z['tau'][None],alpha[None])[0]
   o=D[t,shift][0] if key else ''
   out.append(dict(n=n,segment=t,shift=shift,m=m,k=k,label=label,j=j,L_M2_static=o,L_M2=z['tau'][1],railErr=test(z,plan[j],y),margin=G.min(),axis=axes[G.argmin()],gm2=G[1],gm3=G[2],ankle=min(G[ank]),contact=z['rx_w0']+z['rx_w3']-z['rx_w1'],deg=peak(z['q'][cols]),gap=z['P'][720:1440,2].min()))
   if key:print(label,j,n,shift,*(round(i,7)for i in (o,z['tau'][1],G.min(),G[1],G[2],min(G[ank]))))
 print('dyn',len(out),max(x['railErr'] for x in out));save('physical.csv',out)
 b=rows('baseline/ticks.csv');A=rows('baseline/anchors.csv')
 for r in b+A:
  h=lambda k:float(r.get(k,0))
  delta=sum(map(h,'origin_C_to_base base_to_seat tiltParallel tiltTrans BA AC C_CP D_DP DP_CP remainder grid_to_F64 interpolation rail_error'.split()))
  assert abs(h('rigid')-h('archived')-delta)<1e-8
 tab=rows(prev/'safe_dynamic.csv');Q=np.load(prev/'safe_loads.npz')['tInterp']
 for n in (17,19):
  sub=[r for r in tab if int(r['n'])==n];t=np.array([int(r['tick']) for r in sub])
  assert list(t)==[int(r['tick']) for r in b]
  arr=lambda s:np.array([[float(r[s+k])for k in axes] for r in sub])
  G=guard(n,Q[t]+arr('delta_'),al[t-1]);assert peak(G-arr('nc_'))<1e-10
  assert peak(arr('static_')[:,1]-[float(r['rigid'])for r in b])<1e-8
  print(n,G.min(),t[G.min(1).argmin()],min(G[:,2]),min(G[:,1]),G[:,ank].min(),sum(G.min(1)<0))
if __name__=='__main__':process()
