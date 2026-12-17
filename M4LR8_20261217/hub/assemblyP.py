from hub8 import *
d=Path('E:/Paraxis/M4LR7_20261217')
orig=dict(zip([r['id']for r in readcsv(d/'L07A_E0.csv')],get(d/'L07A_E0.step'),strict=True))
rows=[]
for tag in ['J8']:
 v={**orig,**dict(zip([r['id']for r in readcsv(tag+'.csv')],get(tag+'.step'),strict=True))}
 from scipy.spatial.transform import Rotation
 for j in ('2','3'):
  v['LAC'+j]=get('../arm/LPC'+j+'.step')[0]
  v['RAC'+j]=g.tx(v['LAC'+j],xf(np.eye(3),[0,250,0]))
 for side in 'LR':
  o=np.array([0,-125 if side=='L' else 125,0])
  for group in 'CD':
   key=side+group+'_'
   a=ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12];a=a/np.linalg.norm(a)
   arm=side+'A'+group
   names=[key+j for j in ['half1','half2','monobloc','b2','b3','thrust','washer']]+[arm+'2',arm+'3']
   tmp={**v}
   frame=xf(np.column_stack(([0,1,0],np.cross(a,[0,1,0]),a)),o)
   q=g.cut(v[key+'monobloc'],g.tx(g.ring(8.5,6.99,63.95,1.0),frame))
   q=g.union(q,g.tx(g.ring(7,6,62.74,2.45),frame))
   tmp[key+'monobloc']=simple(q)
   h=80.58 if side=='L' else 80.05
   tmp[key+'wide']=g.tx(band(h,10.10),frame)
   names.append(key+'wide')
   mesh={k:fmodel(g.mesh(tmp[k]))for k in names}
   def scan(part,fixed,b,stroke):
    for f in fixed:
     p=obj(mesh[f],np.eye(4));ds=[]
     for u in np.linspace(0,stroke,101):ds.append(gap(obj(mesh[part],xf(np.eye(3),u*b)),p)[0])
     rows.append(dict(tag=tag,part=part,fixed=f,step=stroke/100,minimum=min(ds),s0=stroke*np.argmin(ds)/100))
   for k in [arm+'2',key+'b2']:scan(k,[key+'monobloc'],-a,35)
   R=Rotation.from_rotvec(-a*np.deg2rad(50)).as_matrix()
   for j,f in [(1,1),(2,-1)]:
    part=key+'half'+str(j)
    for fixed in [arm+'2',key+'b2',key+'monobloc']:
     p=obj(mesh[fixed],np.eye(4))
     for mode in ('radial','rotation'):
      ds=[]
      for u in np.linspace(0,1,121):
       B=R if mode=='radial' else Rotation.from_rotvec(-a*u*np.deg2rad(50)).as_matrix()
       t=o-B@o+(f*24*u*B[:,1] if mode=='radial' else 0)
       ds.append(gap(obj(mesh[part],xf(B,t)),p)[0])
      rows.append(dict(tag=mode,part=part,fixed=fixed,step=(24 if mode=='radial' else 50)/120,minimum=min(ds),s0=(24 if mode=='radial' else 50)*np.argmin(ds)/120))
   scan(key+'wide',[arm+'2',key+'b2',key+'half1',key+'half2',key+'monobloc'],-a,21)
   for k in [arm+'3',key+'b3']:
    scan(k,[arm+'2',key+'half1',key+'half2',key+'thrust',key+'monobloc'],-a,20)
   out10('assemblyP.csv',rows)
print(len(rows),min(rows,key=lambda x:x['minimum']))
for t in rows:
 if t['minimum']<0:print(t)






