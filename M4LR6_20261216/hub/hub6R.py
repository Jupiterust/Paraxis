from kit import *
from pathlib import Path
import hashlib
d=Path('E:/Paraxis/M4LR5_20261216')
def verify():
 lines=(d/'SHA256.txt').read_text().splitlines()
 for n in ['L05I_E0.step','L05I_E0.csv']:
  assert hashlib.sha256((d/n).read_bytes()).hexdigest().upper()==next(l.split('  ')[0]for l in lines if l.endswith('  '+n))
verify()
v=dict(zip([r['id']for r in readcsv(d/'L05I_E0.csv')],get(d/'L05I_E0.step'),strict=True))
new={}
chk=[]
for side in 'R':
 o=np.array([0,-125 if side=='L' else 125,0])
 for group in 'CD':
  key=side+group+'_'
  a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
  u=np.array([0,1,0]);T=xf(np.column_stack((u,np.cross(a,u),a)),o)
  for j,t in [(2,89),(3,73)]:
   for k in (side+'A'+group+str(j),key+'b'+str(j)):
    m=np.array(g.mesh(v[k])).reshape(-1,3)-o
    s=m@a;r=np.linalg.norm(m-np.outer(s,a),axis=1)
    ix=(r<10.31)&(s>60)&(s<105)
    z=s[ix];chk.append(dict(id=k,low=z.min(),high=z.max(),radius=r[ix].min()))
    assert max(abs(z.min()-t+7),abs(z.max()-t-7))<.001
  def ring(A,B,m,n):return g.tx(g.ring(A,B,m,n-m),T)
  sh=g.cut(v[key+'monobloc'],ring(7.5,6.5,80.48,81.70))
  sh=simple(g.cut(sh,ring(11,7,96.15,96.30)))
  new[key+'monobloc']=sh
  new[key+'washer']=simple(g.union(v[key+'washer'],ring(10,7.05,65.72,65.95)))
  new[key+'thrust']=simple(g.union(ring(10.3,7.06,80.05,80.50),ring(10.3,9.66,80.50,81.60)))
  for j,y in enumerate((.05,-10.05)):
   new[key+'half'+str(j+1)]=simple(g.tx(g.BRepAlgoAPI_Common(g.ring(9.60,6.53,80.50,1.2),g.block(-11,y,80,22,10,3)).Shape(),T))
  print(key,'built',flush=True)
out10('inputR.csv',chk)
save('J6R',list(new.values()))
new2=dict(zip(new,get('J6R.step'),strict=True))
rows=[]
for k,q in new2.items():
 m,x,y,z=precision(q);dv=m-precision(new[k])[0];old=precision(v[k])[0] if k in v else 0
 assert valid(q)[:2]==(1,True) and abs(dv)<.001
 rows.append(dict(id=k,V=m,delta=dv,g=m*.00785,x=x,y=y,z=z,old_g=old*.00785,net_g=(m-old)*.00785))
out10('J6R.csv',rows)
print('mass',sum(x['net_g']for x in rows),flush=True)
allq={**v,**new2}
boxmap={k:np.array(g.box(q)).reshape(2,3) for k,q in allq.items()}
rows=[];seen=set()
for i,q in new2.items():
 for j,t in allq.items():
  if i==j or (j,i) in seen:continue
  a,b=boxmap[i],boxmap[j]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>0.6:continue
  seen.add((i,j))
  rows.append(dict(i=i,j=j,V=common6(q,t),gap=g.dist(q,t)))
out10('touchR.csv',rows)
print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
assert max(x['V']for x in rows)<1e-5
