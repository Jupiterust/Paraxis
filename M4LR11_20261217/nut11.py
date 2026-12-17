"""J11N turned shaft + sleeve + castellated nut. Thread & cotter shank represented by interface envelopes."""
from geom11 import *
def build(k,base):
 T=axis(*k)
 a,b=(65.42,81.95) if k[0]=='L' else (65.95,81.42)
 # Replace full old section up to s=83 (incl. groove). Maintain bore radius 4.
 shaft=g.cut(g.tx(base,np.linalg.inv(T)),g.block(-25,-25,50,50,50,33))
 assert abs(np.min(np.array(g.mesh(shaft)).reshape(-1,3)[:,2])-83)<1e-3
 neck=g.union(g.ring(7,3.7,b,83-b),g.ring(6,3.7,a,b-a+.2))
 neck=g.union(neck,g.ring(5.50,3.7,a-6.35,6.50))
 neck=g.cut(neck,g.cyl(.675,a-4.8,24,-12,0,(1,0,0)))
 neck=simple(g.cut(neck,g.cyl(4,52,32)))
 shaft=g.tx(simple(g.union(shaft,neck)),T)
 sleeve=g.union(g.ring(7,6.01,a,b-a),g.ring(10,6.01,b-1.37,1.37))
 nut=g.ring(10,5.51,a-6,6)
 for t in [0,np.pi/3,2*np.pi/3]:
  R=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1.]])
  nut=g.cut(nut,g.tx(g.block(-12,-.80,a-6.3,24,1.6,2.65),xf(R,[0,0,0])))
 pin=g.cyl(.6,a-4.8,20,-10,0,(1,0,0))
 return {k+'_monobloc':shaft,**{k+'_'+name:g.tx(simple(q),T) for name,q in [('sleeve',sleeve),('nut',nut),('lock',pin)]}}
if __name__=='__main__':
 old=loadset(d/'L10R_E0');new={};deleted=[]
 for k in ['LC','LD','RC','RD']:
  new.update(build(k,old[k+'_monobloc'][0]))
  for suffix in ['washer','thrust','thrust2','half1','half2','monobloc']:
   i=k+'_'+suffix
   deleted.append(dict(id=i,g=.00785*float(old.pop(i)[1]['V'])))
 out10('nutRemoved.csv',deleted)
 for k,q in new.items():assert valid(q)[:2]==(1,True),(k,valid(q))
 save('J11N',list(new.values()));ar=[];parts={k:q for k,(q,x) in old.items()}
 for (k,q),v in zip(new.items(),get('J11N.step'),strict=True):
  V,*c=precision(v);diff=V-precision(q)[0]
  assert valid(v)[:2]==(1,True) and abs(diff)<1e-6,(k,diff)
  parts[k]=v
  ar.append(dict(id=k,V=V,g=.00785*V,err=diff))
 out10('J11N.csv',ar)
 print('delta',sum(z['g']for z in ar)-sum(z['g']for z in deleted),flush=True)
 box={k:np.array(g.box(q)).reshape(2,3)for k,q in parts.items()};out=[]
 for i,j in combinations(parts,2):
  if i not in new and j not in new:continue
  a,b=box[i],box[j]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-5:continue
  out.append(dict(i=i,j=j,V=common6(parts[i],parts[j])))
  if out[-1]['V']>1e-6:print(out[-1],flush=True)
 out10('nutPairs.csv',out)
 print(len(out),max(out,key=lambda r:r['V']),flush=True)

