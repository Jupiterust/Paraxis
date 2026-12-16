import sys
from pathlib import Path
e=Path('E:/Paraxis')
k=e/'M4K_20261216';r3=e/'M4J2R3_20261216'
sys.path.insert(0,str(k))
from geom import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
old=list(walk(read(r3/'DP04.step'),TopAbs_SOLID))
L=418.5042041589329
tr=np.diag([-1.,-1.,1.,1]);tr[0,3]=L
rev=lambda v:tx(v,tr)
def cx(r,l,b):return cyl(r,0,b-l,l,axis=(1,0,0))
def cone(x,y,r,s):
 return BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(x,0,0),gp_Dir(1,0,0)),r,s,y-x).Shape()
def simple(p):
 w=ShapeUpgrade_UnifySameDomain(p,True,True,False);w.Build()
 t=w.Shape()
 assert len(list(walk(t,TopAbs_SOLID)))==1 and BRepCheck_Analyzer(t).IsValid()
 return t
def shape(r,B):
 # Rebuild male and female from clean local ends; free seat nominal.
 f=cut(old[0],cut(cx(15,39,50.01),cx(5.48,35,51)))
 tip=union(cone(39,43,7,r),cx(r,43,50))
 pocket=cut(block(44.8,-12,-B/2-.01,6,24,B+.02),cx(5.48,44,52))
 f=simple(cut(union(f,tip),pocket))
 t=cut(cut(old[2],cx(15,44,58)),cx(15,L-58,L-44))
 end=union(cx(r,45,54),cone(54,58,r,7))
 end=cut(end,cx(5.5,44,59))
 for z in [-12,B/2]:end=cut(end,block(44,-12,z,6,24,12-B/2))
 t=simple(union(union(t,end),rev(end)))
 return [f,rev(f),t]
tables=list(csv.DictReader((e/'M4J_20261216/host/poses.csv').open(encoding='utf-8-sig')))
T=np.eye(4)
T[0,3]=200.5495503844436
t=tables[-4]
c=-float(t['DP_x']);s=-float(t['DP_y'])
T[:2,:2]=[[c,-s],[s,c]]
host=list(walk(read(k/'K01_F0_L.step'),TopAbs_SOLID))
for i in range(3):
 assert max(abs(np.array(box(tx(old[i],T)))-box(host[126+i])))<1e-5
host=host[:126]+host[129:]
A={i:box(q) for i,q in enumerate(host)}
results=[]
for D,B in ((18,8),(16,8),(20,8),(18,9)):
 parts=shape(D/2,B);delta=sum(mass(v)-mass(x) for v,x in zip(parts,old))*.0027
 print(D,B,delta)
 for i,g in enumerate(parts):
  q=tx(g,T);b=box(q)
  for j,u in enumerate(host+[tx(x,T) for x in parts[i+1:]]):
   h=A[j] if j in A else box(u)
   if max(max(h[v]-b[v+3],b[v]-h[v+3]) for v in range(3))>5:continue
   x=BRepAlgoAPI_Common(q,u)
   assert x.IsDone()
   mm3=mass(x.Shape())
   results.append(dict(D=D,B=B,part=i,host=(j if j<126 else j+3) if j<len(host) else 'candidate'+str(i+1+j-len(host)),extra_g=delta,vol=mm3,gap=dist(q,u)))
   if mm3>1e-6: print('issue',results[-1])
 if (D,B)==(18,8):
  parts+=old[3:]
  w=STEPControl_Writer();w.Transfer(compound(parts),STEPControl_AsIs)
  assert int(w.Write('DP05.step'))==1
  q=read(Path('DP05.step'))
  assert len(list(walk(q,TopAbs_SOLID)))==13 and BRepCheck_Analyzer(q).IsValid()
  diffs=[mass(v)-mass(u) for v,u in zip(walk(q,TopAbs_SOLID),parts)]
  print("volume",mass(q),diffs)
  assert max(abs(x) for x in diffs)<1.e-6
  Path('DP05.json').write_text(json.dumps({n:mesh(t) for n,t in zip(['P_NewFork','D_NewFork','Tube'],parts)}))
with Path("cad.csv").open("w",encoding="utf-8-sig",newline="") as f:
 w=csv.DictWriter(f,list(results[0]));w.writeheader();w.writerows(results)
assert max(abs(r["vol"]) for r in results)<1e-6
