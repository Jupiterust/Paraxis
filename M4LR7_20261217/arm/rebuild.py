from kit import *
from armE import ax,loft,poly,rx,BRepOffsetAPI_ThruSections
import sys
def fork(x):
 rings=[]
 for l in (x,x+20):
  rings.append(g.union(ax(l-3,l+3,9),g.block(l-3,5,-6,6,11,12)))
 out=g.union(g.union(rings[0],g.block(x-3,12,-6,x+23-(x-3),6,12)),rings[1])
 return g.cut(out,ax(x-5,x+25,6))
def make(i,delta):
 start=90.4
 h=fork(start);Q=xf(rx(np.deg2rad(60.))@np.diag([1.,-1.,-1.]))
 tb=json.loads(Path('E:/Paraxis/M4K2_20261216/final_profile.json').read_text())['L'+str(i)]
 for j,row in enumerate(tb[2:5]):
  row[3]-=1.5
  row[2]+=delta*[.5,1,1][j];row[3]+=delta*[.5,1,1][j]
 stem=g.cut(g.union(ax(82 if i==2 else 66,96 if i==2 else 80,12),loft(tb[:5])),ax(55,102,9))
 stem=g.tx(stem,np.linalg.inv(Q))
 builder=BRepOffsetAPI_ThruSections(True,True,1e-7)
 builder.AddWire(poly(16,start+10,22,12))
 builder.AddWire(poly(22,86,16,13+delta*.33))
 builder.AddWire(g.TopoDS.Wire(g.tx(poly(*tb[4]),np.linalg.inv(Q))));builder.Build();assert builder.IsDone()
 return g.tx(g.union(g.union(h,builder.Shape()),stem),Q)
if __name__=='__main__':
 tag=sys.argv[1]
 data=[]
 for i in [2,3]:
  q='C'+str(i);v=get(q+'.step')[0];old=make(i,0)
  print(q,precision(old),precision(v),common6(old,v),flush=True)
  assert abs(precision(old)[0]-precision(v)[0])<.01
  w=make(i,float(sys.argv[2]))
  m=np.array(json.load(open('mount.json'))[q])
  save(tag+q,[w]);save('L'+tag+q,[g.tx(w,m)])
  for k,b in [(q,v),(tag+q,w)]:
   V,*C=precision(b);data.append(dict(id='LA'+q,local=k+'.step',V=V,m_g=V*.0027,x=C[0],y=C[1],z=C[2]))
   print(data[-1],flush=True)
 out10(tag+'_mass.csv',data)

