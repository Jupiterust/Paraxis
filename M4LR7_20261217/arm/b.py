from variant import *
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
import sys
rad=float(sys.argv[1])
rows=[]
for i in (2,3):
 k='C'+str(i);v=get('A'+k+'.step')[0];m=np.array(json.load(open('mount.json'))[k])
 q=g.tx(v,np.linalg.inv(Q))
 u=ShapeUpgrade_UnifySameDomain(q,True,True,False);u.Build();q=u.Shape()
 tool=BRepFilletAPI_MakeFillet(q)
 e=next(e for e,p in examine(q) if np.max(abs(p[:,:2]-[87.4,17.05263158]))<1e-6)
 tool.Add(rad,e);tool.Build()
 assert tool.IsDone()
 w=g.tx(tool.Shape(),Q); print(k,precision(w),valid(w),flush=True)
 save('B'+k,[w]);save('LB'+k,[g.tx(w,m)])
 V,*C=precision(w);rows.append(dict(id='LA'+k,local='B'+k+'.step',V=V,m_g=V*.0027,x=C[0],y=C[1],z=C[2],rad=rad))
out10('B_mass.csv',rows)

