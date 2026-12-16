from auditCAD import *
f=readframe('B')
rows=[]
for k,T in A.items():
 sg=-T[1,1];other='R4' if k=='L3' else 'L3' if k=='R4'else k[0]+('2' if k[1]=='1'else '1')
 for j in range(6):
  h=np.array(g.box(local[16+j]));x,_,z=(h[:3]+h[3:])/2
  for sep in ((0,12,18) if k in ('R4','L3') else (0,)):
   for L in (8,20,25):
    v=g.tx(bolt(3,[x,0,z],-44.1-L,-44.1),T)
    a=g.tx(f['seat'+other],xf(np.eye(3),[0,sg*sep,0]))
    rows.append(dict(k=k,j=j,sep=sep,L=L,other=other,hit=common6(v,a),d=g.dist(v,a)))
out10('backtool2.csv',rows)
for typ in ('center','same','outside'):
 for L in (8,20,25):
  for sep in (0,12,18):
   q=[r for r in rows if r['sep']==sep and r['L']==L and ('center' if r['k'] in ['L3','R4'] else 'same'if r['k'][1]in '12'else 'outside')==typ]
   if q:print(typ,L,sep,sum(r['hit']>1e-6 for r in q),min(r['d']for r in q))
# Fix side modules in E0, remove heads, cables and rails. Movement is along each mounting axis.
for k,T in A.items():
 d=-T[1,1];x=np.array(g.mesh(f['seat'+k])).reshape(-1,3)
 a=pts(x,np.linalg.inv(T));front=a[a[:,1]>-40.099]
 print(k,'front extension radial lower plane',min(np.linalg.norm(front[:,::2],axis=1)))


