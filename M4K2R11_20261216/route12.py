from plate12 import *
wire=get(k4/'fixed/WireEnvelope.step')[0]
pcb=readmotor()[3]
rows=[]
for name,fn in [('S','K12S_local.step'),('R','K12R_local.step'),('L','lock/Lock12.step')]:
 u=get(fn)
 p=u[15];print(name,g.box(p),g.box(wire),g.box(pcb),flush=True)
 for j in range(6):
  for rad in [1.6,2.5,3.0,4.0]:
   for target,xy,stop in [('tie',[53,0,0],-40.0),('frame',[25*3**.5,0,25],-44.1)]:
    v=move(j,bolt(rad,xy,-65,stop))
    for key,z in [('wire',wire),('adapter',p)]:
     rows.append(dict(name=name,j=j,tool=target,r=rad,part=key,near=int(near(v,z)),hit=common6(v,z) if near(v,z) else 0))
 for dy in [-1,-2,-3,-4,-5,-7,-10,-15,-20,-25]:
  q=g.tx(p,xf(np.eye(3),[0,dy,0]))
  for key,z in [('wire',wire)]:rows.append(dict(name=name,j=-1,tool='move',r=dy,part=key,near=int(near(q,z)),hit=common6(q,z)if near(q,z)else 0))
 print(name,sum(vol(v)*(.0027 if i in (0,14,15)else .0014 if i==1 else .00785)for i,v in enumerate(u) if not 16<=i<22),flush=True)
out10('service.csv',rows)
for h in ['move','tie','frame']:
 print(h,[(r['name'],r['j'],r['r'],round(r['hit'],3))for r in rows if r['tool']==h and r['part']=='wire'and r['hit']>1e-6])

