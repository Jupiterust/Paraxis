from model6 import *
rows=[];tips=[];lock=[]
for label in ['12nom','12drag15','12drag1000','12soft','15nom']:
 v0=np.load(label+'.npz');ix=v0['ix'];flip=v0['flip'];G=v0['f']
 B=base(1.85,1e4,1e3) if label.endswith('soft')else base()
 T=abs((B[1]@G)[...,2,:].sum(3))
 for mir in [0,1]:
  t=T[...,flip==mir];ind=np.unravel_index(t.argmax(),t.shape)
  for r in rd('lock/axial'):
   arm=float(r['arm']);b=float(r['width']);h=float(r['t'])
   kk=np.sqrt(36*arm**2/(b*h*h)**2+6.75/(b*h)**2)
   assert abs(kk-float(r['vm_N']))<1e-8
   lock.append(dict(label=label,mirror=mir,state=r['state'],mode=r['mode'],T=t.max(),vm=kk*t.max(),motor=mot[ind[0]],station=110+60*ind[1],pin=ind[2],id=ix[flip==mir][ind[3]]))
 for pose,i,j in poses:
  for mir in [0,1]:
   I=np.where((ix>=i)&(ix<j)&(flip==mir))[0]
   r=model(pose,mir)[-1]
   for k,d0 in enumerate(r):
    O=np.r_[0,-125 if k<2 else 125,0]
    for l in [0,1]:
     m=2*k+l;f=G[m*6:m*6+6,I]
     F=f[:3];ax=d0@F;V=norm(F-np.outer(d0,ax))
     arm=73 if l else 89
     def moment(x):
      T0=f[3:]+np.cross(P[m]-O-x*d0,F.T).T
      return norm(T0-np.outer(d0,d0@T0))
     M=moment(arm)
     tips.append(dict(label=label,mir=mir,motor=mot[m],pose=pose,axial=abs(ax).max(),radial=V.max(),bend=M.max(),sum_min=np.maximum(V,M/7).max(),p_min=np.maximum(V/(14*14),4*M/(14*14**2)).max(),id=ix[I[M.argmax()]]))
     if not l:continue
     for x in ([80.48,81.70]if k>=2 and label.startswith('12')else [80.75,81.97]):
      Aload=np.maximum(abs(ax),abs(v0['W'][k,I]))
      for D in [13.,13.2,13.4,13.6,14.]:
       W=np.pi*(D**4-8**4)/32/D;A=np.pi*(D*D-64)/4
       sn=moment(x)/W+Aload/A;vm=np.hypot(sn,2*np.sqrt(3)*V/A)
       u0=vm.argmax()
       seat=7-D/2-.03
       rows.append(dict(label=label,mir=mir,pose=pose,motor=mot[m],x=x,D=D,vm=vm.max(),id=ix[I[u0]],bend=moment(x)[u0],axial=Aload[u0],shear=V[u0],overlap=seat-.12 if D<14 else '',pressure150=150/(np.pi*(49-(D/2+.03)**2)-seat*.2) if D<14 else ''))
wr('section',rows);wr('eye6',tips);wr('lock6',lock)
for D in [13.,13.2,13.4,13.6,14.]:
 r=max([t for t in rows if t['D']==D and t['label']=='12nom'],key=lambda t:t['vm'])
 print(D,r['motor'],r['id'],r['x'],r['vm'],r['overlap'],r['pressure150'])
for label in ['12nom','12drag15','12soft','15nom']:
 s=[t for t in tips if t['label']==label];a=max(s,key=lambda t:t['p_min'])
 print(label,'eye peak',a['motor'],a['p_min'],a['sum_min'],a['id'])
for t in lock:
 if t['label']=='12nom'and t['mirror']:print(t['mode'],t['motor'],t['station'],t['T'],t['vm'])

