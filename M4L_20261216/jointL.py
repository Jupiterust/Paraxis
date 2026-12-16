from rails import *
def norm(a):return np.linalg.norm(a,axis=0)
def peak(a):
 i,k=np.unravel_index(a.argmax(),a.shape);return round(a[i,k],6),mot[i//2],int(args[i%2]*180/np.pi),int(k)
for tag in ('','B'):
 a=np.load(tag+'sol.npz');F=a['F'];R=a['R'];K=a['K'];D=a['D'];X=a['nodes']
 E=(D*F).sum(0)
 V=np.array([shift(x)for x in X])
 assert abs(np.einsum('nki,nks->is',V,(R+F).reshape(-1,6,832))).max()<1e-5
 j=a['react'];out=[]
 for i,k in enumerate(mot):
  C=P[i];eq=loads[i*6:i*6+6].copy()
  for z,o in enumerate(directions):
   ix=2*i+z;y=next(p[1]for p in X[8:] if abs(p[1]-C[1])<1.01)
   m=o*61+[0,y,0]
   eq+=shift(m-C).T@j[ix]
   b=np.array([o,[0,1,0],np.cross(o,[0,1,0])])
   f=b@j[ix,:3];M=b@j[ix,3:]
   w=22;l=8;A=w*l
   shear=np.linalg.norm(f[1:],axis=0)/A+abs(M[0])*np.hypot(w,l)*6/(A*(w*w+l*l))
   slope=abs(M[1])*6/w+abs(M[2])*6/l
   normal=(abs(f[0])+slope)/A
   demand=np.maximum(f[0]+slope,0)
   for case in range(832):
    out.append(dict(id=case,station=k,deg=round(np.rad2deg(args[z])),normal=normal[case],shear=shear[case],cover=demand[case],**{col:d[case] for col,d in zip(['Fn','Fy','Ft','Mn','My','Mt'],[*f,*M])}))
  assert abs(eq).max()<1e-4,(k,abs(eq).max())
 wr(tag+'joint',out)
 for key in ['normal','shear','cover']:
  print(tag,key,max(out,key=lambda r:r[key]))
 # reconstruct compliance by summing element energy and interface virtual work
 se=np.zeros(832)
 for i,k in enumerate(mot):
  mat=np.load(tag+'seat'+k[1]+'_2.2_pads.npz');f=np.vstack((loads[6*i:6*i+6],j[i*2],j[i*2+1]))
  H=mat['H'][6:,6:];se+=(f[6:]*np.linalg.solve(H,f[6:])).sum(0)
 assert max(abs(E-se-a['beam']))<1e-4
 print('energy discrepancy',max(abs(E-se-a['beam'])), 'force equilibrium',abs((R+F).reshape(-1,6,832)[:,:3].sum(0)).max())
 for lo,hi in [(0,768),(768,800),(800,832)]:
  # relative displacement and rotation compared at common O not endpoints
  mo=[]
  for i,k in enumerate(mot):
   x=np.array([0,(-125 if i<4 else 125),0])
   mo.append(shift(x-X[i])@D[6*i:6*i+6,lo:hi])
  q=np.array([mo[i]-mo[i+1]for i in (0,2,4,6)])
  print('at hip',lo,norm(q[:,:3].transpose(1,0,2)).max(),np.rad2deg(norm(q[:,3:].transpose(1,0,2))).max())
 dat=rd('frame'+tag)
 def moment(x):return float(x['grams'])*np.array([1,*[float(x[q]) for q in 'xyz']])
 inc=sum(map(moment,dat))-sum(moment(q)for q in rd('mass/parts')if q['group']=='adapter')
 print('net frame',inc[0],inc[1:]/inc[0],651.40673105176-inc[0], 'cg from A',np.array([1.47225163,.00869467,-9.80047039])+(inc[1:]-inc[0]*np.array([0,0,75]))/15000)
 print('balance x at full use',(-22083.7744-inc[1])/(651.40673105176-inc[0]))

