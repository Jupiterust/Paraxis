from solver import *
xyz=json.load(open('E:/Paraxis/M4L_20261216/motors.json'))
results=[]
for tag,th in [('R',1.5)]:
 z=np.load(tag+'sol.npz')
 F=z['F'];D=z['D'];R=z['R'];X=z['nodes'];e=z['ear'];w=z['wall']
 assert np.max(abs(F[:48]-loads))<1e-9
 energy=(F*D).sum(0)-z['beam'];err=0
 for i,k in enumerate(mot):
  path=Path('R')
  mat=np.load(str(path)+'seat'+k[1]+'_1.85_pads.npz')
  H=mat['H'][6:,6:];f=np.zeros((48,832))
  eq=loads[6*i:6*i+6].copy()
  for b,ang in enumerate([110,170]):
   a=math.radians(ang);V=np.array([[math.cos(a),0,-math.sin(a)],[0,1,0],[math.sin(a),0,math.cos(a)]])
   y=(np.array(xyz[k])@[0,-41.1,0,1])[1]
   key=k[-1]=='3' or (k[-1]=='2' and b==1)
   rad=14.25 if key else 14.65
   for u,n in enumerate([66.5,77.5]):
    for j,t in enumerate([-rad,rad]):
     q=e[i,b,u,j];pt=V@[n,y,t];r=V@q
     eq[:3]+=r;eq[3:]+=np.cross(pt-P[i],r.T).T
     start=6*(b*4+u*2+j)
     f[start:start+3]=r
     energy-=(q*q/np.array([[1e5],[1e5],[1e4]])).sum(0)
    tm=e[i,b,u,:,:2];ww=w[i,b,u]
    cen=13-((1.5 if key else th)+.1)/2
    assert abs(ww.sum(0)-tm.sum(0)).max()<1e-7 and abs(cen*(ww[1]-ww[0])-rad*(tm[1]-tm[0])).max()<1e-7
   # fixed ear reaction, two support statics with unequal overlap
   forces=e[i,b,:,:,:2]
   total=forces.sum(1);moment=(forces[:,1]-forces[:,0])*rad
   for mode in (['full','left_open','right_open','off'] if key and tag!='R' else ['bare']):
    depth=np.array([1.5 if mode in ['full','right_open']else th,1.5 if mode in ['full','left_open']else th])
    for d,play in [(.1,0),(.1,.04),(.1,-.04),(.11,.06),(.11,-.06)]:
     end=np.array([d+play,d-play]);length=depth-end;h=13-(depth+end)*.5
     W=np.stack([(total*h[1]-moment)/h.sum(),(moment+h[0]*total)/h.sum()],axis=1)
     assert abs(W.sum(1)-total).max()<1e-8 and abs(W[:,1]*h[1]-W[:,0]*h[0]-moment).max()<1e-8
     p=np.linalg.norm(W,axis=2)/6/length[None,:,None]
     sm=np.linalg.norm(forces,axis=2)*(rad-h)[None,:,None]*32*4.5/(math.pi*(4.5**4-(2 if key else 3)**4))
     tau=0;Qn=0;Mt=0
     if mode=='full':
      area=19.8*12-2*np.pi*3.01**2
      pol=19.8*12*(19.8**2+12**2)/12-2*np.pi*3.01**2*(3.01**2/2+5.5**2)
      plate=W*(1.5-th)/length[None,:,None,None]
      Qp=plate.sum(0);M=(plate[1,:,1]-plate[0,:,1])*5.5
      Qn=np.linalg.norm(Qp,axis=1).max();Mt=abs(M).max()
      tau=np.hypot(abs(Qp[:,0])/area+abs(M)*6/pol,abs(Qp[:,1])/area+abs(M)*9.9/pol).max()
     results.append(dict(tag=tag,motor=k,ang=ang,scenario=mode,d=d,play=play,pressure=p.max(),ctrl=p.max((0,1)).argmax(),bend=sm.max(),plate_N=Qn,plate_Nmm=Mt,interface=tau))
  err=max(err,np.max(abs(eq)))
  energy-=(f*np.linalg.solve(H,f)).sum(0)
 balance=sum(shift(p).T@(R+F)[6*i:6*i+6]for i,p in enumerate(X))
 print(tag,'local,energy,global',err,abs(energy).max(),abs(balance).max())
 assert max(err,abs(energy).max(),abs(balance).max())<1e-4
wr('transfer',results)
