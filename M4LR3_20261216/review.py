from solver import *
import hashlib, zipfile
B=Path('E:/Paraxis/M4LR2_20261216')
hs=lambda b:hashlib.sha256(b).hexdigest().upper()
assert hs((B/'L02_review.zip').read_bytes())=='3E4A50FE5A7053027D23C18B6A114B78FCAB165642F9CDF88BAD1110363BF181'
with zipfile.ZipFile(B/'L02_review.zip')as z:
 for line in (B/'SHA256.txt').read_text().splitlines():
  h,k=line.split('  ',1);data=(B/k).read_bytes();assert hs(data)==h and z.read(k)==data
 print('L02 verified',len(z.namelist()))
xyz=json.load(open('E:/Paraxis/M4L_20261216/motors.json'))
g0=651.4067310517646
qs=np.zeros(3);ms=0
for t in rd('tray/split')[5:]:
 g=float(t['V'])*.0027;ms+=g;qs+=g*np.array([float(t[k]) for k in ('cx','cy','cz')])
 assert abs(g-float(t['g']))<1e-7
print('tray',ms,qs/ms)
mass=[];results=[]
for tag,th in [('S',.8),('T',1),('U',.9),('I',1.5)]:
 if tag!='U':
  r=rd('mass'+tag);m=0;Q=np.zeros(3)
  sums={}
  for line in r:
   g=float(line['V'])*(.00785 if line['key'].startswith(('pin','clip','washer'))else .0027)
   assert abs(g-float(line['g']))<1e-8
   m+=g;Q+=g*np.array([float(line[k])for k in 'xyz'])
   lab=line['key'].split('_')[0][:4];sums[lab]=sums.get(lab,0)+g
  ad=109.87528411650112
  Q-=ad*np.array([.23243726,0,-.19503802]);m-=ad
  print(tag,sums,'net,remaining,after tray,net CG,delta inc tray',m,g0-m,g0-m-ms,Q/m,[1.47225163,.00869467,-9.80047039]+(Q+qs-[0,0,75*(m+ms)-650*61])/15000)
  for x in rd('E:/Paraxis/M4L_20261216/mass/budget'):
   for case in ['allow_frame_etc','allow_after_OCD','allow_no_credit']:
    rest=float(x[case])-m-ms
    mass.append(dict(model=tag,prior=x['case'],N16add=x['n16_extra_total'],allocation=case,frame=m,tray=ms,remaining=rest,motor_equivalent_g=780+rest/8))
 z=np.load(tag+'sol.npz')
 F=z['F'];D=z['D'];R=z['R'];X=z['nodes'];e=z['ear'];w=z['wall']
 assert np.max(abs(F[:48]-loads))<1e-9
 energy=(F*D).sum(0)-z['beam'];err=0
 for i,k in enumerate(mot):
  path=Path('.')/'D' if k[-1]in '23' else B/('C' if k[-1]=='1'else'H')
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
   for mode in (['full','left_open','right_open','off'] if key and tag!='I' else ['bare']):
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
 for mode in ['full','bare','left_open','right_open','off']:
  q=[x for x in results if x['tag']==tag and x['scenario']==mode]
  if not q:continue
  print(tag,mode,max(q,key=lambda x:x['pressure'])['motor'],*(round(max(x[i] for x in q),3)for i in ['pressure','bend','plate_N','plate_Nmm','interface']))
wr('transfer',results);wr('budget',mass)


