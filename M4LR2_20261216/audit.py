from solver import *
from hashlib import sha256
from zipfile import ZipFile
root=Path('E:/Paraxis/M4L_20261216')
with ZipFile(root/'L01_review.zip')as z:
 assert sha256((root/'L01_review.zip').read_bytes()).hexdigest().upper()=='DC7129629C2F97E626CA1B3328E9B6C366A2AB2360D764AC6AEE7D0491A23C9E'
 c=0
 for line in (root/'SHA256.txt').read_text().splitlines():
  h,f=line.split('  ',1);q=(root/f).read_bytes()
  assert sha256(q).hexdigest().upper()==h and z.read(f)==q
  c+=1
 print('L01 source',c)
xyz=json.load(open(root/'motors.json'))
for tag in 'HCM':
 r=rd('mass'+tag+'W');m=0;Q=np.zeros(3)
 for line in r:
  g=float(line['V'])*(.00785 if line['key'].split('_')[0] in ['pin','clip','washer'] else .0027)
  assert abs(g-float(line['g']))<1e-8
  m+=g;Q+=g*np.array([float(line[k])for k in 'xyz'])
 ad=109.87528411650112
 Q-=ad*np.array([.23243726,0,-.19503802]);m-=ad
 print(tag,'net,allowance,after bay,net center,change incl bat excl rack',m,651.4067310517646-m,651.4067310517646-m-69.76422132514263,Q/m,[1.47225163,.00869467,-9.80047039]+(Q-[0,0,75*m-650*61])/15000)
 z=np.load(tag+'sol.npz')
 F=z['F'];D=z['D'];R=z['R'];X=z['nodes'];e=z['ear'];w=z['wall']
 assert np.max(abs(F[:48]-loads))<1e-9
 energy=(F*D).sum(0)-z['beam']
 err=0
 for i,k in enumerate(mot):
  mat=np.load((tag if tag!='M' else 'C' if k[-1]in '12'else'H')+'seat'+k[-1]+'_2.5_pads.npz')
  H=mat['H'][6:,6:];f=np.zeros((48,832))
  eq=loads[6*i:6*i+6].copy()
  for b,ang in enumerate([110,170]):
   a=math.radians(ang);V=np.array([[math.cos(a),0,-math.sin(a)],[0,1,0],[math.sin(a),0,math.cos(a)]])
   y=(np.array(xyz[k])@[0,-41.1,0,1])[1]
   for u,n in enumerate([66.5,77.5]):
    for j,t in enumerate([-14.65,14.65]):
     q=e[i,b,u,j];pt=V@[n,y,t];r=V@q
     eq[:3]+=r;eq[3:]+=np.cross(pt-P[i],r.T).T
     start=6*(b*4+u*2+j)
     f[start:start+3]=r
     energy-=(q*q/np.array([[1e5],[1e5],[1e4]])).sum(0)
    tm=e[i,b,u,:,:2]
    ww=w[i,b,u]
    assert abs(ww.sum(0)-tm.sum(0)).max()<1e-7 and abs(12.5*(ww[1]-ww[0])-14.65*(tm[1]-tm[0])).max()<1e-7
  err=max(err,np.max(abs(eq)))
  energy-=(f*np.linalg.solve(H,f)).sum(0)
 balance=sum(shift(p).T@(R+F)[6*i:6*i+6]for i,p in enumerate(X))
 print(tag,'local,energy,global',err,abs(energy).max(),abs(balance).max())
 assert max(err,abs(energy).max(),abs(balance).max())<1e-4
 if tag!='M':continue
 mag=lambda x:np.linalg.norm(x,axis=-2)
 ff=e[:,:,:,:,:2,:]
 T=e[:,:,:,:,2,:]
 q=mag(ff)
 print('ear force,pressure,pin shear,axial net station and pin',q.max(),q.max()/13.5,q.max()/(np.pi*(4.5**2-3**2)/4),abs(T.sum((2,3))).max(),abs(T.sum(3)).max())
 root=abs(ff.sum(axis=2)[:,:,:,0])/36+abs(5.5*ff[:,:,0,:,1]+16.5*ff[:,:,1,:,1])/72+abs(5.5*T[:,:,0]+16.5*T[:,:,1])/18
 print('root nominal',root.max(),np.unravel_index(root.argmax(),root.shape))
 # derive worst edge stresses using actual per-wall force
 print('edge-y wall,edge-y ear,edge-n ear',abs(w[:,:,:,:,1]).max()/2/(11.9-3.01),abs(ff[:,:,:,:,1]).max()/6/3.73,abs(ff[:,:,:,:,0]).max()/6/2.93)
 print('wall transverse bore/thin sleeve',mag(w).max()/4.5,mag(w).max()/1.46)
 out=[]
 for th in [1,1.5,2]:
  b=13-th/2;ww=ff.mean(axis=3,keepdims=True)+(ff-ff.mean(axis=3,keepdims=True))*14.65/b
  for bore in [3,2,0]:
   for count in [4,16]:
    out.append(dict(t=th,bore=bore,n=count,wall_local=mag(ww).max()/6/th,pin_local=q.max()*(14.65-b)*32*4.5/(np.pi*(4.5**4-bore**4)),extra_g=count*(2*(19.8*12-2*np.pi*3.01**2)*(th-1)*.0027+2*np.pi*(9-bore**2)/4*35.7*.00785)))
 wr('liner',out)
 for j,rr in enumerate(rd('Mstation')):
  assert abs(float(rr['wall_N'])-mag(w[j//2,j%2]).max())<1e-6
 print('beam moments')
 for i in range(8):
  for b in range(2):
   a=e[i,b].reshape(4,3,-1)
   M=sum(np.cross([x,0,t],p.T).T for x,t,p in zip([-5.5,-5.5,5.5,5.5],[-14.65,14.65]*2,a))
   if i==2 and b==0:print('L3/110 #752',a.sum(0)[:,752],M[:,752])
for r,n in [('readM',138),('readM_E0',509),('readC_E0',509)]:
 p=rd(r);assert len(p)==n and all(int(i['valid']) and abs(float(i['delta']))<.001 for i in p)
assert len(rd('touch'))==458 and all(float(i['hit'])==0 for i in rd('touch')+rd('clear'))
assert min(float(i['d'])for i in rd('fit'))>.1999 and len(rd('fit'))==7352 and max(float(i['V'])for i in rd('against'))<1e-6
assert len(rd('bay/exact'))==11616 and min(float(i['gap'])for i in rd('bay/exact'))>13.33
print('bay exact,frame fit,hardware clearance passed scoped checks')

