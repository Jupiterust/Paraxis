from float5 import *
import hashlib,zipfile
sha=lambda b:hashlib.sha256(b).hexdigest().upper()
for source,name,sig in [(cc,'L03','636EEA08A7B3AE8064BFA2C5B9C00F42EA1EC06EBD477842B6B41D2A06391A94'),(d,'L04','5E6ECF1439B9AD11172BBB7AADBEE37B27A3801FD7D0E2A8F7D029DA4AB833F1')]:
 pack=source/(name+'_review.zip');assert sha(pack.read_bytes())==sig
 lines=(source/'SHA256.txt').read_text().splitlines()
 with zipfile.ZipFile(pack)as zip:
  for pair in lines:
   h,k=pair.split('  ',1);v0=(source/k).read_bytes();assert h==sha(v0) and zip.read(k)==v0
 print(name,len(lines))
h0,ear,x,K,U=support('');z=np.load(cc/'Isol.npz')
assert abs(K-z['K']).max()<1e-7 and abs(U@loads-z['D']).max()<1e-7 and abs(ear@loads-z['ear']).max()<1e-7
print('baseline',abs(K-z['K']).max(),abs(U@loads-z['D']).max(),abs(ear@loads-z['ear']).max())
port=[];cases=[];joint=[];mix=[]
for tag in ['I','V3','Ip','V3p']:
 z=np.load(tag+'.npz');S=z['H']+z['Hp'];u=z['u'];q=z['f2'];w=z['D'];K=z['K'];X=z['X']
 # reconstruct frame balance against applied loads independently of constraint multipliers
 R=K@w;R[:48]-=q
 free=np.flatnonzero(abs(X[:,1])>.001)
 net=np.vstack([shift(x)for x in X]).T@(K@w)
 err=max(abs(net).max(),abs(R.reshape(-1,6,832)[free]).max())
 assert err<1e-5
 dual=abs((u*(loads-q)).sum(0)).max()
 assert dual<1e-6
 for j in range(8):
  ang=[110,170];torque=q[j*6:j*6+6].copy()
  for a,b in enumerate(ang):
   n=np.array([np.cos(np.radians(b)),0,np.sin(np.radians(b))]);V=np.stack([n,[0,1,0],np.cross(n,[0,1,0])],1)
   y=(np.array(mount[mot[j]])@[0,-41.1,0,1])[1]
   t=14.25 if j%4==2 or j%4==1 and a==1 else 14.65
   for p in [0,1]:
    for m in [0,1]:
     force=V@z['ear'][j,a,p,m]
     r=V@[66.5+11*p,y,(2*m-1)*t]
     torque[:3]+=force;torque[3:]+=sk(r-X[j])@force
  assert abs(torque).max()<1e-5
  t=q[j*6:j*6+6];f=norm(t[:3]);r=norm((loads[j*6:j*6+6]-t)[:3])
  dif=np.kron(np.eye(2),np.array(mount[mot[j]])[:3,:3]);delta=dif@(hp['P3']-hp['stock'])@dif.T
  power=(t*(delta@t)).sum(0)
  port.append(dict(tag=tag,motor=mot[j],F=f.max(),fid=f.argmax(),dF=r.max(),rid=r.argmax(),M=norm(t[3:]).max(),My=abs(t[4]).max(),p3work=power.max(),pid=power.argmax(),balance=abs(torque).max()))
  for a in [0,1]:
   ax=abs(z['ear'][j,a,:,:,2].sum(1));wall=norm(z['wall'][j,a])
   joint.append(dict(tag=tag,motor=mot[j],beam=ang[a],axial=ax.max(),case=ax.max(0).argmax(),wing=ax.max()*7.33748830104,even=ax.max()*3.66874415052,wall=wall.max()/8.4))
 # construct null-space using independent input geometry, located centre offset and two-circle implicit derivative
 worst=0;control=0;peak=0
 for pose,lo,hi in poses:
  for mask,bits in enumerate(product([0,1],repeat=4)):
   ix=np.arange(lo+mask,hi,16)
   ray=geometry(pose)[2];a=[];pr=[];pl=[]
   eye=np.eye(48).reshape(8,6,48)
   for side,j in [('L',0),('R',4)]:
    O=np.array([0,125 if j else -125,0])
    T=[shift(O-P[m])[:3]@eye[m] for m in range(j,j+4)]
    v=[];ds=[]
    for pair in range(2):
     k=j//2+pair;m=2*pair;r=ray[k]
     a.extend((np.eye(3)-np.outer(r,r))@(T[m]-T[m+1]))
     v.append(T[m+1-bits[k]])
     ax=[xyz(t,'u') for t in axes if t['side']==side and t['pose']==pose and t['group']=='CD'[pair]]
     ds.append(np.linalg.solve(np.vstack([*ax,r]),np.array([r@sk(ax[0])@eye[j+m,3:],r@sk(ax[1])@eye[j+m+1,3:],np.zeros(48)])))
    c,g=ray[j//2:j//2+2];n=unit(np.cross(c,g));a.append(n@(v[0]-v[1]))
    dc,dg=ds
    dn=(np.eye(3)-np.outer(n,n))@(sk(c)@dg-sk(g)@dc)/np.linalg.norm(np.cross(c,g))
    C=c*381.2954252;D=g*150;L=np.linalg.norm(D-C);e=(D-C)/L
    h=(L*L+200.54955038**2-418.50420416**2)/(2*L)
    b=h*e-np.sqrt(200.54955038**2-h*h)*np.cross(n,e)
    J=np.vstack([unit(b),unit(b+C-D),n])
    p=v[0]+381.2954252*dc
    dp=np.linalg.solve(J,np.vstack([J[0]@p,J[1]@(v[1]+150*dg),n@v[0]-(C+b)@dn]))
    pr.append(p+(dp-p)*533.8577669/200.54955038)
    t=np.hstack([shift(P[m]-O).T for m in range(j,j+4)])
    assert np.max(abs(t@(q-loads)[6*j:6*j+24,ix]))<1e-6
   Z=null_space(np.array(a),rcond=1e-10);assert Z.shape==(48,38)
   Kc=np.linalg.inv(S);uu=Z@np.linalg.solve(Z.T@Kc@Z,Z.T@loads[:,ix])
   worst=max(worst,abs(uu-u[:,ix]).max())
   control=max(control,abs(Kc@uu-q[:,ix]).max())
   peak=max(peak,abs(np.array(pr)@uu-z['E'][:,:,ix]).max())
   cases.append(dict(tag=tag,pose=pose,mask=mask,E=norm(z['E'][:,:,ix]).max(),F=norm(q[:,ix].reshape(8,6,-1)[:,:3]).max(),Dslide=abs(np.einsum('ij,ijk->ik',ray,(geometry(pose)[0]@uu).reshape(4,3,-1))[1::2]).max(),axial=abs(z['ear'][...,2,:].sum(3)[...,ix]).max()))
  assert worst<1e-6 and control<1e-4 and peak<1e-6
 print(tag,'balance work nullQ nullF E',err,dual,worst,control,peak,flush=True)
wr('port',port);wr('joint',joint);wr('cases',cases)

