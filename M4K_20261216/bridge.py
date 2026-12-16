from src import *
def rx(a):
 c,h=np.cos(a),np.sin(a);return np.array([[c,-h,0],[h,c,0],[0,0,1]])
def cut24(pts):
 tri=pts.reshape(-1,3,3);out=[]
 for i in range(3):
  x,y=tri[:,i],tri[:,i-1]
  ok=(np.linalg.norm(x[:,1:],axis=1)<24)&(np.linalg.norm(y[:,1:],axis=1)>24)
  for u,v in zip(x[ok],y[ok]):
   d=v-u;w=u[1:]@d[1:];j=d[1:]@d[1:]
   out.append(u+d*(np.sqrt(w*w+j*(576-u[1:]@u[1:]))-w)/j)
 return np.array(out)
def segment_gap(u,v,grid):
 # valid separating direction per triangle
 d=v-u;p=grid.reshape(-1,3,3)
 q=p.mean(axis=1)-u
 b=q-np.clip((q@d)/(d@d),0,1)[:,None]*d
 b/=np.maximum(np.linalg.norm(b,axis=1)[:,None],1e-10)
 gaps=np.einsum('ijk,ik->ij',p-u,b).min(1)-np.maximum(0,b@d)
 bad=gaps<=10
 if bad.any():
  pts=np.concatenate((p[bad]-u,p[bad]-v),axis=1)
  x=pts.mean(1);lo=gaps[bad]
  for _ in range(80):
   proj=np.einsum('ijk,ik->ij',pts,x)
   lo=np.maximum(lo,proj.min(1)/np.maximum(np.linalg.norm(x,axis=1),1e-15))
   if min(lo)>10:break
   delta=pts[np.arange(len(pts)),proj.argmin(1)]-x
   x+=np.clip(-(delta*x).sum(1)/np.maximum((delta**2).sum(1),1e-20),0,1)[:,None]*delta
  gaps[bad]=lo
 return gaps.min()
out=[];poses=[];st=[];local={}
for name,t in scenes.items():
 parts={k:world(t,k) for k in roles}
 for side in 'LR':
  o,r,th=frame(t,side)
  for j,a,prefix in [('C',0,''),('D',th,'G2_')]:
   R=r@rx(a);own=[side+'.'+prefix+'L'+i for i in '23'];b=[]
   for k,s1 in zip(own,[93,69]):
    c=cut24((parts[k]-o)@R);v=c.mean(axis=0);rad=v[1:]/np.linalg.norm(v[1:]);v[1:]=24*rad
    u=np.r_[s1,11*rad]
    poses.append(dict(scene=name,side=side,arm=j,k=k,s=s1,smin=c[:,0].min(),smax=c[:,0].max(),x=v[0],y=v[1],z=v[2],dx=v[0]-s1,length=np.linalg.norm(v-u),radius=np.linalg.norm(c-v,axis=1).max()))
    if name=='E0' and side=='L':local[k]=(u,v)
    b.append((u,v))
    for target in roles:
     if target in own:continue
     gap=segment_gap(o+R@u,o+R@v,parts[target])
     out.append(dict(scene=name,k=k,target=target,margin6=gap-6,margin9=gap-9))
   # pair envelope lower bound via transverse separating axis
   (x,y),(m,n)=b;h=x-m;h/=np.linalg.norm(h)
   poses[-1]['split']=min(h@x,h@y)-max(h@m,h@n)-18
   poses[-2]['split']=poses[-1]['split']
save('bridge_pose.csv',poses);save('bridge_clear.csv',out)
print(poses[:4],min(q['split'] for q in poses))
for key in ('margin6','margin9'):
 print(min(out,key=lambda q:q[key]),sum(q[key]<=0 for q in out))
for q in csv.DictReader(open('reactions.csv',encoding='utf-8-sig')):
 if q['D']!='14' or q['d']!='8':continue
 j=q['arm']
 for i,idx in [(2,2),(3,1)]:
  name='L.'+('G2_' if j=='D' else '')+'L'+str(i)
  u,v=local[name];s1=u[0]
  F=math.hypot(float(q['R%dj'%idx]),float(q['R%dn'%idx]))
  A=abs(float(q['axial']))
  for thick,width in [(6,10),(10,14)]:
   # x axial, y radial web axis, z tangential at r24 end. Fx and radial induce out-of-plane bending.
   K=abs(s1-v[0]);W1=width*thick**2/6;W2=thick*width**2/6
   st.append(dict(id=q['id'],branch=name,t=thick,w=width,heavy=F,A=A,arm=K,bend_Nm=K*F/1000,normal_bound=24*A/W1+F*math.hypot(K/W1+1/(thick*width),24/W2),torsion_Nm=K*F/1000))
save('web.csv',st)
for k in local:
 print(k,[(max(float(q['normal_bound']) for q in st if q['branch']==k and q['t']==t and (int(q['id'])<96)==f)) for f in [True,False] for t in [6,10]])
