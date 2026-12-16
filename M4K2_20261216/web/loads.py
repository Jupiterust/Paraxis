from axes import *
loads=read('wide.csv')
supports=[q for q in read('reactions.csv') if q['D']=='14' and q['d']=='8']
ee=np.array([1.,0.,0.])
cross=lambda a,b:np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def mag(v):return np.linalg.norm(v)
def run():
 rows=[];poses=read('bridge_pose.csv')
 ax0={};xyz=[]
 for p in poses[:8]:
  a,v,sv=hinge(p);ax0[p['k']]=a
  t=scenes['E0'];o,r,th=frame(t,p['side']);m=world(t,p['k'])-o
  sn=m@a;rad=np.linalg.norm(m-np.outer(sn,a),axis=1)
  xyz.append(dict(branch=p['k'],angle=np.rad2deg(np.arccos(v[0])),sx=v[0],sy=v[1],sz=v[2],S2=sv[1],S3=sv[2],minr=rad.min(),smin=sn[rad<3.1].min(),smax=sn[rad<3.1].max()))
 put('axes.csv',xyz)
 for q in supports:
  i=int(q['id']);r=loads[i];side=r['side'];j=q['arm']
  name=r['case'] if r['case'] in scenes else 'II_L_080';t=scenes[name]
  arm=[p for p in poses if p['arm']==j and p['side']==side and p['scene']==name]
  s=np.array([float(p['s']) for p in arm]);assert list(s)==[93,69]
  dirs=[]
  for p in arm:
   k=p['k'];w=mapR(k,t)@mapR(k,scenes['E0']).T@ax0[k];u=basis(p,t).T@w
   dirs.append(u)
  A=np.array(dirs)[:,1:].T;assert abs(np.linalg.det(A))>.1
  old=np.array([[-float(q['R%dj'%v]),float(q['R%dn'%v])] for v in (2,1)])
  F=old.sum(0);W=s@old
  exact=A.T*np.linalg.solve(A,W)[:,None];mu=(s.prod()*(exact.T@(1/s)-F))/s.sum()
  new=(exact-mu)/s[:,None]
  assert max(mag(new.sum(0)-F),mag(s@new+2*mu-W))<1e-7
  for n,p in enumerate(arm):
   for model in ['K01','minimax']:
    R=old[n] if model=='K01' else new[n]
    M=cross(ee,np.r_[0,mu]) if model=='minimax' else np.zeros(3)
    residual=dirs[n]@(M+cross(ee*s[n],np.r_[0,R]))
    if model=='minimax':assert abs(residual)<1e-7
    basis1=frame_local(p)
    _,fy,fz=basis1.T@np.r_[0,R];_,my,mz=basis1.T@M
    rows.append(dict(i=i,case=r['case'],side=side,basis=name,key=p['k'][2:],s=s[n],model=model,s0=float(p['x']),Fx=-float(q['axial']),Fy=fy,Fz=fz,My=my,Mz=mz,F=mag(R),M=mag(M)/1000,free_Nm=abs(residual)/1000,bushing_edge_N=mag(M)/6,eye_pure_bend_scale=6*mag(M)/((24-18)*6**2),eye_average=mag(R)/36,ring18_couple_peak_min=4*mag(M)/6**2/18))
 put('forces.csv',rows)
 for key in ['L2','L3','G2_L2','G2_L3']:
  for f in [True,False]:
   print(key,f,*[(k,round(max(r[k] for r in rows if r['key']==key and (r['i']<96)==f and r['model']==('K01' if k=='free_Nm' else 'minimax')),3)) for k in ['free_Nm','M','F','bushing_edge_N','eye_pure_bend_scale','ring18_couple_peak_min']])
if __name__=='__main__':run()
