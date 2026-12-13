from ports import consume
import math
import numpy as np
from scipy.spatial.transform import Rotation
from types import SimpleNamespace as NS
import legacy_terms as h
import ports
from ports import native,save,digest
from proof import assemble,bound
X,Y,Z=np.eye(3)
mm=np.linalg.norm
def check(ok,label):
 if not ok:raise ValueError(label)
def unit(v):
 assert mm(v)>1e-10
 return v/mm(v)
def circ(d,n,b,c,j):
 t=mm(d)
 assert t>1e-9
 x=(t*t+b*b-c*c)/(2*t)
 h2=b*b-x*x
 assert h2>0
 return x*d/t+j*math.sqrt(h2)*np.cross(n,d/t),[t,x,h2]
@native('planar_inverse')
def planar_inverse(rel,normals,par,*,_v3_permit):
 consume('planar_inverse','geometry_ops.planar_inverse',_v3_permit)
 a,b,ce,pd=par.lengths
 i,j,k=par.side
 y=[]
 for e,n in zip(rel,normals):
  c,c1=circ(e,n,a,ce,i)
  p=c+par.row[4]*(e-c)
  d,c2=circ(p,n,b,pd,j)
  root=n@np.cross(d-c,p-c)
  assert k*root>1e-10
  y.append(dict(c=c,d=d,c1=c1,c2=c2,p_root=root))
 return y
@native('lower_closed')
def lower_closed(target,idx,orig,R,par,psi,*,_v3_permit):
 consume('lower_closed','geometry_ops.lower_closed',_v3_permit)
 rel=target-orig
 normals=[]
 for v,ang in zip(rel,psi):
  ax=unit(v);b=unit(X-(ax@X)*ax)
  t=math.cos(ang)*b+math.sin(ang)*np.cross(ax,b)
  normals.append(unit(np.cross(ax,t)))
 rec=planar_inverse(rel,normals,par,_slot=idx)
 allq=[];xyz=[];Q=[];ns=[]
 for i,g in enumerate(rec):
  c,d=g['c'],g['d']
  u=unit(d-c);l=mm(d-c)
  n=unit(np.cross(c,d));n=n if n@R[:,1]<0 else -n
  assert abs(n@R[:,1])>1e-8
  ce,dp=par.lengths[2:];cp=ce*par.row[4]
  al=(l*l+cp*cp-dp*dp)/(2*l);h2=cp*cp-al*al
  assert l>1e-9 and h2>1e-12
  p=c+al*u+par.side[2]*math.sqrt(h2)*np.cross(n,u)
  e=c+(p-c)/par.row[4]
  assert mm(e-rel[i])<2e-10
  x=unit(e-c);y=-n
  Q.append(np.stack([x,y,np.cross(x,y)],1));ns.append(n)
  a=c+par.caster_offset[0]*x+par.caster_offset[1]*np.cross(n,x)
  w=c+par.wheel_ratio*(e-c)
  xyz.append(np.array([c,d,p,e,w,a])+orig[i])
  ray=np.array([unit(c),unit(d)])@R
  allq.append(np.stack([np.arctan2(ray[:,0],-ray[:,2]),np.arctan2(np.hypot(ray[:,0],ray[:,2]),ray[:,1])],1))
  g['forward']=[l,h2,float(np.dot(np.cross(d-c,p-c),n))]
 prox=h.distance_components_from_points(par,np.array(xyz),orig,_slot=idx)
 return dict(q=np.array(allq),xyz=np.array(xyz),n=np.array(ns),Q=np.array(Q),proxy=prox,inverse=rec,twist=psi,chart=normals,target=target)
@native('analytic_state')
def analytic_state(v,R,orig,par,*,_v3_permit):
 consume('analytic_state','geometry_ops.analytic_state',_v3_permit)
 d=NS(oc=par.lengths[0],od=par.lengths[1],ce=par.lengths[2],dp=par.lengths[3],fraction=par.row[4],branch=par.side[2],caster=par.caster_offset,wheel_ratio=par.wheel_ratio)
 diff=[h.differentiate_leg(d,v['q'][i],v['xyz'][i],orig[i],v['n'][i],R) for i in range(2)]
 ang,dec,card=h.upper_drive(v['q'],[(60.,50.),(65.,45.)],np.deg2rad([-70.,65.]))
 return dict(diff=diff,deg=np.rad2deg(ang),dec=dec,card=card)
def restore(z):
 for g in z['seeds'].values():
  for k in list(g):
   if isinstance(g[k],list) and k!='rail':g[k]=np.array(g[k],float)
  g['neutral_joints']={k:np.array(v) for k,v in g['neutral_joints'].items()}
  g['rail']=[(t,np.array(x),np.array(a),*v) for t,x,a,*v in g['rail']]
def run(z,k):
 restore(z)
 par=NS(**z['des'])
 body=np.array(z['body']);rest=np.array(z['rest'])
 R=Rotation.from_euler('xyz',body[2:5]*[1.,-1.,1.]).as_matrix()
 orig=body[[0,1,5]]+np.array([[0.,-par.track/2,0.],[0.,par.track/2,0.]])@R.T
 feet=np.array([[0.,-.125,.05],[2*k/1000,.125,(440-5*k)/8000]])
 target=feet.copy();seq=[]
 save('source',dict(body=body,feet=feet,k=k,des=z['des'],R=R,orig=orig,rest=rest))
 for turn in range(4):
  ports.target=digest(target)
  init=lower_closed(target,2*turn,orig,R,par,np.zeros(2),_slot=2*turn)
  selected=[];harm=[]
  for i,Q in enumerate(init['Q']):
   ax=unit(target[i]-orig[i]);vec=(Q@rest[i].T)[:,1]
   C0=(X@ax)*(ax@vec);cc=X@vec-C0;ss=X@np.cross(ax,vec)
   amp=math.hypot(cc,ss)
   assert amp>1e-10 and abs(C0)<amp
   off=math.acos(-C0/amp); arg=math.atan2(ss,cc)
   roots=[(arg+a+math.pi)%(2*math.pi)-math.pi for a in [off,-off]]
   keep=[n for n,q in enumerate(roots) if abs(q)<=.75]
   assert len(keep)==1
   selected.append(roots[keep[0]])
   harm.append([C0,cc,ss,amp,roots,keep[0]])
  v=lower_closed(target,2*turn+1,orig,R,par,np.array(selected),_slot=2*turn+1)
  rel=v['Q']@rest.transpose(0,2,1)
  ankle=Rotation.from_matrix(rel).as_euler('XYZ')
  r=ankle[:,0]
  offset=.014*np.stack((np.zeros(2),np.sin(r),1-np.cos(r)),1)
  target=feet+offset
  block=dict(init=init,sel=v,harmonic=harm,ankle=ankle,offset=offset,next=target,closure=np.max(abs(v['xyz'][:,3]-target)))
  save('turn'+str(turn+1),block);seq.append(block)
 state=analytic_state(v,R,orig,par,_slot='LR')
 save('rays',state)
 N=[];objs=[]
 for i,s in enumerate('LR'):
  g=z['seeds'][s];r,p,yaw=ankle[i];q=np.array([p,(1-2*i)*r])
  a=h.inverse(g,q,_slot=s)
  save('inverse'+s,a)
  assert a['stop'] is None
  frame=h.rx(r)@h.ry(p)
  test=h.independent(g,q,a['theta_rad'],np.array([.7,-.3]))
  joints=dict(zip(('C','D','P','E','W','A'),v['xyz'][i]));joints['O']=orig[i]
  co=dict(q=q,R=frame,Ep=target[i],actual_joints=joints)
  objs.append(co)
  N.append(dict(q=q,core=a,degree=np.rad2deg(g['axis_sign']*a['theta_rad']),power=test,pins=h.pins(g,co,a)))
 for i,s in enumerate('LR'):
  g=z['seeds'][s]
  a=h.geometry(g,dict(objs[i],neighbor=objs[1-i]),N[i]['core'],z['seeds']['RL'[i]],n=1025,_slot=s)
  save('space'+s,a)
  N[i]['space']=a
 angles=np.r_[state['deg'],N[0]['degree'],N[1]['degree']]
 plates=[feet[i]+np.c_[g['board_poly_m'],np.full(len(g['board_poly_m']),-.05)] for i,g in enumerate([z['seeds'][s] for s in 'LR'])]
 raw=dict(k=k,feet=feet,orig=orig,R=R,angles=angles,theta=np.rad2deg(v['q'][:,:,1]),steps=seq,N=N,state=state,plates=plates,passed=False)
 save('original',raw)
 report=assemble(z,raw,_slot='LR')
 save('derivatives',report)
 certify=bound(z,raw,report,_slot='LR')
 save('bounds',certify)
 save('verdict',dict(passed=certify['passed'],angle_deg=angles,issues=certify['issues'],s=k/8))
 assert certify['passed'],certify['issues']
