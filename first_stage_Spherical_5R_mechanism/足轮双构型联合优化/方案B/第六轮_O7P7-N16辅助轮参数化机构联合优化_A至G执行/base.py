from meter import *
import ast
import numpy as np
from scipy.spatial.transform import Rotation
from math import sin,cos,pi
a=np.asarray; unit=lambda x:x/np.linalg.norm(x);n=a([0.,0.,1.]);t=a([-1.,0.,0.]);l=a([0.,-1.,0.]);R0=64.16565212421119
def skew(v):
 x,y,z=v;return a([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def plain(data):
 if isinstance(data,dict):return {k:plain(v) for k,v in data.items()}
 if isinstance(data,(list,tuple)):return [plain(v) for v in data]
 if isinstance(data,np.ndarray):return data.tolist()
 if isinstance(data,np.generic):return data.item()
 return data
def cfg(st):
 m=j(st,P/'signed.json');q=Path(m['C_同点原始向量.npz']).parent;w=j(st,Path(m['A_Q1速度和三域.json']));v=j(st,q/'B_唯一端点四项改善与滚动.json')
 cad=Path(m['最终验收报告.md']).parents[2]; sections=j(st,cad/'C_十配置'/'C_上部与姿态锚点.json')['configs']; interfaces=list(csv.DictReader(io.StringIO(txt(st,Path(m['D_W0双侧22张定姿接口记录.csv'])))));return m,q,w,v,sections,interfaces
def raw(st,w,v):
 d=one(st,BASE,'*空间协调降足与偏航窗口效率');ctx=dict(EYE=np.eye(24),a=np.asarray,np=np,skew=skew,UP=n,KEEP=[0,2,3],yaw=lambda h:a([cos(h),sin(h),0.]),mx=lambda x:np.max(abs(x)))
 source=txt(st,d/'tangent.py');f=next(k for k in ast.parse(source).body if getattr(k,'name',None)=='geometry');func=ast.get_source_segment(source,f)
 # Three-row Cramer inverse, exact separate branch identity, no second SVD.
 def solve3(J,v):
  cross=np.array([np.cross(J[1],J[2]),np.cross(J[2],J[0]),np.cross(J[0],J[1])]).T;return (cross@v)/(J[0]@cross[:,0])
 ctx['solve3']=solve3;exec(func.replace('np.linalg.solve(J,rhs)','solve3(J,rhs)'),ctx);p=[{k:a(vv) for k,vv in m.items()} for m in v['model_points']];u=p[1];tx=unit(u['E']-u['C']);ax=a(v['end_wheels'][2]['axis']);off=u['A']-u['C'];k={x:np.linalg.norm(u[x[1]]-u[x[0]]) for x in ['OC','OD','CE','CP']};k['w']=((u['W']-u['C'])@tx)/k['CE'];k['aux']=[off@tx,off@np.cross(ax,tx)];b=a(v['body']);obj,rows,G,scales=ctx['geometry']((b[[0,1,5]],Rotation.from_euler('xyz',b[2:5]*[1,-1,1]).as_matrix(),p,w['headings'],None),k,v)
 B=a(w['closed_basis']);M0=a(w['actuator_coeff_rad']);M=np.zeros((12,24))
 for i,o in enumerate(obj):
  for z,grp in enumerate(o['upper']):
   k=6+4*i+2*z;M[4*i+2*z:4*i+2*z+2,k]=1;M[4*i+2*z:4*i+2*z+2,k+1]=grp[0]
  # Crank rates depend only on local Roll/Pitch. Recover archived cofactor using largest 2-column determinant.
  k=14+3*i;b2=B[k:k+2];ids=np.argmax(abs(b2),axis=1);j0=int(np.argmax(np.max(abs(b2),axis=1)));j1=ids[j0]
  if abs(b2[j0,j1])>1e-13:M[8+2*i:10+2*i,k+j0]=M0[8+2*i:10+2*i,j1]/b2[j0,j1]
 inv=a(w['inverse_map'])[:6];met=dict(a=-1000*obj[0]['S'][2],b=1000*(obj[0]['S'][0]-obj[1]['S'][0]),rL=1000*obj[0]['S'][0],rB=-inv[0],k=a(w['metric_coeff']['k'])@inv,roll=a(w['metric_coeff']['roll'])@inv);return obj,rows,G,M,met
def env(sec,cards,config,side):
 row=next(k for k in cards if k['配置']==config and k['侧']==side);ctr=a(json.loads(row['轮心世界mm'])); q=a(sec['Q1_K012']['sides']['R']['R_W_from_CPE_native']);z=a(sec[config]['sides'][side]['R_W_from_CPE_native']);# at symmetric Wheel450, L/R native match with x-native (shaft) reflected
 mir=np.diag([-1,1,1]) if side=='L' else np.eye(3);T=z@mir@q.T;return ctr,T
def gen(typ,i):
 def hal(b):
  x=i;r=0;f=1/b
  while x:r+=(x%b)*f;x//=b;f/=b
  return r
 u=[hal(b) for b in [2,3,5,7,11,13,17,19,23,29,31]];g=dict(x=(u[0]-.5)*R0,y=(u[1]-.5)*20,w=10+30*u[2]);w=g['w']
 if typ=='W1':
  g.update(R=R0*(.5+.5*u[3]),d=R0*u[4]/2 if (i//4)%2 else 0,L=R0*u[5]/2,p=(.2*u[6]-.1) if i%4 in [1,3] else 0,q=(.2*u[7]-.1) if i%4 in [2,3] else 0,psi=pi*(2*u[8]-1))
  if i==0:g=dict(x=0,y=0,w=20,R=.75*R0,d=.25*R0,L=.25*R0,p=0,q=0,psi=0)
 elif typ=='W2':
  ts=1+4*u[5];lo=R0/4;hi=min(R0,(w-2*ts)/2) if i%2 else R0;g.update(R=lo+(hi-lo)*u[3],e=.125+.375*u[4],ts=ts,ds=R0*u[6],domain_empty=hi<lo)
  if i==0:g=dict(x=0,y=0,w=40,R=R0/4,e=.25,ts=1,ds=.75*R0)
 else:
  h=i-1;g.update(R=R0*(.5+.5*u[3]),r_frac=1/12+u[4]/6,delta=pi/6+pi*u[5]/3,length=10+30*u[6],eta=[0,.5,u[7]][(h//8)%3],N=[6,8,10,12][h%4],hand=1 if h//4%2==0 else -1)
  if i==0:g=dict(x=0,y=0,w=40,R=.75*R0,r_frac=.125,delta=pi/3,length=20,eta=0,N=8,hand=1)
 return g
def shape(typ,g,O,T,h):
 S=O+T@(g['x']*t+g['y']*l+h*n);R=g['R'];res=[];bad=[];aux={};floor=lambda V:unit(n-(n@V)*V)
 if typ=='W1':
  k=unit(n+g['p']*t+g['q']*l);f=Rotation.from_rotvec(g['psi']*k).apply(unit(t-(t@k)*k));e=np.cross(k,f);C=S+T@(-g['L']*k-g['d']*f);k,f,e=T@k,T@f,T@e;rt=g['w']/2;point=C-(R-rt)*floor(e)-rt*n
  # spin/steer axis vectors are pseudovectors under mirror
  det=round(np.linalg.det(T));axes=[(det*k,S),(det*e,C)];res=[(0,point,axes)];cross=S-S[2]/k[2]*k;aux=dict(ground_axis=cross,trail=(cross-point)@unit(np.cross(e,n)),lateral=(cross-point)@unit(e-(e@n)*n),center=C)
 elif typ=='W2':
  C=S-g['ds']*(T@n);point=C-R*n;res=[(0,point,[(T@v*round(np.linalg.det(T)),C) for v in np.eye(3)])];aux=dict(center=C,shell_width=2*R+2*g['ts']); 
  if g.get('domain_empty') or aux['shell_width']>g['w']+1e-8:bad.append('equatorial_width')
  if R*(1-n@(T@n))>=g['e']*R:bad.append('contact_outside_exposed_cap')
 else:
  N=g['N'];r=R*g['r_frac'];length=g['length'];cs=[];es=[];det=round(np.linalg.det(T));generatrix=False
  for i in range(N):
   ang=2*pi*(i+g['eta'])/N;rad=-cos(ang)*n+sin(ang)*t;ct=sin(ang)*n+cos(ang)*t;e=T@(cos(g['delta'])*l+g['hand']*sin(g['delta'])*ct);C=S+(R-r)*(T@rad);cs.append(C);es.append(e);z=n@e;normal=floor(e) if abs(z)<1-1e-13 else np.zeros(3);point=C-np.sign(z)*length/2*e-r*normal;res.append((i,point,[(det*(T@l),S),(det*e,C)]))
  low=min(x[1][2] for x in res);res=[x for x in res if x[1][2]<=low+1e-8]
  endpoints=[]
  for idx,pnt,axes in res:
   if abs(es[idx]@n)<1e-12:
    # Rigid velocity affine along generator; enforce both ends, retain two nonnegative line resultant quadrature slots.
    for sign in (-1,1):endpoints.append((idx,pnt+sign*length/2*es[idx],axes))
   else:endpoints.append((idx,pnt,axes))
  res=endpoints
  width=abs(length*cos(g['delta']))+2*r*abs(sin(g['delta']));aux=dict(center=S,width=width); 
  if width>g['w']+1e-8:bad.append('width')
  # Axial segment circumscribed capsules, exact cylinder intersection witnesses via midpoint of closest axis points.
  for i in range(N):
   k=(i+1)%N;e1,e2=es[i],es[k];v=cs[k]-cs[i];c=e1@e2;A=e1@v;B=e2@v
   if 1-c*c>1e-12:
    u=(A-c*B)/(1-c*c);v2=(c*A-B)/(1-c*c);u=np.clip(u,-length/2,length/2);v2=np.clip(e2@(cs[i]+u*e1-cs[k]),-length/2,length/2);u=np.clip(e1@(cs[k]+v2*e2-cs[i]),-length/2,length/2);m=(cs[i]+u*e1+cs[k]+v2*e2)/2
    if all(abs((m-C)@e)<length/2-1e-8 and np.linalg.norm((m-C)-e*((m-C)@e))<r-1e-8 for C,e in [(cs[i],e1),(cs[k],e2)]):bad.append('neighbour_interior_witness');break
 return res,aux,bad

