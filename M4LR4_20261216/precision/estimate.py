import json,sys,csv,hashlib
from pathlib import Path
import numpy as np
src=Path('E:/Paraxis');here=Path(__file__).resolve().parent
L=src/'M4L_20261216';B=src/'M4LR3_20261216';K=src/'M4K2R2_20261216'
sol=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else B/'Isol.npz';pre=sys.argv[2] if len(sys.argv)>2 else 'I'
def save(k,v):
 with (here/(pre+'_'+k+'.csv')).open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,list(v[0]));w.writeheader();w.writerows(v)
sources=[]
def verify(p,h=None):
 key=hashlib.sha256(p.read_bytes()).hexdigest().upper()
 if h:assert key==h.upper()
 sources.append(dict(file=p.relative_to(src) if src in p.parents else p.name,bytes=p.stat().st_size,sha256=key))
for folder,files in [(K,['axes.py','src.py','design.py','real.py']),(L,['load/cases.csv','motors.json','load/loads.py']),(B,['Isol.npz','calc3.py'])]:
 z={q:h for h,q in (row.split('  ',1)for row in (folder/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines())}
 for q in files:verify(folder/q,z[q])
if sol!=B/'Isol.npz':verify(sol)
f=src/'M4J_20261216/host/inputs.json';verify(f);links=json.loads(f.read_bytes())
sc={}
for path,meta in links.items():
 if 'B_最终原生显示及质量索引.json' in path or 'C_逐实例实测_' in path:
  file=src/path;verify(file,meta['sha256']);d=json.loads(file.read_bytes())
  if 'B_最终' in path:sc['E0']={n:np.array(v['transform'])for n,v in d['components'].items()}
  else:sc[file.stem.split('实测_')[1]]={n:np.array(v['T'])for n,v in d.items()}
assert len(sc)==11
save('source',sources)
R=lambda t,k:t[k][:9].reshape(3,3).T
norm=lambda v:np.linalg.norm(v,axis=-1)
unit=lambda v:v/norm(v)
perp=lambda v,x:x-(x@v)[...,None]*v
cross=np.cross
ref=sc['E0']
data=np.load(sol,allow_pickle=False);rows=list(csv.DictReader((L/'load/cases.csv').open(encoding='utf-8-sig')))
mot=json.loads((L/'motors.json').read_bytes())
P=data['nodes'][:8];D=data['D'][:48].T.reshape(832,8,6)
assert len(rows)==6656 and np.all(np.isfinite(D))
assert all(i//8==int(v['case_id'])and v['motor']==list(mot)[i%8]for i,v in enumerate(rows))
assert np.max(abs(data['F'][:48].T-np.array([[float(v[j])for j in ('Fx','Fy','Fz','Mx','My','Mz')]for v in rows]).reshape(-1,48)))<1e-6
for i,m in enumerate(mot):
 T=np.array(mot[m]);assert np.max(abs((T@[0,-42.1,0,1])[:3]-P[i]))<1e-6 and abs(abs(T[1,1])-1)<1e-9
axes=[];out=[];metric=[];gains=[];parts=[]
for side,base in [('L',0),('R',4)]:
 O=np.r_[0.,125 if base else -125,0.]
 assert np.max(abs(P[base:base+4,::2]))<1e-7
 for lo,hi,pose in [(0,768,'II_L_080'),(768,800,'Q1_K012'),(800,832,'Wheel_450')]:
  t=sc[pose];leg=side+'.';B0=R(ref,'Body.hip_reference')@R(t,'Body.hip_reference').T
  o=t[leg+'OD'][9:12]*1000
  C,G,A,E=[B0@(t[leg+k][9:12]*1000-o)for k in ('C','DP','P','CPE_seat')]
  for v,l in zip((C,G,A-C,A-G,E-C),(381.2954252,150,200.54955038,418.50420416,533.8577669)):assert abs(norm(v)-l)<1e-6
  c,d=unit(C),unit(G);n=unit(cross(c,d));assert n@(B0@t[leg+'P'][6:9])>.999999
  H=[];info={}
  for z,(name,ray) in enumerate([('C',c),('D',d)]):
   us=[]
   for i in [2,3]:
    key=leg+('G2_' if z else '')+'L'
    a,b=key+str(i),key+str(1 if i==2 else 4)
    J=np.vstack([R(v,a)@R(ref,a).T-R(v,b)@R(ref,b).T for v in sc.values()])
    _,s,W=np.linalg.svd(J,full_matrices=False);assert s[1]>.01 and s[2]<1e-5
    u=B0@R(t,a)@R(ref,a).T@W[-1]
    if u@ray<0:u=-u
    assert abs(abs(u[1])-np.cos(np.deg2rad(45 if z else 50)))<1e-6
    assert abs(u@ray-np.cos(np.deg2rad(65 if z else 60)))<1e-6
    us.append(u)
    axes.append(dict(side=side,pose=pose,group=name,m=2*z+i-1,sres=s[2],snext=s[1],ux=u[0],uy=u[1],uz=u[2],rx=ray[0],ry=ray[1],rz=ray[2]))
   M=np.vstack([us,ray]);H.append((M,ray))
   info[name+'_cond']=np.linalg.cond(M)
  Y=np.array([0.,1,0])
  def solve(moves,record=False):
   w=moves[:,:,3:];cent=moves[:,:,:3]+cross(w,O-P[base:base+4])
   bar=cent.mean(1);spin=w.mean(1)
   dr=[]
   for z,(M,r) in enumerate(H):
    pref='CD'[z]+'_';j=2*z
    du=cross(w[:,j:j+2],M[:2])
    rhs=np.c_[-du@r,np.zeros(len(w))]
    q=np.linalg.solve(M,rhs.T).T;dr.append(q)
    assert np.max(abs(q@M.T-rhs))<1e-10
    v=cross(M[:2],r);defect=q[:,None]-cross(w[:,j:j+2],r)
    passive=(defect*v).sum(-1)/np.sum(v*v,-1)
    assert np.max(abs(defect-passive[:,:,None]*v))<1e-9
    if record:
     dc=cent[:,j]-cent[:,j+1];dw=w[:,j]-w[:,j+1]
     info.update({pref+'O':norm(dc),pref+'O_transverse':norm(perp(Y,dc)),pref+'O_axial':abs(dc@Y),pref+'axis_deg':np.rad2deg(norm(cross(dw,Y))),pref+'J3_radial':norm(perp(r,dc)),pref+'J3_axial':abs(dc@r),pref+'ray_deg':np.rad2deg(norm(q)),pref+'passive_deg':np.rad2deg(abs(passive).max(1)),pref+'free_tip':norm(dc+(norm(C) if not z else norm(G))*cross(dw,r))})
   dc,dg=dr;dn=perp(n,cross(dc,d)+cross(c,dg))/norm(cross(c,d))
   # P is intersection of circles in instantaneous common plane
   J=np.array([unit(A-C),unit(A-G),n])
   p=np.linalg.solve(J,np.stack([dc@J[0]*norm(C),dg@J[1]*norm(G),-dn@A])).T
   r=norm(E-C)/norm(A-C)
   delta=bar+norm(C)*dc+r*(p-norm(C)*dc)
   if record:
    info.update(common_O=norm(bar),common_deg=np.rad2deg(norm(spin)),plane_deg=np.rad2deg(norm(dn)),CD_plane_gap=abs((cent[:,:2].mean(1)-cent[:,2:].mean(1))@n),project_max=norm(cent-bar[:,None]).max(1),C_tip=norm(bar+dc*norm(C)),D_tip=norm(bar+dg*norm(G)),P_tip=norm(bar+p),E_tip=norm(delta),E_x=delta[:,0],E_y=delta[:,1],E_z=delta[:,2],P_cond=np.linalg.cond(J),E_common=norm(bar+cross(spin,E)),E_diff=norm(delta-bar-cross(spin,E)),free_O_span=np.max([norm(cent[:,i]-cent[:,j])for i in range(4)for j in range(i)],axis=0))
   return delta
  test=np.zeros((6,4,6));test[:]=np.eye(6)[:,None];test[:,:,:3]+=cross(test[:,:,3:],P[base:base+4]-O)
  assert abs(solve(test)-test[:,0,:3]-cross(test[:,0,3:],E+O-P[base])).max()<1e-6
  Z=D[lo:hi,base:base+4];full=solve(Z,True)
  jac=solve(np.eye(24).reshape(-1,4,6)).reshape(4,6,3)
  terms=np.einsum('cmi,mij->cmj',Z,jac)
  assert abs(terms.sum(1)-full).max()<1e-8
  for m in range(4):
   for j,lab in enumerate(['tx','ty','tz','rx','ry','rz']):
    gains.append(dict(side=side,pose=pose,motor=side+str(m+1),input=lab,x=jac[m,j,0],y=jac[m,j,1],z=jac[m,j,2],gain=norm(jac[m,j])))
  for r in range(len(Z)):
   z=terms[r];v=full[r]
   nrm=max(norm(v),1e-12)
   parts.append(dict(side=side,id=lo+r,pose=pose,E=norm(v),**{'norm'+str(m+1):norm(z[m])for m in range(4)},**{'along'+str(m+1):z[m]@v/nrm for m in range(4)}))
  for i in range(lo,hi):
   out.append(dict(id=i,side=side,pose=pose,scene=rows[i*8]['scene'],fit=rows[i*8]['fit'],mask=rows[i*8]['mask'],**{k:x if np.isscalar(x)else x[i-lo]for k,x in info.items()}))
save('axes',axes);save('cases',out)
for pose in ('II_L_080','Q1_K012','Wheel_450'):
 subset=[r for r in out if r['pose']==pose]
 for k in info:
  v=max(subset,key=lambda r:abs(r[k]));metric.append(dict(pose=pose,key=k,value=v[k],side=v['side'],id=v['id'],scene=v['scene']))
  if pose=='II_L_080' or k in ['C_O','D_O','E_tip','E_diff','CD_plane_gap']: print(pose,k,round(v[k],6),v['side'],v['id'],v['scene'])
save('peaks',metric);save('gains',gains);save('parts',parts)

