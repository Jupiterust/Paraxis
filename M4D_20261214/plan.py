from pathlib import Path
import numpy as np, json, math,csv,hashlib
from math import sin,cos,atan2,acos,asin,degrees,radians,pi
out=Path(__file__).resolve().parent
root=out.parent
m='M0_M2_Engineering_20261214/M2_recovery/archived/'
idx={row['relative_path']:row.get('sha256') for row in map(json.loads,(root/'Paraxis_KB/index/evidence.jsonl').read_bytes().splitlines())}
refs={}
def read(name,sha=None):
 b=(root/name).read_bytes();h=hashlib.sha256(b).hexdigest().upper()
 expected=sha or idx.get(name)
 if expected:assert h==expected.upper(),name
 refs[name]=dict(path=name,sha256=h,bytes=len(b),check='match' if expected else 'local')
 return b
def js(*a):return json.loads(read(*a))
def csvin(n):return list(csv.DictReader(read(n).decode('utf-8-sig').splitlines()))
def write(n,x):
 with (out/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
sources={Path(x['path']).name:x for x in csvin(m+'sources.csv') if '/Native/Parts/' in x['path']}
hosts={r['role']:r['file'] for r in csvin(m+'instances.csv') if r['config']=='E0'}
T0=js(m+'transforms.json')['E0']
B={r['path']:r['sha256'] for r in csvin('M4B_20261214/result/sources.csv')}
def ref(n):return js(n,B[n])
seeds=ref('F0F1_resume04/run/G0/context.json')['seeds']
C=ref('F0F1_J_01/result/certificate.json')
G=ref('F0F1_G2_01/result/cover.json')['leaves']
assert len(G)==len(C['moving'])==17
read('M4C_20261214/REPORT.md');read('M4C_20261214/BOM.csv')
read('F0F1_J_01/wrench.py',B['F0F1_J_01/wrench.py']);read('F0F1_G2_01/drive.py',B['F0F1_G2_01/drive.py'])
for n in ['B_装配计划.py','B_归档部件补入.py']:
 read(next(root.glob('first_stage*/足轮双构型联合优化/方案B/*整机SolidWorks冻结*/B_共同E0/'+n)).relative_to(root).as_posix())
X,Y,Z=np.eye(3);H=Z*14; I=np.eye(3);zero=0*X
def box(q):
 a=np.array(q);return a.mean(1),np.linalg.norm(a[:,1]-a[:,0])*.5
norm=np.linalg.norm
def unit(v):return v/norm(v)
def frame(x,z):
 z=unit(z);y=unit(np.cross(z,x));return np.array([np.cross(y,z),y,z]).T
def ry(p):return np.array([[cos(p),0,-sin(p)],[0,1,0],[sin(p),0,cos(p)]])
def rx(r):return np.array([[1,0,0],[0,cos(r),sin(r)],[0,-sin(r),cos(r)]])
def rigid(t):return np.array(t[:9]).reshape(3,3).T,np.array(t[9:12])*1000
L=315.706430880232
def Vbasis(u,sg):
 v=unit(sg*(box(u[0]['V_m'])[0]-box(u[1]['V_m'])[0]))
 return acos(v[1]),atan2(v[0],-v[2])
loads=[];layout={};catalog={};geom={}
def process(key,legs,g2,lo=None,hi=None):
 for i,side in enumerate('LR'):
  g=seeds[side];u=legs[i]['support']['outputs'];sg=g['axis_sign'][0]
  if g2:
   rp=np.radians(g2['drive'][i]['roll_pitch_deg']);r,p=rp.mean(1);dr,dp=(rp[:,1]-rp[:,0])/2
  else:
   r,p=Vbasis(u,sg);dr=dp=1e-8
  R=ry(p)@rx(r);b=R@Y;orS=ry(p)@H-R@H
  ck=key+'_'+side;rows=[]
  def put(name,rot,pos,tag):
   assert abs(np.linalg.det(rot)-1)<1e-8
   rows.append(dict(id=name,role=tag,t=[*rot.T.flatten(),*(pos*.001),1,0,0,0]))
  def host(role):
   role=side+'.'+role;n=hosts[role];row=sources[n]
   if n not in catalog:read(row['path'],row['sha256']);catalog[n]=row['path']
   return n[:-7]
  Q=ry(-g['e0_q'][0]).T
  def fromT(role,A,t):
   m,v=rigid(T0[side+'.'+role]);_,o=rigid(T0[side+'.footplate'])
   put(host(role),A@m,A@(v-o)+t,role)
  for role in ['footplate','sole_pedestal']:fromT(role,R,orS)
  for role in ['Roll_axis','Roll_bearing_positive','carrier','yaw_key']:fromT(role,ry(p),zero)
  for role in ['CPE_seat','Pitch_axis','Pitch_bearing_positive','wheel','hub','CPE','CPE_other','bridge_cross']:fromT(role,Q,zero)
  channels=[]
  for j,d in enumerate(u):
   sign=g['axis_sign'][j];pref='N'+str(j+1)+'_'
   O,U,V=[box(d[s+'_m'])[0]*1000 for s in 'OUV']
   drad,vrad=[box(d[s+'_m'])[1]*1000 for s in 'UV']
   n=unit(V-U);dn=asin((drad+vrad)/norm(V-U))
   assert abs(norm(V-U)-L)<=drad+vrad+1e-7
   assert norm(V-(orS+R@(np.array(g['sole_points'][j])*1000)))<vrad+1e-6
   assert abs(norm(U-O)-24)<drad+1e-7
   if not g2:assert max(drad,vrad)<1e-5
   assert np.sign(V[1])==sign
   def proj(a):return unit(a-(a@n)*n)
   bore=unit(proj(Y)+proj(b))
   M=frame(n,bore)
   for k in ['shaft','case','near','far']:
    role=pref+k;rot,v=rigid(T0[side+'.'+role]);_,o=rigid(T0[side+'.footplate'])
    pt=Q@(v-o)
    assert norm(pt-O-sign*Y*dict(shaft=-10,case=-16,near=9,far=27)[k])<1e-6,(pt,O)
    put(host(role),Q@rot,pt,role)
   put('D_Tube',M,U,pref+'Tube')
   channels.append(dict(O=O.tolist(),U=U.tolist(),V=V.tolist(),Urad=drad,Vrad=vrad,dn=dn,n=n.tolist(),bore=bore.tolist()))
   for end,eye,axis,aerr,dir1,dir2 in [('U',U,Y,0,O-U,1),('V',V,b,dr+dp,-R@Z,-1)]:
    name=pref+end+'_';P=frame(dir1,sign*axis)
    put('D_Crank' if end=='U' else 'D_Base',P,eye,name+'fork')
    for item in ('Pin','Ball'):put('D_'+item,P,eye,name+item)
    for s in (-1,1):
     for item,off in [('Clip',7.15),('Collar',3.55)]:put('D_'+item,P,eye+s*off*sign*axis,name+item+str(s))
    for item in ['Race','Bond','Seat','Keeper']:
     put('D_'+item,frame(n*dir2,bore),eye,name+item)
    F,rf=box(d['rod_force_on_rod_'+end+'_N'])
    fu=norm(F)+rf
    # Difference in normalized projections bounded on each interval by chord / min projected norm.
    eps=2*sin(dn/2);da=2*sin((dr+dp)/2)
    e1=eps/(norm(Y-(Y@n)*n)-eps)
    e2=(eps+da)/(norm(b-(b@n)*n)-eps-da)
    eb=(e1+e2)/(norm(proj(Y)+proj(b))-e1-e2)
    err=rf+norm(F)*aerr+1e-7
    axial=sign*(F@axis)
    rad=norm(np.cross(F,axis))
    outer=F@bore;outer_err=rf+norm(F)*eb+1e-7
    tilt=degrees(acos(bore@axis)+aerr+2*asin(eb/2))
    lower=max(0,rad-err);upper=rad+err
    au=abs(axial)+err;ratio=au/lower if lower>0 else None
    # engineering interpolation policy: use next higher tabulated Y
    fac=next((y for lim,y in [(.1,.8),(.2,1),(.3,1.5),(.4,2.5),(.5,3)] if ratio!=None and ratio<=lim),None)
    loads.append(dict(key=key,start=lo,stop=hi,side=side,channel=j+1,end=end,pin_axial_lo=axial-err,pin_axial_hi=axial+err,pin_abs_N=au,radial_hi_N=upper,ratio_hi=ratio,Y_trial=fac,equiv_trial_N=upper+fac*au if fac else None,outer_lo=outer-outer_err,outer_hi=outer+outer_err,outer_abs_N=abs(outer)+outer_err,tilt_hi_deg=tilt,norm_hi_N=fu))
  geom[ck]=dict(r=r,p=p,dr=dr,dp=dp,channels=channels)
  if key in ('F0','S1'):layout[ck]=rows
for (lo,hi,n,gsha),(x,y,k,h) in zip(G,C['moving']):
 assert (lo,hi,n)==(x,y,k)
 process(n,js('F0F1_J_01/result/'+n,h)['legs'],js('F0F1_G2_01/result/'+n,gsha),lo,hi)
for key,h in C['same_pose'].items():process(key,js('F0F1_J_01/result/'+key+'.json',h)['legs'],None)
assert len(loads)==192 and len(geom)==48
for key in ['pin_abs_N','outer_abs_N','tilt_hi_deg','equiv_trial_N','ratio_hi']:
 for end in 'UV':
  a=max((r for r in loads if r['end']==end and r[key]!=None),key=lambda r:r[key])
  print(key,end,a['key'],a['side'],a['channel'],a[key])
print('untabulated',sum(r['Y_trial'] is None for r in loads))
write('loads.csv',loads);write('sources.csv',list(refs.values()))
(out/'geometry.json').write_text(json.dumps(geom))
(out/'hosts.json').write_text(json.dumps(catalog))
for name,parts in layout.items():
 print(name,len(parts))
 (out/(name+'.tsv')).write_text(''.join('\t'.join(map(str,[r['id'],r['role'],*r['t']]))+'\n' for r in parts))
