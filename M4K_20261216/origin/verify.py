from pathlib import Path
import numpy as np, hashlib, csv, json, math
p=Path('E:/Paraxis');out=Path(__file__).resolve().parent
refs={}
def take(path,expected=''):
 key=path.relative_to(p).as_posix()
 b=path.read_bytes();digest=hashlib.sha256(b).hexdigest().upper()
 if expected:assert digest==expected,key
 refs[key]=dict(sha256=digest,nbytes=len(b),prior_match=bool(expected));return b
m=take(p/'M4J_20261216/SHA256.txt','EAC2B11303F06FF52659ED3104A6DF7FB6AA8656E36BB0A44735089B7421AAFD').decode('utf-8-sig')
manifest={k:h for h,k in (l.split('  ',1) for l in m.splitlines())}
inp=json.loads(take(p/'M4J_20261216/host/inputs.json',manifest['host/inputs.json']))
def old(k):
 return take(k,inp[k.relative_to(p).as_posix()]['sha256'])
folder=(p/next(k for k in inp if 'D_逐实例实测' in k)).parent
B=folder.parent/'B_共同E0';C=folder.parent/'C_十配置'
b=json.loads(old(B/'B_最终原生显示及质量索引.json'))
T0={k:np.array(v['transform']) for k,v in b['components'].items()}
def put(name,a):
 with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
ref=p/'first_stage_Spherical_5R_mechanism/800mm站立筛选/E离地50mm'
for f in [ref/'下部五杆共面改版交接.md',ref/'双球面5R_整腿仿真/双球面5R_整腿仿真复核.md',p/'F0F1_G2_01/core.py',p/'F0F1_G2_01/drive.py',p/'F0F1_S_01/mass.py']:take(f)
g=json.loads(take(p/'F0F1_resume04/run/G0/context.json','7BCFCF372D85C3C0269F73BE519D742B7E6D501E9D4523A9A35CDF7BAAD53DF2'))
legs=1000*np.array(g['des']['lengths'][:2])
norm=np.linalg.norm
def unit(a):return a/norm(a)
def rot(t):return t[:9].reshape(3,3).T
def pos(t):return t[9:12]*1000
def split(x,d):
 t=x@d;return t,x-np.outer(t,d)
def minrad(pts,d):
 t,y=split(pts,d)
 # Project each triangle into the transverse plane. A triangle meeting the origin has zero distance.
 x=y.reshape(-1,3,3);z=np.roll(x,-1,axis=1);v=z-x
 edge=np.sum(v*v,axis=2)
 h=np.clip(-np.sum(x*v,axis=2)/np.maximum(edge,1e-30),0,1)
 r=norm(x+v*h[:,:,None],axis=2)
 side=np.cross(x,z)@d
 interior=(np.min(side,axis=1)>0)|(np.max(side,axis=1)<0)
 if np.any(interior):return 0
 return np.min(r)
cache={}
def mesh(k):
 part=b['components'][k]['part']
 if part not in cache:
  pts=np.frombuffer(old(B/'B_原生显示网格'/(part+'.f32')),dtype='<f4').reshape(-1,3).astype(float)*1000
  assert len(pts)==3*b['parts'][part]['triangles']
  cache[part]=pts
 return cache[part]
records=[];check=[];edges=[]
for case in ['E0']+[Path(k).stem.split('实测_')[1] for k in inp if 'C_逐实例实测' in k]:
 T=T0 if case=='E0' else {n:np.array(j['T']) for n,j in json.loads(old(C/f'C_逐实例实测_{case}.json')).items()}
 for s in 'LR':
  P=s+'.';t=lambda k:T[P+k]
  a,beta=[unit(t(k)[6:9]) for k in ('OC','OD')]
  O=pos(t('OC'));n=unit(t('P')[6:9])
  dif=max(norm(pos(t('OD'))-O),norm(pos(t('DP'))-O-beta*legs[1]),norm(pos(t('C'))-O-a*legs[0]))
  assert dif<1e-4 and abs(n@a)<1e-6 and abs(n@beta)<1e-6,(case,s,dif,n,a,beta)
  check.append(dict(case=case,side=s,err_mm=dif,angle=math.degrees(math.acos(a@beta)),normal_dot_cross=n@unit(np.cross(a,beta))))
  for arm,d,group in [('OC',a,''),('OD',beta,'G2_')]:
   d0=unit(T0[P+arm][6:9]);n0=unit(T0[P+'P'][6:9])
   for k in ['L2','L3']:
    role=P+group+k;x=mesh(role)@rot(T[role]).T+pos(T[role])-O
    u,y=split(x,d);r=norm(y,axis=1);inner=r<3.1
    if not np.any(inner):raise ValueError((case,s,arm,k,r.min()))
    errR=rot(T[role])@rot(T0[role]).T
    oldn=unit(errR@n0);moved=errR@d0
    roll=math.degrees(math.atan2(d@np.cross(oldn,n),oldn@n))
    # Direct vertex overlap with tube materials, conditional on straight proxy OD and OC.
    r1,r2=(5.,8.) if arm=='OC' else (5.5,7.)
    q=np.where((r>r1+1e-4)&(r<r2-1e-4)&(u>22)&(u<(legs[0]-80 if arm=='OC' else 102)))[0]
    j=q[np.argmax(np.minimum(r[q]-r1,r2-r[q]))] if len(q) else None
    # Exact edge point at mid-wall radius where an edge crosses both radii.
    y2=np.roll(y.reshape(-1,3,3),-1,axis=1).reshape(-1,3)
    J=np.where((r<=r1+1e-4)&(norm(y2,axis=1)>=r2-1e-4))[0]
    found=False
    for i in J:
     z=y[i];dv=y2[i]-z;dt=z@dv
     lam=(-dt+math.sqrt(dt**2+(dv@dv)*(((r1+r2)/2)**2-z@z)))/(dv@dv)
     jj=i//3*3+(i+1)%3
     ss=(1-lam)*u[i]+lam*u[jj]
     if 22<ss<(legs[0]-80 if arm=='OC' else 102):
      edges.append(dict(case=case,side=s,arm=arm,role=role,begin=i,end=jj,frac=lam,axial=ss,radial=norm(z+lam*dv)))
      found=True;break
    if arm=='OD':assert found
    records.append(dict(case=case,side=s,arm=arm,role=role,s1_mm=np.min(u[inner]),s2_mm=np.max(u[inner]),r_min_mm=r.min(),mesh_inradius=minrad(x,d),s_min9=np.min(u[r<9]),s_max9=np.max(u[r<9]),axis_error=norm(d-moved),roll_deg=roll,vertex=j,s_wall=u[j] if j is not None else None,r_wall=r[j] if j is not None else None))
assert len(records)==88
put('j3.csv',records);put('angle.csv',check);put('edge.csv',edges)
(out/'sources.json').write_text(json.dumps(refs,ensure_ascii=False,indent=2),encoding='utf8')
for arm in ('OC','OD'):
 for part in ('L2','L3'):
  z=[x for x in records if x['arm']==arm and x['role'].endswith(part)]
  print(arm,part,[(j,round(min(x[j] for x in z),7),round(max(x[j] for x in z),7)) for j in ['s1_mm','s2_mm','r_min_mm','mesh_inradius','s_min9','s_max9','axis_error','roll_deg']],sum(x['vertex'] is not None for x in z))
print('err',max(x['err_mm'] for x in check),min(x['normal_dot_cross'] for x in check),max(x['normal_dot_cross'] for x in check))

