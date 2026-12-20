import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,json,hashlib,mmap
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation as Rot
root=Path('E:/Paraxis');out=Path(__file__).resolve().parent
files={}
def src(p):
 p=(root/p).resolve()
 if p not in files:
  with p.open('rb')as f:files[p]=dict(path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
 return p
def rows(p):return list(csv.DictReader(src(p).open(encoding='utf-8-sig')))
def save(name,r):
 with (out/(name+'.csv')).open('w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
def data(p):return np.load(src(p))
f=lambda k:'M5F%d_202612%d/'%(k,18 if k<=25 else 19 if k<57 else 20)
for k,v in [(8,'report8.py'),(8,'couple.py'),(9,'finite9.py'),(15,'tor15.py'),(35,'guarded/raw28.py'),(39,'dyn/apply39.py'),(39,'through39.py')]:src(f(k)+v)
d64=f(64)+'drive/'
kn=rows(d64+'safe_knots.csv')
tim=rows(d64+'safe_timing.csv')
ref={r['uid']:r['ref'] for r in rows(f(35)+'guarded/raw28.csv')}
f35={r['uid']:float(r['tau']) for r in rows(f(35)+'guarded/axes.csv') if r['axis']=='L_M2'}
run=src(d64+'run.py').read_text(encoding='utf-8-sig')
exec(run[run.index('c=data(f(38)'):run.index('legs=[0,1,2,3,6')].replace("area=data(f(61)+'mid/area.npy')",""))
C=data(f(35)+'rail/frame.npz')['C'][:24,:24]
sk=lambda a:np.cross(a,np.eye(3)).T
def rotjac(a):
 h=norm(a);v=sk(a)
 return np.eye(3)+.5*np.sinc(h/(2*np.pi))**2*v+(1/6-h*h/120+h**4/5040-h**6/362880)*(v@v)
def cut(uid,X,R,G,J,P,old):
 x=data(ref[uid])['x'][0]
 q=x[-24:].reshape(4,6).copy();q[:,3:]*=.01
 L=np.kron(np.eye(8),P[-1,:,:3]);Y=P[-1,:,1]
 F=np.linalg.solve(L@C@L.T,q.ravel()).reshape(4,6)
 O=P[-1,:,3]-125*Y
 S=O+q[:,:3]
 F[:,3:]=np.array([np.linalg.solve(rotjac(a).T,b)for a,b in zip(q[:,3:],F[:,3:])])+np.cross(S,F[:,:3])
 F[:,3:]*=.001
 E=np.zeros((22,6));E[:,2]=-9.81*m[:22];E[:,3:]=np.cross(X[:22],E[:,:3])*.001
 G0=np.r_[G[:,3:6].sum(0),np.cross(G[:,:3],G[:,3:6]).sum(0)*.001]
 E[13]+=G0
 A=F-E[18:22]
 y=Rot.from_rotvec(q[1,3:]).as_matrix()@Y
 jb=np.r_[np.cross(y,S[1]*.001),-y]
 jmid=np.r_[np.cross(Y,S[1]*.001),-Y]
 jo=np.r_[np.cross(Y,O*.001),-Y]
 rail=-A[1]@jb
 Ba=A-E[8:12]
 Ac=Ba-E[4:8]
 cc=Ac[:2].sum(0)-E[2];dd=Ac[2:].sum(0)-E[3]
 dp=dd-E[1]
 e=F.sum(0)-E.sum(0)
 work=lambda a,b:np.sum(a*b)
 v=dict(origin_C_to_base=A[1]@(jo-J[9]),base_to_seat=A[1]@(jmid-jo),seat_tilt=A[1]@(jb-jmid),BA=work(Ba,J[8:12]-J[4:8]),AC=work(Ac,J[4:8]-J[[2,2,3,3]]),C_CP=cc@(J[2]-J[0]),D_DP=dd@(J[3]-J[1]),DP_CP=dp@(J[1]-J[0]))
 v['remainder']=e@J[0]
 v['rail_error']=rail-old
 foot=-G0@J[13];grav=-work(J,E)-foot
 # Compare actual grid against F64 reference xy and pure normal
 xy=grid['S06'][:720,:2];h=G[:,5]
 gf=np.r_[0.,0.,h.sum(),(h@xy)[::-1]*[.001,-.001],0.]
 v['grid_to_F64']=(gf-G0)@J[13]
 E[13]+=gf-G0
 Os=geometry((X,R),0)['O']*1000
 for key,w,jh,jl in [('B1-seat',A[1],jb,J[9]),*[(f'B{k}-A{k}',Ba[k],J[k+8],J[k+4])for k in range(4)],*[(f'A{k}-CD',Ac[k],J[k+4],J[2+k//2])for k in range(4)],('C-CP',cc,J[2],J[0]),('D-DP',dd,J[3],J[1]),('DP-CP',dp,J[1],J[0])]:
  cuts.append(dict(uid=uid,interface=key,work=w@(jh-jl),**dict(zip('Fx Fy Fz Mx My Mz dvx dvy dvz dwx dwy dwz'.split(),[*w,*(jh-jl)]))))
 for i,name in enumerate(c['groups']):
  groups.append(dict(uid=uid,group=name,grams=m[i]*1000,gravity=m[i]*9.81*(J[i,2]+np.cross(J[i,3:],X[i]*.001)[2]),**dict(zip('x y z vx vy vz wx wy wz'.split(),[*X[i],*J[i]]))))
 assert abs(sum(x["gravity"]for x in groups[-22:])-grav)<1e-12
 # M at the displaced seat, split into projections along and normal to nominal Y
 Mseat=A[1,3:]-np.cross(.001*S[1],A[1,:3])
 tiltParallel=-(Mseat@Y)*(Y@(y-Y))
 tiltTrans=-(Mseat-(Mseat@Y)*Y)@(y-Y)
 assert abs(tiltParallel+tiltTrans-v['seat_tilt'])<1e-12
 z=dict(axesErr=old-f35[uid],tiltParallel=tiltParallel,tiltTrans=tiltTrans,momentTrans=norm(Mseat-(Mseat@Y)*Y),axisCheck=norm(y-R[19]@R0[-1,:,1]),cg_err_mm=max(abs(m@X/M-[obj["cg"+s] for s in "xyz"])),archived=old,rail=rail,rigid=-work(J,E),foot=foot,gravity=grav,seatTotal=sum(list(v.values())[:3]),gap=-work(J,E)-old,closure=-work(J,E)-old-sum(v.values()),force_err=max(abs(e[:3])),moment_err=max(abs(e[3:])),tilt_deg=np.degrees(np.arccos(np.clip(Y@y,-1,1))),origin_diff_mm=norm(Os-S[1]),origin_recovery_err_mm=norm(Os-O-x[12:15]),**dict(zip('Fz Mx My'.split(),G0[2:5])),**v)
 return z,v,J,E
cuts=[];groups=[];anchors=[];K={};D={};ticks=[];summary=[]
cur=html.find(b'db9=')
for r in kn:
 uid=r['uid']
 pos=html.find(('"uid":"'+uid+'"').encode(),cur);assert pos>0;cur=pos
 obj=json.loads(html[html.rfind(b'{"route"',0,pos):html.find(b'},{"route"',pos)+1])
 P=np.array([obj['direct'][r['anchor']]for r in g]).reshape(-1,3,4)
 X=(P[:,:,:3]@loc[...,None])[...,0]+P[:,:,3]
 R=P[:,:,:3]@R0.transpose(0,2,1)
 G=grid[uid][:720];J=jac(X,R)[0,:,1]
 z,v,J,E=cut(uid,X,R,G,J,P,obj['tau'][1])
 anchors.append(dict(W=r['W'],uid=uid,**z))
 K[int(r['F61'])]=(uid,z,v,J,E)
save('anchors',anchors);save('cuts',cuts);save('gravity',groups)
print("n",len(anchors),max(abs(a["axesErr"])for a in anchors),max(a["axisCheck"]for a in anchors),max(a["cg_err_mm"]for a in anchors))
for a in rows(d64+'safe_dynamic.csv'):
 f0=lambda k:float(a[k+'_L_M2'])
 D[int(a['n']),int(a['tick'])]=np.array([f0('tau')-f0('delta'),f0('static')])
for r in tim:
 a,b,h,n,w=map(int,[r[k]for k in ('start','end','tick','new','W')])
 la,za,va,ja,ea=K[a];lb,zb,vb,jb,eb=K[b]
 for i in range(n):
  t=h+i
  if (17,t)not in D:continue
  u=i/n;H=u**3*(10-15*u+6*u*u)
  mix=lambda a,b:a+H*(b-a)
  v={k:mix(y,vb[k])for k,y in va.items()}
  cross=H*(1-H)*np.sum((jb-ja)*(eb-ea))
  old=mix(za['archived'],zb['archived']);rig=-np.sum(mix(ja,jb)*mix(ea,eb))
  ticks.append(dict(W=w,tick=t,left=la,right=lb,H=H,archived=old,rigid=rig,gap=rig-old,otherJoints=sum(v[k]for k in ["BA","AC","C_CP","D_DP","DP_CP"]),tiltParallel=mix(za["tiltParallel"],zb["tiltParallel"]),tiltTrans=mix(za["tiltTrans"],zb["tiltTrans"]),seatTotal=mix(za['seatTotal'],zb['seatTotal']),interpolation=cross,closure=rig-old-sum(v.values())-cross,driveErr=max(np.max(abs(D[k,t]-[old,rig]))for k in (17,19)),**v))
save('ticks',ticks)
for w in range(1,6):
 rowsW=[a for a in ticks if a['W']==w];z=dict(W=w,ticks=len(rowsW))
 for key in ['gap','archived','rigid','seatTotal',*va,'interpolation','closure','driveErr']:
  y=[a[key] for a in rowsW];z[key+'_min']=min(y);z[key+'_max']=max(y)
 summary.append(z)
save('summary',summary)
save('inputs',list(files.values()))
print('anchor_err',[(k,max(abs(a[k])for a in anchors))for k in ['rail_error','closure','force_err','moment_err','origin_recovery_err_mm']])
print('tick_err',[(k,max(abs(a[k])for a in ticks))for k in ['closure','driveErr','grid_to_F64','interpolation']])
print([r for r in ticks if r['tick'] in [1733,4657]])
assert len(ticks)==2062 and len(D)==2*len(ticks)
assert max(abs(a['closure'])for a in ticks)<1e-10
assert max(abs(a['driveErr'])for a in ticks)<1e-8
assert max(abs(a['rail_error'])for a in anchors)<1e-7



