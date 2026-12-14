from pathlib import Path
import csv,hashlib,json,math,numpy as np
from math import pi,hypot
d=Path(__file__).resolve().parent
w=d.parent/'M4D_20261214'
src={r['path']:r['sha256'] for r in csv.DictReader((w/'sources.csv').open(encoding='utf-8-sig'))}
geom=json.loads((d/'geometry.json').read_bytes())
def upper(a):return np.abs(a).max(axis=-1)
def mag(a):return np.linalg.norm(upper(a))
def rot(p):return np.array([[math.cos(p),0,-math.sin(p)],[0,1,0],[math.sin(p),0,math.cos(p)]])
def normbox(a,R,dr):
 c=a.mean(1);return abs(R.T@c)+np.abs(R.T)@np.ptp(a,axis=1)*.5+dr*mag(a)+1e-7
def reactions(f,m,a):
 # coordinates local 1,2,3; axis 2
 fp=f[[0,2]];b=m[[2,0]]*np.array([[-1],[1]])*1000/a
 b.sort(axis=1)
 return [upper((fp+b)/2),upper((fp-b[:,::-1])/2)]
def save(n,rows):
 with (d/n).open('w',encoding='utf-8-sig',newline='') as f:
  o=csv.DictWriter(f,rows[0]);o.writeheader();o.writerows(rows)
 print(n,{k:round(max(x[k] for x in rows),4) for k,v in rows[0].items() if not isinstance(v,str)})
P=[];T=[];inputs={}
for key,g in geom.items():
 n=key[:-2];side=key[-1]
 path='F0F1_J_01/result/'+n+('' if n.endswith('.json') else '.json')
 b=(d.parent/path).read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==src[path]
 inputs[path]=src[path]
 a=json.loads(b)['legs']['LR'.index(side)]['support']
 assert a['frame']=='E computational'
 f,m=np.split(np.array(a['E_on_CPE']),2)
 rx,rz=reactions(f,m,21)
 rp,rm=map(np.linalg.norm,[rx,rz])
 F=mag(f[[0,2]]);M=mag(m[[0,2]])*1000;A=upper(f[1])
 Ib=pi*(10**4-6**4)/64
 # central force / couple, moment at load just beside discontinuity
 sigma=(F*10.5+M/2)*5/Ib
 delta=F*42**3/(48*200000*Ib)
 R=rot(g['p']);rf,rt=np.split(np.array(a['roll_S_on_I']),2)
 B=normbox(rf,R,g['dp']);C=normbox(rt,R,g['dp'])*1000
 # overestimate with absolute component maxima
 Q=np.linalg.norm(B[1:]+C[[2,1]]/13.5)/2
 sroll=(np.linalg.norm(B[1:])*6.75+np.linalg.norm(C[1:])/2)*32/(pi*8**3)
 # socket beam moment at station 40
 u=np.array([-.47509462180514683,0,.879934713675864])
 c=m.mean(1)*1000-40*np.cross(u,f.mean(1))
 sm=np.linalg.norm(c)+np.linalg.norm(np.ptp(m,axis=1))*500+20*np.linalg.norm(np.ptp(f,axis=1))
 P.append(dict(key=key,pitch_plus_N=rp,pitch_minus_N=rm,axial_N=A,pitch_p_MPa=max(rp,rm)/90,pitch_face_MPa=A/(pi*(7.5**2-5.02**2)),pitch_bend_MPa=sigma,pitch_F_defl_mm=delta,portal_web_MPa=max(x[1]/90+x[0]*28/150+A*28/135 for x in (rx,rz)),socket_M_Nmm=sm,roll_post_N=Q,roll_axial_N=B[0],roll_bend_MPa=sroll,roll_face_MPa=B[0]/(pi*(6**2-4.02**2)),post_root_MPa=Q/60+Q*56/120+B[0]*56/50))
 for j,out in enumerate(a['outputs']):
  f,m=np.split(np.array(out['O_on_support']),2)
  torque=mag(np.array(out['holding_Nm']))
  near,far=map(lambda k:np.array(out[k]),['near_N','far_N'])
  # shaft at shoulder 6.9, loaded between O and near center
  N=mag(near[[0,2]]);D=mag(far[[0,2]])
  bm=mag(m[[0,2]])*1000+mag(f[[0,2]])*7.8
  bb=max(bm,D*18)
  fv=np.array(out['rod_force_on_rod_V_N'])
  r=g['r'];Q=R@np.array([[1,0,0],[0,math.cos(r),math.sin(r)],[0,-math.sin(r),math.cos(r)]])
  V=normbox(fv,Q,g['dp']+g['dr'])
  tension=V[2]/4+12*(V[0]/8.5+V[1]/5.5)/4
  T.append(dict(key=key,channel=j+1,torque_Nm=torque,near_N=N,far_N=D,thrust_N=upper(f[1]),near_p_MPa=N/(7.8*6),far_p_MPa=D/(7.8*6),shaft_groove_MPa=bm*32/(pi*7.1**3),shaft_body_MPa=bb*32/(pi*7.8**3),flat_mean_MPa=torque*1000/(6.4*3**2),Vx_N=V[0],Vy_N=V[1],Vz_N=V[2],bolt_tension_N=tension,bolt_shear_N=hypot(*V[:2])/4))
assert len(P)==48 and len(T)==96 and len(inputs)==24
save('support.csv',P);save('drive.csv',T)
(d/'J_inputs.json').write_text(json.dumps(inputs,indent=2))
