import json,csv,numpy as np,hashlib,itertools
from math import pi,sin,cos,atan2,sqrt,hypot
from pathlib import Path
d=Path(__file__).parent
G=json.loads((d/'geometry.json').read_bytes())
J=json.loads((d/'J_inputs.json').read_bytes())
def save(n,L):
 with (d/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,L[0]);w.writeheader();w.writerows(L)
def W(D,b):return pi*(D**4-b**4)/(32*D)
def mag(a):return np.linalg.norm(np.max(abs(a),axis=1))
def proj(R,m):return np.abs(R@m.mean(1))+abs(R)@(np.ptp(m,axis=1)*.5)
D=11;L=13.4
K=(18**2+D**2)/(18**2-D**2)
C=D*((K+.33)/69000+((D**2+4.4**2)/(D**2-4.4**2)-.29)/205000)
press=[];ear=[];stats={}
for path,h in J.items():
 b=(d.parent/path).read_bytes();assert hashlib.sha256(b).hexdigest().upper()==h
 for i,leg in enumerate(json.loads(b)['legs']):
  a=leg['support'];k=Path(path).name
  key=(k if k.startswith('leaf') else k[:-5])+'_'+'LR'[i]
  g=G[key];p=g['p'];r=g['r']
  Q=np.array([[cos(p),0,-sin(p)],[0,1,0],[sin(p),0,cos(p)]])@np.array([[1,0,0],[0,cos(r),sin(r)],[0,-sin(r),cos(r)]])
  for j,o in enumerate(a['outputs']):
   c=g['channels'][j];O,U,V=map(np.array,[c['O'],c['U'],c['V']])
   F,M=np.split(np.array(o['O_on_support']),2)
   Fr=mag(F[[0,2]]);Fa=mag(F[[1]]);T=mag(np.array(o['holding_Nm']))*1000
   Mr=mag(M[[0,2]])*1000+.1*Fr
   dp=2*Fr/(pi*D*L)+12*Mr/(pi*D*L**2)
   near,far=map(lambda n:np.array(o[n]),('near_N','far_N'))
   f=mag(far[[0,2]]);n=mag(near[[0,2]])
   tr=np.array(next(v for v in (d/('r_F0_'+key[-1]+'.tsv')).read_text().splitlines() if v.split('\t')[1]==f'N{j+1}_case').split('\t')[2:11],float).reshape(3,3)
   B=proj(tr,near)
   def rib(z):
    # Signed coordinate support bound on rectangle corners for a solid 6x10 nominal section
    def normal(i,j,t):
     coeff=np.array([i*t/60,-j*t/100,1/60+i*13/60])
     return coeff@tr
    mx=0
    for h1,h2 in itertools.product([-1,1],repeat=2):
     mx=max(mx,sum(np.max(normal(h1,h2,t-z)[:,None]*y,axis=1).sum() for t,y in [(12,near),(30,far)] if t>z),-sum(np.min(normal(h1,h2,t-z)[:,None]*y,axis=1).sum() for t,y in [(12,near),(30,far)] if t>z))
    return mx
   press.append(dict(key=key,channel=j+1,Fr=Fr,Fa=Fa,T_Nmm=T,M_Nmm=Mr,pressure_perturb_MPa=dp,traction_MPa=hypot(2*T/D,Fa)/(pi*D*L),groove1_MPa=(Mr+7.7*Fr)/W(7.1,4.4),groove2_MPa=f*14.9/W(7.1,4.4),nominal_body_MPa=max(f*18,Mr+7.7*Fr)/W(7.8,4.4),near_N=n,far_N=f,web_root_MPa=rib(0),web_mid_MPa=rib(15),bolt_pull_N=B[0],bolt_transverse_N=hypot(B[1],B[2]),preload_mu02_N=B[0]+hypot(B[1],B[2])/.2))
   for end,l in [('U',9.2),('V',12)]:
    v=np.array(o['rod_force_on_rod_'+end+'_N'])
    if end=='U':
     z=np.array([0.,1.,0.]);x=(O-U)/np.linalg.norm(O-U);eps=(c['Urad']+1e-6)/23.9
    else:
     z=Q[:,1];x=-Q[:,2];eps=g['dp']+g['dr']
    x1,y1,z1=proj(np.array([x,np.cross(z,x),z]),v)+eps*mag(v)+1e-6
    radial=hypot(x1,y1)
    b,t=9.5,2.2
    strong=3*y1*l/(t*b*b);weak=6*z1*l/(b*t*t)
    ear.append(dict(key=key,channel=j+1,end=end,Fx=x1,Fy=y1,Fz=z1,radial_N=radial,axial_MPa=x1/(2*b*t),strong_MPa=strong,weak_MPa=weak,combined_MPa=x1/(2*b*t)+strong+weak,pin_center_MPa=radial*11.4/4/W(4,1.6),pin_uniform_MPa=radial*(11.4/4-5/8)/W(4,1.6),collar_MPa=z1/(pi*(2.6**2-2**2))))
assert len(press)==96 and len(ear)==192
save('drive.csv',press);save('ears.csv',ear)
for a,b in [('drive',press),('U',ear[::2]),('V',ear[1::2])]:
 stats[a]={t:max(r[t] for r in b) for t in b[0] if t not in ('channel','end','key')}
stats['pin_challenge_MPa']=765.8*11.4/4/W(4,1.6)
stats['fit_C_um_MPa']=C*1000
stats['K']=K
pmax=275/sqrt(K*K+K+1)
stats['yield_pressure_MPa']=pmax
fit=[]
for mu in (.06,.08,.10,.12,.15,.18,.2):
 for heat in (0,20,40,60):
  # 20 C reference. either global uniform temp swing or hotter hub.
  for ds in (heat,0) if heat else (0,):
   drift=D*(24*heat-11.5*ds)*.001
   for load in ('J','10Nm'):
    req=max(v['pressure_perturb_MPa']+hypot(2*(v['T_Nmm'] if load=='J' else 10000)/D,v['Fa'])/(pi*D*L*mu) for v in press)
    hi=pmax-stats['drive']['pressure_perturb_MPa']
    # symmetric ± thermal differential, 2um bedding loss at hot edge, 0 at cold
    lo=C*1000*req+drift+2
    hi=C*1000*hi-drift
    fit.append(dict(mu=mu,dT_hub=heat,dT_shaft=ds,load=load,minimum_um=lo,maximum_um=hi,span_um=hi-lo,fit_25_29=lo<=25 and hi>=29,required_pressure_MPa=req))
save('fits.csv',fit)
stats['near_thrust_area_mm2']=pi*(6**2-4**2)
stats['shaft_ID4p4_torsion_MPa']=10000/(2*W(11,4.4))
print(stats)
(d/'stress.json').write_text(json.dumps(stats,indent=2))
