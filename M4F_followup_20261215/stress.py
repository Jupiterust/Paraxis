"""M4-F2 engineering arithmetic only. N, mm, MPa, micrometres."""
from pathlib import Path
import json,csv,hashlib,math,numpy as np
from math import pi,hypot,sqrt
d=Path(__file__).parent
def dump(file,rows):
 with (d/file).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
def mag(x):return np.linalg.norm(np.max(np.abs(x),axis=1))
def W(x):return pi*(x**4-4.4**4)/(32*x)
def eq(x,M,A):return hypot(M/W(x)+4*A/pi/(x*x-4.4**2),sqrt(3)*5000/W(x))
rows=[];old=list(csv.DictReader((d.parent/'M4F_20261214/drive.csv').open(encoding='utf-8-sig')))
for path,h in json.loads((d/'J_inputs.json').read_bytes()).items():
 b=(d.parent/path).read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==h
 for side,leg in zip('LR',json.loads(b)['legs']):
  key=(Path(path).name if 'leaf' in path else Path(path).stem)+'_'+side
  for i,o in enumerate(leg['support']['outputs'],1):
   F,M=np.split(np.array(o['O_on_support']),2)
   R=mag(F[::2]);A=mag(F[1:2]);m=1000*mag(M[::2]);T=1000*mag(o['holding_Nm'])
   near,far=map(lambda z:np.array(o[z]),('near_N','far_N'))
   n=mag(near[::2]);f=mag(far[::2])
   tr=np.array(next(v for v in (d/('r_F0_'+side+'.tsv')).read_text().splitlines() if v.split('\t')[1]==f'N{i}_case').split('\t')[2:11],float).reshape(3,3)
   assert np.linalg.norm(np.eye(3)-tr@tr.T)<1e-10
   x,y,z=abs(tr@near.mean(1))+abs(tr)@(np.ptp(near,axis=1)*.5)
   M9=max(m+7.75*R,f*18);M84=f*14.9
   prev=next(a for a in old if a['key']==key and int(a['channel'])==i)
   bend=(m+7.8*R)/W(7.1)
   for col,value in zip(('groove1_MPa','near_N','far_N','T_Nmm','bolt_pull_N','bolt_transverse_N'),(bend,n,f,T,x,hypot(y,z))):
    assert abs(float(prev[col])-value)<1e-6
   rows.append(dict(key=key,ch=i,Fr=R,Fa=A,Mr=m,T=T,near=n,far=f,F_old=bend,F_VM10=eq(7.1,m+7.8*R,A),F2_shaft=M9/W(9),F2_ring=M84/W(8.4),F2_VM10=max(eq(9,M9,A),eq(8.4,M84,A)),Fx=x,Fy=y,Fz=z,cheek_press=y/(3.5*6),root8=y*2.75/12,root6=y*2.75/9,edge8=y*4.5/12,bolt_proxy=x+10*y/5,bolt_stress=(x+2*y)/(pi*1.5**2),bolt_if_seated=(x+8.25*y/5)/(pi*1.5**2)))
assert len(rows)==len(old)==96
dump('loads.csv',rows)
mx={k:max(a[k] for a in rows) for k in list(rows[0])[2:]}
print(mx)
D=11;K=(18**2+D**2)/(18**2-D**2);H=sqrt(K*K+K+1)
C=11000*((K+.33)/69000+((121+4.4**2)/(121-4.4**2)-.29)/205000)
out=[]
for L in [13.4,12.4]:
 for mu in [.12,.10,.08]:
  for hot,shaft in [(40,40),(40,0),(60,60)]:
   drift=.011*(24*hot-11.5*shaft)
   dp=max(2*r['Fr']/(pi*D*L)+12*(r['Mr']+.1*r['Fr'])/(pi*D*L*L) for r in rows)
   tau=hypot(20000/D,mx['Fa'])/(pi*D*L)
   low=C*(dp+tau/mu)+drift+2
   high=C*(sqrt(275**2-3*tau*tau)/H-dp)-drift
   pmin=(30-2-drift)/C-dp;pmax=(33+drift)/C+dp
   out.append(dict(L=L,mu=mu,hub_swing_K=hot,shaft_swing_K=shaft,C=C,dp=dp,tau=tau,lo_um=low,hi_um=high,hot_contact=pmin,slip_margin_MPa=mu*pmin-tau,cold_peak=pmax,VM_MPa=hypot(pmax*H,sqrt(3)*tau),radial_growth_mm=2*pmax*5.5**2*9/(69000*(81-5.5**2)),covers_30_33=low<=30 and high>=33))
dump('fit.csv',out)
for r in out:print([round(r[k],3) for k in ('L','mu','hub_swing_K','shaft_swing_K','lo_um','hi_um','slip_margin_MPa','VM_MPa')])

