from seat import *
import itertools
ref=readcsv(d5/'loads5.csv');src2=readcsv(d5/'bearing/loads.csv')
assert len(ref)==len(src2)==1408
# x=Y+3.5. True cylindrical widths are [−2.8,−1.0] and [−1.0,+2.8].
W=55.;a,b=1.8,3.8
r1,r2=-1.9,.9
def pair_peak(z):return max((q for q in ref if q['group']==z),key=lambda q:float(q['frontR']))
def equiv(R,k,rho,gap):
 # rigid outer ring constrained to remain parallel
 d=(R/W+b*k*rho*gap)/(a*k+b*k*rho)
 if d<gap:d=R/(W*k*a)
 A=W*a*k*d;B=W*b*k*rho*max(0,d-gap)
 assert abs(A+B-R)<1e-7
 return [d*1000,A,B,(A*r1+B*r2)/1000,max(A/(W*a),B/(W*b))]
def free(R,k,rho,gap):
 # two distinct equivalent point supports at strip midplanes, Hertz/edge effects omitted
 A=R*r2/(r2-r1);B=R-A
 d1=A/(W*a*k);d2=gap+B/(W*b*k*rho)
 assert abs(A*r1+B*r2)<1e-7
 tilt=(d2-d1)/(r2-r1)
 return [A,B,tilt*1e3,1000*(d1-r1*tilt),1e3*(d1-abs(tilt)*a/2),1e3*(d2-gap-abs(tilt)*b/2)]
ax=[];rows=[]
Rmax=27.3;Rmin=26.5
for v,q in zip(ref,src2):
 assert all(v[k]==q[k] for k in ['i','share','m'])
 R=float(v['frontR']);assert abs(R-float(q['R1']))<1e-6
 out=dict(i=v['i'],m=v['m'],share=v['share'],group=v['group'],front=R,axial=float(q['Fy']),rear=float(q['R2']),A=R*r2/(r2-r1),B=R*(-r1)/(r2-r1),full=R/(55*5.6),short=R/(55*a),Mmin=R/1e3,Mcenter=R*1.9/1e3,Nedge=R*1.9/Rmax,Nlin=R*1.9*4*Rmax/(Rmax**2+Rmin**2),seat_kcrit=R/(W*a*.04),clamp18=R*(1.9/2.8)/(.18*9))
 ax.append(out)
save('reaction.csv',ax)
for group in ['foot','Q1','450','challenge']:
 v=pair_peak(group)
 R=float(v['frontR'])
 print(group,max((r for r in ax if r['group']==group),key=lambda r:r['front']))
 for k,rho,um in itertools.product([200,500,1000,3000,10000],[.1,.5,1.,2.],[0,2,5,10,40]):
  g0=um/1000
  d,A,B,M,p=equiv(R,k,rho,g0);A1,B1,tilt,mid,left,right=free(R,k,rho,g0)
  rows.append(dict(i=v['i'],m=v['m'],share=v['share'],group=group,R=R,k=k,rho=rho,step_um=um,parallel_um=d,A=A,B=B,M_Nm=M,p_MPa=p,A_eq=A1,B_eq=B1,theta_mrad=tilt,center_um=mid,Amin_um=left,Bmin_um=right))
  if group in ['foot','challenge'] and rho in [.1,1.] and k in [500,1000] and um in [0,5,40]:
   print(group,k,rho,um,*[round(z,4) for z in [A,B,M,p,tilt,left,right]])
save('sensitivity.csv',rows)

