"""DP04 planar balance between two dead-zone bands and reversible flat flanks. N, mm."""
from math import *
import csv,json,hashlib
from itertools import product
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
e=Path('E:/Paraxis')
def bind(r,h,items):
 sha=lambda f:hashlib.sha256((e/r/f).read_bytes()).hexdigest().upper()
 assert sha('SHA256.txt')==h
 refs={l[66:]:l[:64] for l in (e/r/'SHA256.txt').read_text().splitlines()}
 assert all(sha(n)==refs[n] for n in items)
 return {r+'/'+n:refs[n] for n in items}
a='M4J2R2_20261216'
b='M4J2_20261216'
src=bind(a,'A00F8498C14AA55D7CB28CC2F57AE488D32BBBE0323490297A1199DC791DC097',['insert/dogs.csv','combined.csv','dp_load.csv','build_c.py','insert/core.csv','insert/calc.py','REPORT.md'])
src.update(bind(b,'780275D8F5E1480E469204E8DC977E479E3FF3870946F895FD3931CC27459A0A',['balance/share.csv']))
src.update(bind('M4J2R3_20261216','811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8',['insert/calc.py','DP04.step','build.py']))
src.update(bind('M4K_20261216','D675092981E91390E5D8D3D905574D6F28931099C83A2BC9A8A564D1F64BEB28',['wide_feedback.csv','wide.csv','K01_F0_L.step','geom.py']))
(p/'sources.json').write_text(json.dumps(src,indent=2))
def rows(q):return list(csv.DictReader(q.open(encoding='utf-8-sig')))
def put(name,out):
 with (p/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(out[0]));w.writeheader();w.writerows(out)
rec=rows(e/a/'combined.csv')
load=[x for x in rows(e/b/'balance/share.csv') if x['scenario']=='ref']
core=next(r for r in rows(e/a/'insert/core.csv') if float(r['D'])==10.76)
ref=next(r for r in rows(e/a/'insert/dogs.csv') if float(r['B'])==8 and r['relief']=='0.4')
R=float(ref['r']);I=float(ref['I']);A=float(ref['A']);t=float(ref['t_flank'])
G=69000/2.66
# Tube wall section: circular capsule at DP pin station, under bending about y
def net(radius,size):
 a=asin(size/radius)
 return (radius**2*(pi-2*a-sin(2*a)),radius**4*(pi/4-a/2-sin(2*a)/3-sin(4*a)/24))
At,It=np.subtract(net(7,1.775),net(5.5,1.775));Wt=It/sqrt(49-1.775**2)
Ac,Ic=net(5.38,1.506);Wc=Ic/sqrt(5.38**2-1.506**2)
assert abs(Wc-float(core['Wy']))<1e-6
def tongue(L):
 c=.4;fl=L-c;arm=(L+c)/2
 C=(arm**3/3-fl**3/24+fl**3/20)/(69000*I)+(c+fl/3)/(5/6*G*A)
 return C,arm
assert abs(1/tongue(5)[0]-float(ref['k']))<1.e-5
def torque_room(T,theta,X):
 # center travel on outer wall, conservative budget for offsets as DP03
 twist=abs(T)*X/G*(1/(pi*(7**4-5.5**4)/2)+1/(pi*5.38**4/2))
 return .24-.03-.020-.0085*7/5.375-.003-7*tan(abs(theta)+twist)
def block(S,X,L,T,M,V,N,k,gap,lead,label,dog_gap=.020):
 c,h=tongue(L)
 y=2.5;z=y+S
 beta=(y+h)/S;F=T/R
 o=[(z*V-M)/S,(M-y*V)/S,F/2,-F/2]
 v=[-1-beta,beta,.5,.5]
 # f_i=o_i+v_i*Q, conjugate displacement q_i=c_i*f_i+sign(f_i)*g_i+bias_i
 soft=[1/k,1/k,c,c]
 g=[gap/2,gap/2,dog_gap/2,dog_gap/2]
 bias=[0,0,lead/2,lead/2]
 slope=sum(dx*dx*r for dx,r in zip(v,soft))
 zero=sum((r*u+w)*dx for dx,u,r,w in zip(v,o,soft,bias))
 cuts=[-u/dx for dx,u in zip(v,o)]
 shift=zero-sum(abs(dx)*m for dx,m in zip(v,g))
 for cut,dx,m in sorted(zip(cuts,v,g)):
  Q=-shift/slope
  if Q<=cut:break
  shift+=2*abs(dx)*m
  if -shift/slope<=cut:
   Q=cut;break
 else:Q=-shift/slope
 forces=[u+dx*Q for u,dx in zip(o,v)]
 d=[r*f+w+(copysign(m,f) if abs(f)>1.e-8 else 0.) for f,r,w,m in zip(forces,soft,bias,g)]
 residual=sum(dx*q for dx,q in zip(v,d))
 for j,f in enumerate(forces):
  if abs(f)<=1.e-8:
   d[j]-=max(-g[j],min(g[j],residual/v[j]))
   residual=sum(dx*q for dx,q in zip(v,d))
 assert abs(residual)<1e-10,residual
 n,f,U,W=forces
 assert max(abs(n+f+U+W-V),abs(n*y+f*z-h*(U+W)-M),abs((U-W)*R-T))<1.e-6
 phi=(d[1]-d[0])/S
 theta=(d[2]-d[3])/(2*R)
 H=max(abs(U),abs(W)); peak=max(abs(n),abs(f))
 tilt=abs(phi)*1000
 inner=max(abs(d[0]+(x-y)*phi) for x in (5.5,S-.5))
 mc=f*(z-X)
 mt=M-X*V-mc
 return dict(case=label,dog_gap=dog_gap,S=S,X=X,L=L,T=T,M=M,V=V,N=N,k=k,gap=gap,lead=lead,near=n,far=f,armQ=-h,Q=Q,tongueA=U,tongueB=W,share=H/(abs(F)) if abs(F)>1e-8 else None,reverse=int(U*W>1.e-6),tongue_MPa=B*.5*h*H/I,mean_shear=H/A,nom_vm=hypot(B*.5*h*H/I,sqrt(3)*H/A),face_MPa=H/(t*(L-.4)),band_MPa=peak/(10.96*5),tilt=tilt,slot_room=torque_room(T,theta,X),mid_room=.10+.5*gap-inner,core_Nmm=mc,tube_Nmm=mt,core_MPa=abs(mc)/Wc+abs(N)/Ac,tube_MPa=abs(mt)/Wt+abs(N)/At,pin_shift=abs(phi)*7,eq=residual)
feedback=rows(e/'M4K_20261216/wide_feedback.csv')
q,w=np.polynomial.legendre.leggauss(60)
out=[]
for D,B in [(14,8),(16,8),(18,8),(18,9),(20,8)]:
 a=B/2;r=D/2
 area=np.sqrt(r*r-(a*q)**2)-np.sqrt(5.5**2-(a*q)**2)-.30
 A=a*(area@w);I=a**3*(area@(w*q*q))
 r1=sqrt(5.5**2-a*a)+.15;r2=sqrt(r*r-a*a)-.15
 R=(r2+r1)*.5;t=r2-r1
 contact=[]
 for rr in feedback:
  vals=[float(rr[k]) for k in 'T M V N k gap lead'.split()]
  u=block(35,22,5,*vals,int(rr['id']))
  u.update(end=rr['end'],D=D,B=B)
  if D==14:
   for m,n in [('tongue_MPa','tongue'),('near','near'),('far','far'),('tube_MPa','tube')]:
    assert abs(u[m]-float(rr[n]))<1e-6
  contact.append(u)
 if (D,B)==(18,8):put("dp05.csv",contact)
 for foot in (True,False):
  g=[row for row in contact if (row['case']<96)==foot]
  T=max(abs(row['T']) for row in g)
  F=T/R
  bnd=dict(D=D,B=B,foot=foot,A=A,I=I,R=R,flank=t,k=1/tongue(5)[0],reversal_deg=degrees(.02/R),T=T,single_root=a*2.7*F/I,single_shear=F/A,single_face=F/(4.6*t),single_vm=hypot(a*2.7*F/I,sqrt(3)*F/A),min_slot=min(r['slot_room'] for r in g),min_mid=min(r['mid_room'] for r in g))
  for n in ['tongue_MPa','face_MPa','mean_shear','nom_vm','band_MPa','core_MPa','tube_MPa']:
   m=max(g,key=lambda r:r[n]);bnd[n]=m[n];bnd[n+'_id']=str(m['case'])+'_'+m['end']
  bnd['share_high']=max(row['share'] for row in g if abs(row['T'])>.95*T)
  out.append(bnd);print(D,B,foot,*[round(bnd[k],4) for k in ['R','k','tongue_MPa','mean_shear','nom_vm','face_MPa','single_vm','share_high','min_slot','min_mid']])
put('compare.csv',out)
# Sensitivity to offset of effective load centroid across flank depth and axial edge contact
out=[]
for D,B in [(14,8),(18,8),(18,9)]:
 a=B/2;r=D/2
 area=np.sqrt(r*r-(a*q)**2)-np.sqrt(5.5**2-(a*q)**2)-.30
 A=a*(area@w);I=a**3*(area@(w*q*q))
 r1=sqrt(5.5**2-a*a)+.15;r2=sqrt(r*r-a*a)-.15
 shoulder=lambda x:x*x*acos((a+.01)/x)-(a+.01)*sqrt(x*x-(a+.01)**2)
 for T,fR,fL in product([6540.3859298,12733.59399],[.5,1],[.5,1]):
  R=r1+.5*(r2-r1)*fR;t=(r2-r1)*fR;h=5-2.3*fL
  F=T/R
  moment=F*h*a/I
  out.append(dict(D=D,B=B,T=T,radial_fraction=fR,length_fraction=fL,lever=R,h=h,area=2*(shoulder(r)-shoulder(5.5)),face=F/t/(4.6*fL),bend=moment,nom_vm=hypot(moment,sqrt(3)*F/A)))
put('edge.csv',out)
