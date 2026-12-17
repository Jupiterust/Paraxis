from math import pi,sin,cos,asin,acos,degrees,radians,sqrt
import csv
def wr(n,d):
 with open(n+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(d[0]));w.writeheader();w.writerows(d)
def rd(n):
 return list(csv.DictReader(open(n+'.csv',encoding='utf-8-sig')))
E=210000;w=.35;t=.60;I=w*t**3/12
L=9.6*(2*pi-2*asin(.65/9.6))
out=[]
for R0 in [9.50,9.55,9.58]:
 for R in [9.6,9.9,10.65,10.70]:
  k=1/R0-1/R
  out.append(dict(start=R0,R=R,bending=E*t/2*k,generalized=E*I*k*L/R**2,U=.5*E*I*L*k*k,gap=2*R*sin(pi-L/(2*R))))
wr('band10',out)
print(out[4:8])
out=[]
for J,R,beta in [(j,r,b)for j,r in [('J9',10.),('J10',9.60)]for b in (30,45,60,90)]:
 q=radians(beta);C=R**3*(q/2-sin(2*q)/4)/(E*I)
 for gap in [.04,.08,.12,.16]:
  force=gap/C
  out.append(dict(J=J,R=R,beta=beta,gap=gap,F=force,bending=force*R*sin(q)*t/(2*I)))
wr('peel10',out);print([i for i in out if i['beta']==60 and i['gap']==.08])
out=[]
# independent lip comparison. axial prying load, radial wing force
for name,a,t0 in [('J9mid',.30,.16),('J9out',.30,.17),('J10out',.70,.235),('J10centroid',.35,.235),('J10tab',.90,.31),('J9H',.76,.20)]:
 for b in ([.175,.35] if name in ('J10tab','J9H') else [.5,1.,2.,5.]):
  for f in (1.,2.,5.,10.):
   out.append(dict(name=name,span=a,thickness=t0,width=b,force=f,bend=6*f*a/(b*t0**2),shear=1.5*f/(b*t0)))
wr('wing10',out)
print([r for r in out if (r['force'],r['width'])in ((5,1),(1,.175))])
# axial and radial ranges
out=[]
for tag,ring,lip,band,step,reg,zerr,gap,tilt,off,stem,root,loss in [
 ('nom',1.37,.245,.35,.68,.0,.02,.65,0.,0.,.45,9.3,0),
 ('trial',1.365,.25,.355,.685,.01,.025,.67,.005,.09,.44,9.25,.03)]:
 allow=ring-2*lip-2*band-reg-zerr
 side=ring-lip-step-band-reg-zerr-tilt
 overlap=1.35-gap-(gap-stem)-off-loss
 alpha=degrees(asin((gap+off)/root)-asin(stem/root))
 split=90-alpha-degrees(asin((gap+off)/root)+asin(.05/root))
 out.append(dict(tag=tag,both_slack=allow,axial_tab_slack=side,overlap=overlap,turn=alpha,split=split))
wr('fit10',out);print(out)
# centring 2D nose path over all angles in cap span
out=[]
for k in range(301):
 x=.001*k;r=9.6+x;d=.96*x;A=r*sin(pi-L/(2*r))
 out.append(dict(R=r,offset=d,inner=r-.30-d-9.30,side=A-1.35,
    roof=9.98-sqrt((r+.30)**2+d*d-2*d*sqrt((r+.30)**2-1.35**2))))
wr('guide10',out);print('cap',min(i['roof']for i in out),'floor',min(i['inner']for i in out))
assert max(float(t['V']) for t in rd('path10') if t['mode']!='bad_center')<1e-6
assert min(float(t['gap']) for t in rd('path10') if t['mode']=='shift')>.016
print('ring',max(float(t['ring'])for t in rd('ring10')))

