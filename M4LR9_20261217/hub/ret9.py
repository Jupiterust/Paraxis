from math import pi,asin,sin,cos,radians,degrees
import numpy as np,csv
def save(name,rows):
 with open(name+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def rd(name):
 return list(csv.DictReader(open(name+'.csv',encoding='utf-8-sig')))
# q=F3 from the parent model before numerical projection. q0 removes friction.
eyes=rd('../eyes9'); rows=[];ch=[]
for tag in sorted({r['tag']for r in eyes}):
 e=dict(np.load('../'+tag+'.npz'))
 sub=[r for r in eyes if r['tag']==tag]
 assert len(sub)==8*len(e['ix'])
 for j in range(len(e['ix'])):
  for k,name in enumerate(('LC','LD','RC','RD')):
   r,u=sub[8*j+2*k:8*j+2*k+2]
   assert r['part']==name[-1]+'2' and u['part']==name[-1]+'3' and r['motor'][0]==name[0] and int(r['ix'])==e['ix'][j] and int(r['mirror'])==e['flip'][j]
   q,W,z,drag,a,b,spare=[e[l][k,j] for l in ('q','W','z','drag','a','b','spare')]
   dif=max(abs(float(u['Fx'])-q),abs(float(r['Fx'])-(W-q)))
   assert dif<1e-5
   if abs(z)<1e-8:
    assert spare>0
    q0=0 if k<2 else W
   else:q0=q-drag*np.sign(z)
   assert abs(q-q0)<=drag+1e-7
   Fa=W-q0;Fb=q0
   if spare>1e-8:assert abs(Fb if k<2 else Fa)<1e-7,(k,j,q,z,drag,W,Fb,Fa,spare,tag)
   ring=max(0.,Fa,-Fb);washer=max(Fb,0.);shoulder=max(-Fa,0.)
   rows.append(dict(tag=tag,ix=r['ix'],mirror=r['mirror'],name=name,ring=ring,washer=washer,shoulder=shoulder,F2=Fa,F3=Fb,friction=q-q0,projection_error=dif,ringP=4*ring/(pi*(6.98**2-6.825**2)-.20*.155),ringB=24*ring*3.47/(pi*13*1.36**2),washerB=24*washer*1.8/(pi*16.6*(.50 if k<2 else 1.03)**2)))
save('ring9',rows)
for key in ['ring','washer','shoulder','washerB','projection_error']:
 print(key,max(rows,key=lambda r:r[key]))
for cond in ['Q','P','e']:
 print(cond,max((r for r in rows if r['tag'].startswith(cond)),key=lambda r:r['ring']))
# independent lost-band scenarios. Nominal contact angle excludes half split; rigid band with tab.
w=.35;t=.60;E=210000.;I=w*t**3/12
L=10*(2*pi-2*asin(.65/10))
for r0 in [9.90,9.95,9.98]:
 for r in [10,10.28,10.40]:
  k=1/r0-1/r
  ch.append(dict(freeR=r0,R=r,gap=2*r*sin((2*pi-L/r)/2),M=E*I*k,sigma=E*k*t/2,U=.5*E*I*L*k*k,generalized=E*I*k*L/r**2))
save('band9',ch);print(ch[3:6])
# curved beam with one fixed end at angle beta from open tip; point radial load on tip
rows=[]
for w in [.35,.75]:
 for beta in [10,15,30,45,60,90]:
  th=radians(beta);R=10;I=w*t**3/12
  C=R**3*(th/2-sin(2*th)/4)/(E*I)
  for dr in [.09,.16,.28]:
   F=dr/C
   rows.append(dict(w=w,beta=beta,dr=dr,compliance=C,tip_force=F,bendMPa=F*R*sin(th)*t/(2*I)))
save('peel9',rows)
print([r for r in rows if r['dr']==.16 and r['w']==.35])
# local lip receives an assumed axial force P per contact patch, no sharing.
rows=[]
for lip in [.16,.17,.18,.28]:
 for length in [.5,1,2,pi*10/2]:
  for P in [1.,5.,10.,70.]:
   rows.append(dict(lip=lip,length=length,F=P,bend=6*P*.30/(lip**2*length),maxshear=1.5*P/(lip*length),p=P/(length*.16)))
save('lip9',rows)
# one keyed stop, single end bearing, no sharing
rows=[]
for radial in [.16,.28,.30]:
 for width in [.17,.34]:
  for P in [1,5,10]:
   rows.append(dict(radial=radial,width=width,F=P,stop_p=P/(width*radial),stop_bend=6*P*.30/(.410*.88**2),stop_shear=1.5*P/(.410*.88)))
save('stop9',rows)
# remaining turn from opening to split, accounting for trial mismatch
for halfslot,tab,shift,rad in [(.65,.45,0,9.7),(.67,.44,.09,9.65)]:
 # at the tab outer edge, gap cannot exceed this tangential shift under rigid concentric motion
 ang=asin(min(1,(halfslot+shift)/rad))-asin(tab/rad)
 print('turn,clear to split',degrees(ang),90-degrees(ang+asin((halfslot+shift)/rad)+asin(.05/rad)))
for m in set(r['mode']for r in rd('assembly9')):
 print(m,min((r for r in rd('assembly9') if r['mode']==m and not r['fixed'].endswith('monobloc')),key=lambda x:float(x['minimum']),default='n/a'))


