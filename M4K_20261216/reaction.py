from rays import *
from math import pi,hypot,tan
w=rows('wide.csv');a0=rows('shaft/affine.csv')
assert len(w)==176
out=[];teeth=[]
for i,r in enumerate(w):
 y=lambda k:float(r[k])
 for n,j in enumerate('CD'):
  a=a0[i//2*2+n];assert a['arm']==j and int(a['i'])==i//2
  H,A,V,N0,h,M=[float(a[k]) for k in ('L','axial','tangent','N0','N_z','M_O_j')]
  N=N0+h*y('Pn')
  assert max(abs(y(j+'n')-N),abs(y(j+'_Ta')),abs(y(j+'_Bb')+H*N-M))<1e-6
  for diam,bore in ([(14,8),(14,10),(14,11),(16,12)] if n==0 else [(14,8),(14,10),(14,11),(12,8)]):
   R2=np.array([(H-69)*V,M-69*N])/24;R1=[V,N]-R2
   assert np.linalg.norm(69*R1+93*R2-[H*V,M])<1e-6
   heavy=max(np.linalg.norm(R1),np.linalg.norm(R2))
   def stress(d,h,s):return 4*abs(A)/pi/(d*d-h*h)+32*d*hypot((H-s)*V,M-s*N)/pi/(d**4-h**4)
   out.append(dict(id=i,arm=j,D=diam,d=bore,axial=A,R1j=R1[0],R1n=R1[1],R2j=R2[0],R2n=R2[1],heavy=heavy,mean=heavy/diam/6,MPa=stress(diam,bore,93),seat=stress(9.94,0,H-80) if j=='C' else stress(14,0,102),grams=pi/4*(diam**2-bore**2)*(41 if j=='C' else 38)*.00785,tip_gap=(H-93)*.04/24+.02))
 T=1000*abs(y('T'));R=4.75974
 twist=T*22/(69000/2.66)*(1/(pi*(7**4-5.5**4)/2)+1/(pi*5.38**4/2))
 tilt=(T/R/98723.78+.020)/(2*R)
 teeth.append(dict(id=i,T=T/1000,one_lug=10.8*T/R/61.742752795805686,room=.24-.03-.020-.0085*7/5.375-.003-7*tan(tilt+twist)))
write('reactions.csv',out);write('slot.csv',teeth)
def show(q,keys):
 print(' '.join(k+' %.4f/%s'%max((abs(float(r[k])),int(r['id'])) for r in q) for k in keys.split()))
for a,b in [(0,96),(96,176)]:
 print(a)
 show([dict(r,id=i) for i,r in enumerate(w) if a<=i<b],'T C P D Pn v_mm Dv twist_deg D_liner C_liner P_liner D_pin')
 show(teeth[a:b],'one_lug');print(min(x['room'] for x in teeth[a:b]))
 for j in 'CD':
  show([r for r in out if a<=r['id']<b and r['arm']==j and r['d']==8 and r['D']==14],'axial heavy mean MPa seat tip_gap')
 show([r for r in rows('wide_sections.csv') if a<=int(r['id'])<b],'Croot Droot D12')
 show([r for r in rows('wide_feedback.csv') if a<=int(r['id'])<b],'tongue tube core')
for q in [w[92]]+rows('vary.csv')[:5]:print([round(float(q[k]),4) for k in ('T','C','P','D','v_mm','D_liner')])
for j in 'CD':
 for bo in [8,10,11]:
  show([r for r in out if r['arm']==j and r['d']==bo and r['D']==14],'MPa grams')

