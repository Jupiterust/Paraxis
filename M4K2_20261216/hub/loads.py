from hubmodel import *
from math import pi,sqrt,hypot
from scipy.integrate import quad
locked()
a=rows(K/'shaft/affine.csv');wide=rows(K/'wide.csv')
def circ(r,h):
 f=lambda x:sqrt(r*r-x*x)
 return np.array([4*quad(g,h,r)[0] for g in (f,lambda x:x*x*f(x),lambda x:f(x)**3/3)])
def net(do,di,h):
 A,Ix,Iy=circ(do/2,h/2)-circ(di/2,h/2)
 return A,min(Ix,Iy)*2/do
def nm(d,h):return pi*(d*d-h*h)/4,pi*(d**4-h**4)/32/d
stores=[];bc=[];alt=[]
for i,r in enumerate(wide):
 for j in 'CD':
  u=a[i//2*2+int(j=='D')];assert u['arm']==j
  V,A,H,M=[float(u[k]) for k in ('tangent','axial','L','M_O_j')]
  N=float(r[j+'n']);A=abs(A)
  def mom(s):return hypot(M-s*N,V*(H-s))
  def stress(s,S):return A/S[0]+mom(s)/S[1]
  # Unilateral all-thrust-side comparison
  y=dict(id=i,arm=j,A=A,shoulder_bearing=A/(pi*(18**2-14.04**2)/4),washer_bearing=A/(pi*(18**2-14.1**2)/4),
         flare_bearing=A/(pi*(16.4**2-14.1**2)/4),flare_shear=A/(14*pi*.90),
         flare_bend=6*A*1.2/(pi*14*.90**2),washer_bend=6*A*1.95/(pi*14.1*.9**2),
         shaft_MPa=stress(93,nm(14,8)),shoulder_MPa=stress(96.2,nm(14,8)))
  stores.append(y)
  if j=='D':
   y.update(blind=stress(129,nm(14,8)),stem=stress(134,nm(14,0)),waist=stress(138,nm(12,0)))
  else:
   y.update(blind=None,stem=None,waist=None)
   far=np.array([V*(H-108),M-108*N])/28
   near=np.array([V,N])-far
   R=max(np.linalg.norm(near),np.linalg.norm(far))
   # C beam and core loads at s=122. Means under pin axial demand and potential overturning clearance 
   b=dict(id=i,A=A,R_near=np.linalg.norm(near),R_far=np.linalg.norm(far),p_band=R/(6*18.96),p_edge=R/(1*18.96),
    shaft_s105=stress(105,nm(18.96,14)),core_weak=A/net(18.6,14,3.02)[0]+np.linalg.norm(far)*14/net(18.6,14,3.02)[1],
    tube_weak=A/net(22,19,3.12)[0]+np.linalg.norm(near)*14/net(22,19,3.12)[1],
    tube_end=stress(139,nm(22,19)),pin_shear=A/(pi*3**2/4),tube_hole=A/(3*1.5),core_hole=A/(3*2.3),pin_bend=A*3*32/(pi*3**3),
    rock_wall_um=1000*11*.04/28,still_um=1000*(.06-.01-11*.04/28),shift_if20k_um=1000*(.06-.01-11*(.04+np.linalg.norm(near-far)/20000)/28),
    shift_if100k_um=1000*(.06-.01-11*(.04+np.linalg.norm(near-far)/100000)/28),k_required=np.linalg.norm(near-far)/(.05*28/11-.04))
   bc.append(b)
   for k in (20000,100000):
    d=np.linalg.norm(near-far)
    tilt=(.04+d/k)/28
    dc=.02+hypot(V,N)/(2*k)
    alt.append(dict(id=i,k=k,p_band=R/(5.85*18.96),tube_weak=A/net(22,19,3.20)[0]+np.linalg.norm(near)*14/net(22,19,3.20)[1],
     tilt_mrad=tilt*1000,pin_old_um=(.05-11*tilt)*1000,pin_new_um=(.09-11*tilt)*1000,shoulder_um=(.15-11*tilt)*1000,
     shoulder_with_float_um=(.15-.11-11*tilt)*1000,
     head_um=(.03-dc-2.5*tilt)*1000,
     radial_um=(.09-dc)*1000))
save('alternate.csv',alt)
for k in (20000,100000):
 for i in (0,96):
  z=[u for u in alt if (u['id']<96)==(i==0) and u['k']==k]
  print('alternate',k,i,[(n,round((min if n.endswith('um') else max)(r[n] for r in z),3)) for n in z[0]])
save('shaft.csv',stores);save('connection.csv',bc)
for k in ('C','D','coupler'):
 for lo in (0,96):
  z=[r for r in (bc if k=='coupler' else stores) if (r['id']<96)==(lo==0) and r.get('arm',k)==k]
  print(k,lo,[(n,round(max(float(r[n]) for r in z),4)) for n in z[0] if z[0][n] is not None and n not in ('arm','id')])
  if k=='coupler':print('gaps',[(n,min(r[n] for r in z)) for n in ('shift_if20k_um','shift_if100k_um')])
print('head_r',hypot(11.7,2.5),'pre',64.90-.9*(16.4**2-12**2)/(14**2-12**2))
