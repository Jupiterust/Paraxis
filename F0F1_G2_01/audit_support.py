from pathlib import Path
import runpy
globals().update(runpy.run_path(str(Path(__file__).with_name('audit_interval.py'))))
# Independent recheck on serialized outer boxes. Use a fresh uniqueness hull
# containing the full G1 coordinate boxes or both section enclosures.
from fractions import Fraction as Q
def section(row,i,s):
 c=row['kinematics'][i]
 def calc(q,d,e):
  return F(q)+F(d)*(F(s)-F(row['k'])/8)+span(*e)
 return [calc(q,d,e) for q,d,e in zip(c['anchor_u'],c['anchor_du'],c['delta_K'])]
def radian(i,v):
 a,b,c,d,r,p=v; out=[]
 for phi,theta,al,be,phase in [(a,b,60,50,-70),(c,d,65,45,65)]:
  pi=F.pi();alpha=pi*al/180;beta=pi*be/180
  for sign in (-1,1):
   # asin form cancels pi/2 in reference and actual branch.
   cos=(-alpha.cos()-sign*beta.cos()*theta.cos())/(beta.sin()*theta.sin())
   out.append((phi+cos.asin()-(-alpha.cos()/beta.sin()).asin())*180/pi-phase)
 return out
def wheel(i,v,a,b):
 ph,th,_,_,r,p=v
 bx,by,x,y,w,bz=map(F,z['body'])
 C=plus(plus([bx,by,bz],rotate_xyz([F(0),F(2*i-1)/8,F(0)],x,-y,w)),
    mul(rotate_xyz([ph.sin()*th.sin(),th.cos(),-ph.cos()*th.sin()],x,-y,w),F(z['des']['lengths'][0])))
 E=[span(a,b)*(16*i)/1000,F(2*i-1)/8+F('.014')*r.sin(),(50+5*i-5*i*span(a,b))/1000+F('.014')*(1-r.cos())]
 # Physical Q = Rx(r) Ry(p) REST, so n and CE direction use only r,p and REST.
 restored=[rotate_xyz([F(q[j],2e-12) for q in z['rest'][i]],F(0),p,F(0)) for j in range(2)]
 ex,ey=[rotate_xyz(q,r,F(0),F(0)) for q in restored];n=mul(ey,-1)
 a0,a1=map(F,z['des']['caster_offset'])
 main=C[2]+F(z['des']['wheel_ratio'])*(E[2]-C[2])
 aux=C[2]+ex[2]*a0+cross(n,ex)[2]*a1
 floor=[]
 for zc,radius,h in [(main,'0.083508','.014'),(main,'.038','.01825'),(aux,'.064166','.020'),(aux,'.005','.0305')]:
  # using 1 as an upper bound on the projected radial factor
  floor.append(low(zc-F(radius)-abs(n[2])*F(h)))
 return min(floor)
g1=read(root/'F0F1_resume05/run/nodes.json')
inj=[];ax=[];floors=[];combos=0
for ix,row in enumerate(xs):
 for side in (0,1):
  k=row['kinematics'][side]
  box0=[span(*x) for x in k['K']]
  legs=radian(side,box0)
  for j0,var in enumerate(legs):
   ax.append(low(51-abs(var)))
   tag=row['window49'][side*4+j0]
   check(tag=='unknown' or (abs(var)<49 if tag=='in' else abs(var)>49),'49')
  floors.append(wheel(side,box0,row['lo'],row['hi']))
  for info in row['links']+row['anchors']:
   if info['side']!=side:continue
   s=info['s'];u=section(row,side,s)
   if info in row['links']:
    check(ix>0 and xs[ix-1]['hi']==s==row['lo'],'junction location')
    t=section(xs[ix-1],side,s)
   else:
    check(s in (row['lo'],row['hi']) and s*8==int(s*8),'anchor location')
    t=[span(*m) for m in g1[int(s*8)]['bounds']['protected'][side]['u']]
   hull=[v.union(w) for v,w in zip(u,t)]
   check(all(v.overlaps(w) for v,w in zip(u,t)),'junction mismatch')
   _,jac=H(side,hull,F(s))
   inj.append(hi(contraction([list(map(F,q)) for q in k['preconditioner']],jac)[1]))
   combos+=1
check(combos==64 and max(inj)<1 and min(ax)>0 and min(floors)>5e-5,'second pass')
print(json.dumps(dict(hulls=combos,max_injective=max(inj),independent_margin_deg=min(ax),independent_wheel_m=min(floors),total_elapsed_s=(time.perf_counter_ns()-start)/1e9)))