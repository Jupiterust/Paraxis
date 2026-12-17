"""Prescribed angular error, axial force control. No contact in tension."""
import numpy as np
import csv
from itertools import product
def table(name,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys())
  w.writeheader()
  w.writerows(rows)
T=float(next(x for x in csv.DictReader(open('wing.csv')) if x['tag']=='RN')['T'])
def solve(xlo,xhi,y,h,gx,gy):
 # p=max(0,c+gx*x+gy*y). Integrate linear pressure exactly along x.
 c=T/(h*(xhi-xlo).sum()) - gx*xlo.mean()-gy*y.mean()
 for it in range(20):
  u,v=xlo,xhi
  if gx>0: u=np.clip(-(c+gy*y)/gx,u,v)
  if gx<0: v=np.clip(-(c+gy*y)/gx,u,v)
  mid=(u+v)/2
  p=c+gx*mid+gy*y
  a=np.where(p>0,(v-u)*h,0.)
  f=np.maximum(0,p)*a
  err=f.sum()-T
  if abs(err)<1e-10: break
  c-=err/a.sum()
 assert abs(err)<1e-10
 return dict(available=h*(xhi-xlo).sum(),active=a.sum(),frac=a.sum()/((xhi-xlo).sum()*h),mean=T/a.sum(),peak=max(p+abs(gx)*(v-u)/2),cx=(f*mid+gx*a*(v-u)**2/12).sum()/T,cy=(f*y).sum()/T,residual=err)
def trial(style,mode,dx,dy,gradient,n):
 w,outer=(1.9375,2.575) if style=='R11' else (1.9325,2.675)
 radial=w-1.885 if dx=='free' else float(dx)
 d=w+radial
 R=2.245
 b,top=(1.2,.6) if mode=='center' else (.6,np.sqrt(R*R-d*d))
 h=b/n
 y=top-b+(np.arange(n)+.5)*h
 inner=np.sqrt(w*w-np.minimum(y+dy,0)**2)+radial
 wall=np.sqrt(R*R-y*y)
 pad1=np.sqrt(2.375**2-y*y)+.0475
 pad2=np.sqrt(outer**2-y*y)+.0475
 assert min(pad1-inner)>0 and max(pad2)<3.15
 gx,gy=gradient
 A=solve(inner,wall,y,h,gx,gy)
 B=solve(pad1,pad2,y,h,-gx,-gy)
 return dict(style=style,mode=mode,registration=dx,dx_mm=radial,dy_mm=dy,gradX=gx,gradY=gy,n=n,T=T,**{'shoulder_'+k:v for k,v in A.items()},**{'back_'+k:v for k,v in B.items()},Mx=T*(B['cy']-A['cy']),My=T*(A['cx']-B['cx']))
rows=[]; convergence=[]
for case in product(['R11','R12'],['center','end'],['free','.010'],[0,.16],[(0,0)]+[(a,0) for a in (-5000,-1000,1000,5000)]+[(0,a) for a in (-5000,-1000,1000,5000)]):
 data=trial(*case,8192)
 small=trial(*case,2048)
 rows.append(data)
 convergence.append(dict(case=len(rows),**{k:abs(data[k]-small[k]) for k in ['shoulder_peak','back_peak','shoulder_active','back_active','Mx','My']}))
table('tilt',rows);table('convergence',convergence)
print('maximum absolute differences', {k:max(c[k] for c in convergence) for k in convergence[0] if k!='case'})
for r in rows:
 if r['dy_mm']==0 and r['gradX']==0 and r['gradY'] in (0,5000) and (r['registration']=='free' or r['style']=='R12'):
  print(' '.join(str(v) if type(v)==str else f'{v:.5f}' for k,v in r.items() if k in ['style','mode','registration','gradY','shoulder_frac','shoulder_peak','back_frac','back_peak','Mx','My']))
# Two-pin spacing in the measured line direction, common lateral translation allowed.
seats=[]
for style,half in [('R11',3.865/2),('R12',3.855/2)]:
 for earShift,pitchError in product([0,.01,.02,.03],[0,.005,.01,.02,.03,.04,.05]):
  # Two pins run to opposite edges of their holes. Pattern discrepancy adds to that spread.
  offset=earShift+pitchError/2
  for part,clearance in [('fork',half-3.79/2),('washer',(4.575-4.51)/2)]:
   seats.append(dict(style=style,part=part,shiftPerPin=earShift,pitchError=pitchError,offsetAfterCentering=offset,margin=clearance-offset,matched_0p010=int(offset<=.010+1e-9)))
table('pitch',seats)
