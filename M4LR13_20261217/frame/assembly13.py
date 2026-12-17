"""Assembly margins. All dimensions in mm, pin spacing in local x."""
import csv
from math import *
from itertools import product
def write(name,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
rows=[]
for rev,dia,width in [('R11',4.58,3.87),('R12',4.58,3.86),('R11key_R12shoe',4.58,3.87),('R13',4.59,3.87)]:
 for shift,ex,ey in product([0,.020,.030],[0,.005,.010,.015,.020],[0,.005,.010,.015,.020]):
  # Fixed in-plane angle. Common translation optimised. Each pin can
  # independently move within a radius shift about its ear-hole centre.
  h=hypot(ex,ey);e=shift+h/2
  shoe=(dia-.005-4.51)/2-e
  fork=(width-.005-3.79)/2-e
  flat=(width-.005-3.79)/2-shift-ex/2
  rows.append(dict(rev=rev,shift=shift,ex=ex,ey=ey,norm=h,e=e,shoe=shoe,fork_circle=fork,fork_straight=flat,margin=min(shoe,fork),reserve=.005,pass_reserve=int(min(shoe,fork)>.005-1e-10)))
write('pitch',rows)
ax=[]
for zerr,flat,q in product([0,.005,.010],[0,.005,.010],[0,1,2,3,4,5,6,8,10]):
 # zerr applied independently to slot start, slot width and base thickness
 # ring and key thickness tolerance separately held at +0.005 if nonnominal
 a=q/1000
 r=2.255 if zerr else 2.25
 t=.885 if zerr else .88
 H=.020 if zerr else .015
 fringe=r*tan(a)
 low_slot=.27+zerr+fringe
 low_pad=.25+zerr+H+flat
 high=.27-zerr+(.92-zerr)/cos(a)-fringe-t
 gap=high-max(low_pad,low_slot)
 ax.append(dict(tol=zerr,flatness=flat,q_mrad=q,t=t,ring=H,r=r,lowSlot=low_slot,lowPad=low_pad,high=high,gap=gap))
write('skew',ax)

# The lower trailing corner reaches the arc first. Only cases
# compatible with nominal axial slot limits and nominal base height.
stops=[]
for base,t,dy in product([.27,.29,.305],[.875,.88,.885],[-.04,0,.04]):
 if base+t>1.19+1e-9:continue
 stop=.16+dy+sqrt(.92**2-(1.17-base)**2)
 stops.append(dict(z=base,t=t,top=base+t,offset=dy,stop=stop))
write('stops',stops)
