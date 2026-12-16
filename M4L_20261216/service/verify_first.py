from base import *
from math import hypot
def rad(v):
 a=np.array(g.mesh(v)).reshape(-1,3)
 return min(np.hypot(a[:,0],a[:,2])),max(np.hypot(a[:,0],a[:,2]))
for k,x in [('plate',plate),('pcb',pcb),('wire',wire)]:
 print(k,rad(x))
print('pcb_plate',g.dist(plate,pcb))
print('wire error',vol(probe())+vol(wire)-2*common6(probe(),wire))
for j in range(6):
 q=g.box(parts[16+j]);q1=g.box(tool(j));assert max(abs(q[k]-q1[k])for k in [0,2,3,5])<1e-5
for k in ['motors.json','baseL.py','loc.py']:
 print(k,h6(Path('..')/k))
for k in [src/'K12S_local.step',k4/'fixed/WireEnvelope.step']:
 print(k,h6(k))
print('pass')
