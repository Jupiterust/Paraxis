from math import *
import csv
def angle(r,s,q):return acos((r*r+s*s-q*q)/(2*s*r))
def length(r,s,q):
 return 2*r*(pi-2*angle(r,s,q))+4*q*(pi-angle(q,s,r))
g=degrees(angle(1.75,.8,1.32)-angle(1.75,.8,1.30))
print('angle',g)
assert all(degrees(angle(x,.8,1.32)-angle(x,.8,1.30))>=g-1e-9 for x in (1.75+i*.00001 for i in range(35001)))
a=g+0.8102664540990346+.656750199427247
print('play',a,2*a,'loss',a*500/360*19.451753,2*a*500/360*19.451753)
for r,q in [(1.70,1.30),(1.30,.9822)]:print('perimeter',length(r,.8,q)/(2*pi*r))
print('outer wall',.8+1.30-(.8+.9822))
for m in [50,100,500]:
 print('pressure',m,m/(.8*(2.1**2-1.75**2)),m/(.8*(2.1**2-1.75**2))*2)


