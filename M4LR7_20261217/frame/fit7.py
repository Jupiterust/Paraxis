from math import *
import itertools,csv
# Both pin shoulder and calibrated pin bearing cross-section carry same diameter in 'linked'.
data=[]
for relation in ['linked','separate']:
 for shaft,head,ear,shoe,key,groove in itertools.product((4.49,4.51),(4.49,4.51),(4.53,4.55),(4.575,4.585),(3.99,4.00),(3.89,3.91)):
  if relation=='linked' and shaft!=head:continue
  pin=(ear-shaft)/2
  data.append(dict(relation=relation,shaft=shaft,head=head,ear=ear,shoe=shoe,key=key,groove=groove,radial=pin,shoe_margin=(shoe-head)/2-pin,key_margin=(key-groove)/2-pin))
with open('fit.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for relation in ['linked','separate']:
 a=[t for t in data if t['relation']==relation]; print(relation,len(a),*[round(min(t[k] for t in a),6) for k in ['shoe_margin','key_margin']])
# bend low edge allowance and quasi-static lateral capacity probes
for delta in (0,.03,.06,.12,.18):
 # Assume horizontal key bottom on shoe, gap zero.
 d=.16-.05-delta
 raise_y=.72-sqrt(.72**2-min(d,0)**2)
 print('tangent margin, required lift',d,raise_y)
print('max direct arc contact y at z=.97',sqrt(.72**2-(.97-.97)**2))
print('required groove center match, allowance',(0.71-.685)/2)
