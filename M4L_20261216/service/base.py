from merge12 import *
from math import sin,cos,radians
import csv,json,hashlib
src=Path('E:/Paraxis/M4K2R11_20261216')
def write(name,q):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='') as f:
  a=csv.DictWriter(f,q[0].keys());a.writeheader();a.writerows(q)
parts=get(src/'K12S_local.step')
plate=parts[15];pcb=readmotor()[3];wire=get(k4/'fixed/WireEnvelope.step')[0]
T={k:np.array(v)for k,v in json.load(open('../motors.json')).items()}
for k,v in T.items():assert abs(v-xf(np.eye(3),[0,0,-800])@ms(ref,k[0],int(k[1]),phase[int(k[1])])).max()<1e-8
c=cos(radians(20));s=sin(radians(20));R=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
def probe(d=0,l=0,ret=0):
 return g.tx(g.union(g.block(26.6,-48.2-d-ret,-5.8,9+l,2.9+d,11.6),g.block(35,-47.9-d-ret,-2,27+l,2.3+d,4)),R)
def shift(d):return xf(np.eye(3),[0,-d,0])
def tool(i,d=25,r=3):
 th=radians(30+60*i);return bolt(r,[50*cos(th),0,50*sin(th)],-44.1-d,-44.1)
def mdl(v):return fmodel(g.mesh(v))
def dist(x,X,y,Y):return gap(obj(x,X),obj(y,Y))[0]
