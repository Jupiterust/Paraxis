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
cand={'axial25':probe(25),'radial45':probe(0,45,1),'plate25':g.tx(plate,shift(25))}
cand.update({'tool'+str(i):tool(i)for i in range(6)})
target={'wire':wire,'pcb':pcb,'plate':plate,'heads':g.compound(parts[16:]),'rear':parts[14],'ties':g.compound(parts[2:14]),'shell':parts[1],'front':parts[0]}
m={k:mdl(v)for k,v in cand.items()};w={k:mdl(v)for k,v in target.items()}
def val(j,t):
 y,T1=t[1,3],t[1,1];a=g.box(j);return sorted([y+T1*a[1],y+T1*a[4]])
def dist(x,X,y,Y):return gap(obj(x,X),obj(y,Y))[0]
print('ready',flush=True)
rows=[];hits=[];summary=[];nominal=[]
for name,v in T.items():
 side=1 if v[1,1]>0 else -1
 opp=min((abs(a[1,3]-v[1,3]),k)for k,a in T.items()if (v[1,3]-a[1,3])*side>0 and a[1,1]*side<0)if name not in ['L4','R3']else None
 print(name,opp,flush=True)
 if opp is None:continue
 d,other=opp;y=T[other]
 for a in ['wire','pcb','plate','heads']:
  for b in ['wire','pcb','plate','heads']:
   nominal.append(dict(motor=name,neighbor=other,a=a,b=b,mesh=dist(w[a],v,w[b],y)))
 for a,A in cand.items():
  near=[]
  for b,B in target.items():
   l1,h1=val(A,v);l2,h2=val(B,y);margin=max(l2-h1,l1-h2)
   gap1=dist(m[a],v,w[b],y)
   pair=dict(motor=name,neighbor=other,probe=a,object=b,axialGap=margin,mesh=gap1)
   rows.append(pair);near.append(pair)
   if gap1<=1e-6:
    hits.append(pair)
  summary.append(min(near,key=lambda h:h['mesh']))
  if a.startswith('tool'):continue
  print(a,summary[-1],flush=True)
write('pairs',rows);write('nearest',summary);write('nominal',nominal)
print('hits',len(hits),flush=True)
