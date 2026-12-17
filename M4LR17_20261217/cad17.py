from build17 import *
from math import sin,cos,radians
def move(q,deg=0,z=0):
 h=radians(deg)
 return g.tx(q,np.array([[cos(h),-sin(h),0,0],[sin(h),cos(h),0,0],[0,0,1,z],[0,0,0,1.]]))
def check(f,tag):
 out=[]
 def compare(i,j,x,y,case,value):
  V=common6(x,y);d=g.dist(x,y)
  out.append(dict(tag=tag,key=k,i=i,j=j,case=case,value=value,V=V,d=d))
 for k in keys:
  a,b=dims(k);T=np.linalg.inv(axis(*k))
  def l(i):return g.tx(f[k+'_'+i][0],T)
  if tag=='S':
   for angle in ([0,.02,1,1.5,1.7,1.8,1.9,2,2.2,-1.5,-2]if k=='LC'else [1.5,2]):
    cap=move(l('cap'),angle,-angle/720)
    for part in ['pull','tab']:compare('cap',part,cap,l(part),'rotate',angle)
   continue
  # slide washer outward once clip has been removed; map rigid rotation budget
  for z in [0,.08,.14,.50,1.,2.]:
   adj=move(l('washer'),0,-z)
   for name in ['monobloc','cap']:compare('washer',name,adj,l(name),'assembly',z)
   if z<.15:compare('washer','clip',adj,l('clip'),'catch',z)
  if k=='LC':
   for deg in [.25,.33,.35,-.25,-.35,.42]:
    adj=move(l('washer'),deg)
    for name in ['monobloc','cap']:compare('washer',name,adj,l(name),'rotation',deg)
   for deg in [0,30,45,90]:
    compare('clip','monobloc',move(l('clip'),deg,-1),l('monobloc'),'rigidEntry',deg)
  for deg in [0,90]:compare('clip','monobloc',move(l('clip'),deg),l('monobloc'),'groove',deg)
 return out
out=[];mass=[]
old=source('J16T_fitted')
for tag in 'SWB':
 f=loadset('J17'+tag+'_fitted')
 out+=check(f,tag)
 for k in keys:
  ids=[i for i in set(old)|set(f)if i[:2]==k]
  for i in sorted(ids):
   v=precision(f[i][0])[0]if i in f else 0
   refv=precision(old[i])[0]if i in old else 0
   mass.append(dict(tag=tag,id=i,V=v,V0=refv,dm=(v-refv)*.00785))
 print(tag,len(out),flush=True)
out10('cadCheck.csv',out);out10('mass.csv',mass)
budget=[]
for tag in 'SWB':
 dm=sum(r['dm']for r in mass if r['tag']==tag)
 for t in readcsv(src/'budget.csv')[4:6]:
  budget.append(dict(tag=t['tag'].replace('16T','17'+tag),vsT=dm,net=float(t['net'])+dm,**{'m'+str(k):float(t['m'+str(k)])-dm for k in [210,220,230]}))
out10('budget.csv',budget)
