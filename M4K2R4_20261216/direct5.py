from local5 import *
from scan5 import pack
from fixed.fixed4 import point
def plug(x,z,r,a=-44.6,b=-42.6):
 return bolt(r,[x,0,z],a,b)
def trial():
 tab=g.cut(plug(0,0,54),plug(0,0,46,-45,-42))
 heads=[]
 for a in range(0,360,60):
  x,z=point(50,a+30);u,w=point(53,a)
  tab=g.union(tab,plug(u,w,4.4))
  tab=g.cut(tab,plug(x,z,1.7,-45,-42))
  heads.append(g.union(plug(x,z,1.5),plug(x,z,3,-46.6,-44.6)))
 tab=g.cut(tab,plug(*point(53,340),5,-45,-42))
 T=xf(np.eye(3),[0,2.5,0])
 tab=g.tx(tab,T);heads=[g.tx(b,T) for b in heads]
 assert valid(tab)[:2]==(1,True)
 return tab,heads
if __name__=='__main__':
 tab,heads=trial();w=g.STEPControl_Writer();p=g.compound([tab,*heads])
 assert int(w.Transfer(p,g.STEPControl_AsIs))==1 and int(w.Write('direct.step'))==1
 arr=get('direct.step');assert len(arr)==7 and all(valid(v)[:2]==(1,True) for v in arr)
 assert abs(sum(map(vol,arr))-vol(p))<.01
 print('plate g',vol(arr[0])*.0027,'screws exposed g',sum(map(vol,arr[1:]))*.00785)
 a=pack(reload5());
 for n in "1234":a["M"+n+"_1"]=readmotor()[1]
 a['support']=g.compound(arr)
 for k in ['M1_1','M1_3','W1']:
  h=g.BRepAlgoAPI_Common(a[k],a['support']);assert h.IsDone()
  print('local',k,vol(h.Shape()),g.dist(a[k],a['support']))
 mods={k:fmodel(g.mesh(v))for k,v in a.items()};rows=[]
 for n,t in scenes.items():
  for s in 'LR':
   d=transforms(t,s,a);ob={k:obj(mods[k],v) for k,v in d.items() if k in mods}
   for m in range(1,5):
    v=obj(mods['support'],d['M%d_1'%m])
    for k,b in ob.items():
     if k=='M%d_1'%m:continue
     y,_=gap(v,b)
     rows.append(dict(scene=n,side=s,m=m,key=k,d=y))
    ob['f'+str(m)]=v
 save5('directfit.csv',rows);print(len(rows),min(rows,key=lambda r:r['d']),min((r for r in rows if r['key'][0] in 'ABCDH'),key=lambda r:r['d']))

