import geom as g
from geom import *
from src import *
s=(r3/'DP04.html').read_text(encoding='utf8')
m=json.loads(s.split('const mesh=')[1].split(',poses=')[0])
a=json.loads(s.split(',poses=')[1].split(',cent=')[0])
parts=list(walk(read(r3/'DP04_F0_L.step'),TopAbs_SOLID));assert len(parts)==148
H={'C':381.29542519976,'D':150}
new={};weights=[];group={}
for j,L in H.items():
 def tube(l,h,do,di=0):
  x=cyl(do/2,0,h-l,L-h,axis=(1,0,0))
  return cut(x,cyl(di/2,0,h-l+2,L-h-1,axis=(1,0,0))) if di else x
 def add(n,t,i,rho):
  k=j+'_'+n
  assert len(list(walk(t,TopAbs_SOLID)))==1 and BRepCheck_Analyzer(t).IsValid() and mass(t)>0
  group[k]=i;new[k]=t;m[k]=g.mesh(t)
  weights.append(dict(name=k,volume=mass(t),rho=rho,grams=mass(t)*rho*.001))
 add('shaft',tube(64,105 if j=='C' else 102,14,8),27,7.85)
 for l in (66,90):
  add('liner'+str(l),tube(l,l+6,18,14.04),28,7.85)
  add('eye'+str(l),tube(l,l+6,24,18),29,2.7)
 add('spacer',tube(72.2,89.8,17.8,14.1),30,2.7)
 for l in (64,96.2):add('stop'+str(l),tube(l,l+1.8,20,14),30,7.85)
 if j=='C':
  add('neck',union(tube(98,105,22,14.04),tube(105,125,18.94,14.04)),25,2.7)
  add('beam',tube(105,L-80,22,19),25,2.7)
  add('pilot',union(tube(L-100,L-80,18.94,8),tube(L-80,L-56,9.94)),26,2.7)
save('weight.csv',weights)
print(sum(r['grams'] for r in weights),flush=True)
for key,ls in a.items():
 refs={x[0]:x[1] for x in ls[-2:]};del ls[-2:]
 for k in new:
  p1=refs['O'+k[0]+'_proxy'];ls.append([k,p1,group[k]])
  if key=='C':new[k]=tx(new[k],matrix([0,0]+p1))
def step(name,items):
 sh=compound(items);w=STEPControl_Writer()
 w.Transfer(sh,STEPControl_AsIs);q=base/name;assert int(w.Write(str(q)))==1
 y=read(q);assert len(list(walk(y,TopAbs_SOLID)))==len(items) and BRepCheck_Analyzer(y).IsValid()
 print(name,len(items),mass(y)-mass(sh),flush=True);assert abs(mass(y)-mass(sh))<.05
def checks():
 allparts={**new,**dict(enumerate(parts))}
 boxes={k:box(v) for k,v in allparts.items()};pairs=[]
 for i,(k,t) in enumerate(new.items()):
  for l,u in list(allparts.items())[i+1:]:
   x,y=boxes[k],boxes[l]
   dg=max(max(x[b]-y[b+3],y[b]-x[b+3]) for b in range(3))
   if dg>3:continue
   q=BRepAlgoAPI_Common(t,u);assert q.IsDone()
   pairs.append(dict(a=k,b=l,volume=mass(q.Shape()),gap=dist(t,u)))
 save('pairs.csv',pairs)
 print(len(pairs),max(pairs,key=lambda r:r['volume']),flush=True)
 assert max(v['volume'] for v in pairs)<1e-6
checks()
step('K01.step',list(new.values()));step('K01_F0_L.step',parts+list(new.values()))
s=s.split('const mesh=')[0]+'const mesh='+json.dumps(m,separators=(',',':'))+',poses='+json.dumps(a,separators=(',',':'))+',cent='+s.split(',cent=',1)[1]
for x,y in [('M4-J2','M4-K'),('R3　 /　 DP04','K01　 /　 DP04'),('双侧上游支承与三铰连接','两路 J3 支承与上游承力杆'),('DP04 · D、P 双叉与主杆','K01 · 双路轴系'),('O 端退让','双路支承'),('DP03　/','DP04　/'),('OC、OD 为对照延伸段，距 O 各退 22 mm，未建根座。','K01 省略球面杆，双眼环待接上游。止推环仅占位，D 端待接合。'),("两段均在距 O 22 mm 处截止，根部连接待设计","K01 · 支承中心 69 / 93，Ø14/8 空心轴"),("OC 延伸 · Ø16/10','OD 延伸 · Ø14/11","OC Ø22/19 与座','C 端插头','双路空心轴','衬套','待接球面杆的耳环','隔套和止推占位"),("a04b28','308264","a04b28','308264','35628a','db972e','0d958e','943557"),('w/185,h/130','w/295,h/235')]:s=s.replace(x,y)
Path('K01.html').write_text(s,encoding='utf8')
Path('view_check.js').write_text((r3/'view_check.js').read_text().replace('DP04','K01'))
