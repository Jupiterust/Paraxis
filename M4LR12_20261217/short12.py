from geom11 import *
prev=Path('E:/Paraxis/M4LR11_20261217')
keys=['LC','LD','RC','RD']
def dims(k):return (65.42,81.95) if k[0]=='L'else(65.95,81.42)
def newparts(k,base):
 T=axis(*k);a,b=dims(k);z=a-3.40
 shaft=g.cut(g.tx(base,np.linalg.inv(T)),g.block(-25,-25,50,50,50,33))
 assert abs(np.min(np.array(g.mesh(shaft)).reshape(-1,3)[:,2])-83)<1e-3
 neck=g.union(g.ring(7,3.7,b,83-b),g.ring(6,3.7,a,b-a+.2))
 neck=g.union(neck,g.ring(5.50,3.7,a-5.35,5.50))
 def cross(r,x,L):return g.cyl(r,z,L,x,0,(1,0,0))
 neck=simple(g.cut(g.cut(neck,cross(.815,-12,24)),g.cyl(4,52,32)))
 shaft=simple(g.union(shaft,neck))
 sl=simple(g.union(g.ring(7,6.01,a,b-a),g.ring(10,6.01,b-1.37,1.37)))
 cap=g.union(g.ring(7.6,5.51,a-5,5),g.ring(10,5.51,a-1.2,1.2))
 cap=g.cut(cap,cross(.82,-12,24))
 # two parallel wrench flats at +/-6.6, normal to cotter axis y, leave x hole intact
 for y in [6.6,-12.6]:cap=g.cut(cap,g.block(-12,y,a-5.1,24,6,3.5))
 cap=simple(cap)
 def headed(end):return g.union(cross(.80,-7.9,end+7.9),cross(1.24,-8.45,.65))
 riv=simple(g.union(headed(7.90),cross(1.24,7.80,.65)))
 # replaceable formed locking strip. stem .36 x .40, through dia .65.
 pin=simple(g.cut(headed(9.25),g.cyl(.325,z,4,8.25,-2,(0,1,0))))
 tab=g.block(8.07,-1.15,z-.20,.36,2.3,.40)
 for y in [-1.35,.99]:tab=g.union(tab,g.block(8.07,y,z-.20,1.42,.36,.4))
 tab=simple(tab)
 return {k+'_'+h:g.tx(q,T)for h,q in dict(monobloc=shaft,sleeve=sl,cap=cap,pull=pin,tab=tab,peen=riv).items()}
def export(tag,items):
 save(tag,list(items.values()));out=[];sol={}
 for (k,q),v in zip(items.items(),get(tag+'.step'),strict=True):
  V,*cen=precision(v);diff=V-precision(q)[0]
  assert valid(v)[:2]==(1,True) and abs(diff)<(1e-4 if k in ['LAC2','RAC2']else 1e-6),(k,diff)
  sol[k]=v;out.append(dict(id=k,V=V,x=cen[0],y=cen[1],z=cen[2],delta=diff,g_steel_if_J3=V*.00785 if k[0:2]in keys and k.split('_')[-1]in ['monobloc','cap','sleeve','pull','tab','peen'] else ''))
 out10(tag+'.csv',out);print('valid',tag,len(out),max(abs(t['delta'])for t in out),flush=True)
 return sol
def pairs(tag,f,idx):
 box={k:np.array(g.box(q)).reshape(2,3)for k,q in f.items()};r=[]
 for i,j in combinations(f,2):
  if i not in idx and j not in idx:continue
  a,b=box[i],box[j]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-5:continue
  r.append(dict(i=i,j=j,V=common6(f[i],f[j])))
 out10(tag+'.csv',r);print(tag,len(r),[v for v in r if v['V']>1e-6][:12],flush=True)
 assert max(t['V']for t in r)<1e-6
def oldparts():
 old=loadset(d/'L10R_E0')
 return {i:q for i,(q,x)in old.items()}
if __name__=='__main__':
 old=oldparts();new={}
 for k in keys:new.update(newparts(k,old[k+'_monobloc']))
 for x in readcsv(prev/'nutRemoved.csv'):old.pop(x['id'])
 main=export('J12S',{i:q for i,q in new.items()if not i.endswith('_peen')})
 alt=export('J12T',{i:q for i,q in new.items()if i.endswith('_peen')})
 assert not main.keys() & old.keys()
 pairs('shortRivetPairs',{**old,**{k:q for k,q in main.items()if not k.endswith(('_pull','_tab'))},**alt},alt)
 eye={k:v for k,v in old.items()if k.endswith(('_b2','_b3'))or k[1:]in ['AC2','AC3','AD2','AD3']}
 assert len(eye)==16
 export('J12S_fitted',{**main,**eye})
 frame={i:q for i,(q,x)in loadset('frame/retain').items()}
 assert len(frame)==64 and frame.keys()<=old.keys()
 allp=export('L12S_E0',{**old,**frame,**main})
 pairs('short_pairs',allp,main.keys()|frame.keys())

