from buildC import *
from locate import move,scenes
parts={i:q for i,(q,r) in loadset(twelve/'L12S_E0').items()}
parts.update({i:q for i,(q,r) in loadset('J13C_fitted').items()})
parts.update({i:q for i,(q,r) in loadset('frame/retain').items()})
boxes={k:np.array(g.box(q)).reshape(2,3)for k,q in parts.items()}
rr=[];tests=[];detail=[];pair=[]
for key in keys:
 T=axis(*key);a,b=dims(key);z=a-3.4
 for scene,t in scenes.items():
  A=move(t,*key)@np.linalg.inv(T)
  for h in ['monobloc','cap']:
   m=parts[key[0]+'M1_1'];q=g.tx(parts[key+'_'+h],A)
   rr.append(dict(key=key,h=h,scene=scene,gap=g.dist(q,m),V=common6(q,m)))
 out10('checkHost.csv',rr)
 def shift(i,x=0,y=0,s=0):return g.tx(parts[key+'_'+i],xf(np.eye(3),T[:3,:3]@np.array([x,y,s])))
 def test(tag,local,exclude=('tab',)):
  solid=g.tx(local,T)
  box=np.array(g.box(solid)).reshape(2,3);dist=[]
  for i,B in boxes.items():
   if i in [key+'_'+v for v in exclude]:continue
   if max(max(box[0]-B[1],default=-1),max(B[0]-box[1]))>1:continue
   V=common6(solid,parts[i]);ds=g.dist(solid,parts[i])
   detail.append(dict(station=key,tag=tag,against=i,V=V,gap=ds));dist.append((ds,i,V))
  tests.append(dict(station=key,tag=tag,count=len(dist),worst=max([v for r,k,v in dist]+[0]),near=min(dist)[1]if dist else '',gap=min(dist)[0]if dist else ''))
 test('withdraw_shank',g.cyl(.80,z,36.15,-26.9,0,(1,0,0)),['pull','tab'])
 test('withdraw_head',g.cyl(1.24,z,19.65,-27.45,0,(1,0,0)),['pull','tab'])
 test('straight_strip',g.block(8.07,-6,z-.2,.36,9,.4))
 for side in [-1,1]:
  for R in [.5,1.,1.5]:
   test('plier'+str((side,R)),g.cyl(R,z,8,8.25,side*1.42,(0,side,0)))
  test('blade'+str(side),g.block(8.09,1.45 if side>0 else -9.45,z-.40,.32,8,.80))
 # internal socket r8.20 with y flats +-6.7 ends before cap lip. external sweep
 for r in (9.5,11):
  test('driver'+str(r),g.ring(r,6.7,a-22,20.3),['cap','pull','tab'])
 test('cap_slide',g.ring(10,5.20,a-16,16),['monobloc','cap','pull','tab'])
 for u in [.175,.177]:
  v=common6(shift('tab',.076-u),shift('cap'))
  pair.append(dict(key=key,u=u,V=v,pin=common6(shift('tab',.076-u),shift('pull',-u))))
 out10('stopC.csv',pair);out10('accessC.csv',tests);out10('pathsC.csv',detail)
 print(key,pair[-2:],[(v['tag'],v['near'])for v in tests[-14:]if v['worst']>1e-6],flush=True)
print(len(rr),min(rr,key=lambda t:t['gap']))

