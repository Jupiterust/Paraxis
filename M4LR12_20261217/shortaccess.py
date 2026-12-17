from j12 import *
parts={k:q for k,(q,x) in loadset(d/'L10R_E0').items()}
for x in readcsv(prev/'nutRemoved.csv'):parts.pop(x['id'])
trial={k:q for k,(q,x) in loadset('J12S').items()}
parts.update(trial)
boxes={k:np.array(g.box(q)).reshape(2,3)for k,q in parts.items()}
tests=[];detail=[];pair=[]
for key in keys:
 T=axis(*key);a,b=dims(key);z=a-3.4
 def shift(i,x=0,y=0,s=0):return g.tx(parts[key+'_'+i],xf(np.eye(3),T[:3,:3]@np.array([x,y,s])))
 def test(tag,solid,exclude):
  box=np.array(g.box(solid)).reshape(2,3);dist=[]
  for i,B in boxes.items():
   if i in [key+'_'+v for v in exclude]:continue
   if max(max(box[0]-B[1]),max(B[0]-box[1]))>1:continue
   V=common6(solid,parts[i]);ds=g.dist(solid,parts[i])
   detail.append(dict(station=key,tag=tag,against=i,V=V,gap=ds));dist.append((ds,i,V))
  tests.append(dict(station=key,tag=tag,count=len(dist),worst=max([v for r,k,v in dist]+[0]),near=min(dist)[1]if dist else '',gap=min(dist)[0]if dist else ''))
 def local(tag,obj,exclude=('tab',)):test(tag,g.tx(obj,T),exclude)
 # complete swept envelope for removal of main pin via its head (x negative)
 local('withdraw_shank',g.cyl(.80,z,36.15,-26.9,0,(1,0,0)),['pull','tab'])
 local('withdraw_head',g.cyl(1.24,z,19.65,-27.45,0,(1,0,0)),['pull','tab'])
 # straight strip insertion and side access
 local('straight_strip',g.block(8.07,-6,z-.2,.36,9,.4))
 for side in [-1,1]:
  for R in [.50,1.,1.5]:
   local('plier'+str((side,R)),g.cyl(R,z,8,8.25,side*1.42,(0,side,0)))
 # closed cap axial removal sweep, thread clearance envelope at minimum radius. 
 local('cap_slide',g.ring(10,5.51,a-16,16),['cap','pull','tab'])
 for style,offsets in [('axial',[.034,.036,.1]),('pin_shoulder',[-.45,-.50,-.65,-.80,.19,.23]),('tab',[.1,.45,1.,4.])]:
  for u in offsets:
   if style=='axial':v=common6(shift('cap',s=-u),shift('pull',s=-.015))
   if style=='pin_shoulder':v=common6(shift('pull',x=u),shift('cap'))+common6(shift('tab',x=u),shift('cap'))
   if style=='tab':v=common6(shift('tab',y=u),shift('pull'))
   pair.append(dict(station=key,challenge=style,u=u,V=v))
out10('movesS.csv',pair);out10('accessS.csv',tests);out10('pathsS.csv',detail)
print('cases',len(pair),len(detail),len(tests))
print([x for x in tests if x['worst']>1e-6][:10]);print(pair[:11])

