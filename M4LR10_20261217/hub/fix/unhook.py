from key import *
halves=get('J10K.step')[:2]
out=[]
for j in [0,1]:
 mid=h+.46+.45*j
 sign=1-2*j
 def test(q,stage,ang,T):
  s=g.tx(q,T)
  for i,v in enumerate(halves):
   g0=g.dist(s,v);volume=common6(s,v)if g0<1e-6 else 0.
   out.append(dict(j=j,stage=stage,a=ang,i=i,gap=g0,V=volume))
 def tilt(t,z=0):
  B=Rotation.from_euler('y',-t*1.30,degrees=True).as_matrix()@Rotation.from_euler('z',z,degrees=True).as_matrix()
  return xf(B,[0,0,mid+t*sign*.225]-B@np.array([0.,0.,mid]))
 for x in np.linspace(.0,.24,13):test(keyed(j,9.6+x,.96*x),'expand',x,np.eye(4))
 for x in np.linspace(.2304,.0,8):test(keyed(j,9.84,x),'center',x,np.eye(4))
 part=keyed(j,9.84)
 for t in np.linspace(0,1,9):test(part,'tilt',t*1.3,tilt(t))
 for a in [1,2,5,10,15,30,45,60,75,90,105,120,135,150,165,180]:test(part,'spin',a,tilt(1,a))
 out10('unhook.csv',out)
for m in ['expand','center','tilt','spin']:
 s=[r for r in out if r['stage']==m]
 print(m,len(s),min(s,key=lambda r:r['gap']),max(s,key=lambda r:r['V']))

