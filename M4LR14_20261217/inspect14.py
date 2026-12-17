from build14 import *
from locate import move,scenes
old=loadset(l13/'J13C_fitted');new=loadset('J14C_fitted')
rows=[]
for k in keys:
 a,b=dims(k);T=np.linalg.inv(axis(*k));z=a-3.4
 def loc(p,h):return g.tx(p[k+'_'+h][0],T)
 sh=loc(new,'monobloc');cap=loc(new,'cap')
 for part in ['monobloc','cap']:
  q,r=loc(old,part),loc(new,part)
  # boolean common on nearly identical old and new STEP can drop whole bodies.
  # check analytic change including volume of transverse bore cut through new web
  from scipy.integrate import quad
  pi=np.pi
  web=pi*((4**2-3.5**2)*5.51+16-(16+14+12.25)/3)
  hole=quad(lambda y:8*np.sqrt(.815**2-y*y)*(np.sqrt(16-y*y)-np.sqrt(12.25-y*y)),0,.815)[0]
  shaft=web-hole-.30*pi*(5.50**2-5.15**2)
  lid=pi*(.7*(5.20**2-5.155**2)+.3*(5.58**2-5.155**2)-.3*(5.58**2-5.51**2))
  e=precision(r)[0]-precision(q)[0]-(shaft if part=='monobloc' else lid)
  print(k,part,e)
  assert abs(e)<1e-6
  rows.append(dict(key=k,item=part,test='volumeError',V=e))
 for act,t in [('shaft',sh),('cap',cap)]:
  for rad in [.8,.81,.825]:
   tool=g.cyl(rad,z,26,-13,0,(1,0,0))
   v=common6(t,tool)
   rows.append(dict(key=k,item=act,test='pin'+str(rad),V=v))
   assert (v>1e-6)==(rad>.82)
 for pos,h in [(2.25,.2),(4.4,.5)]:
  for offset in [.004,.006]:
   land=g.cyl(5.15,a-pos-h,h,0,offset)
   v=common6(land,cap)
   rows.append(dict(key=k,item=str(pos),test='land'+str(offset),V=v))
   assert (v>1e-7)==(offset>.005)
 for t in [-.03,0,.03]:
  v=common6(g.tx(cap,xf(np.eye(3),np.array([0,0,t]))),sh)
  rows.append(dict(key=k,item='axial',test='cap'+str(t),V=v))
  assert v<1e-6
out10('geometry.csv',rows);print('geometry',len(rows))



