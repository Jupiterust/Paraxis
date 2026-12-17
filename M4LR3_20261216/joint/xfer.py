"""L03 local transfer at L02M station wrenches. No new robot solve."""
from pathlib import Path
import numpy as np, csv, hashlib
root=Path(__file__).resolve().parent
L=Path('E:/Paraxis/M4LR2_20261216')
def wr(name,rows):
 with (root/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
digest={x.split('  ',1)[1]:x.split('  ',1)[0] for x in (L/'SHA256.txt').read_text().splitlines()}
src=[]
for name in ['Msol.npz','static2.py','assemble.py','form.py','Mstation.csv']:
 h=hashlib.sha256((L/name).read_bytes()).hexdigest().upper()
 assert h==digest[name]
 src.append(dict(path='M4LR2_20261216/'+name,sha=h))
assert src[0]['sha']=='D5B4C1670DF52C2CE3F12B6250A9478243B9929A10AE9F498FA0F0F0E483E33B'
wr('source',src)
z=np.load(L/'Msol.npz',allow_pickle=False)
e0=z['ear'].reshape(16,2,2,3,832)
w0=z['wall'].reshape(16,2,2,2,832)
stations=[(k+str(j),b)for k in 'LR'for j in range(1,5)for b in [110,170]]
ids=[i for i,(k,b)in enumerate(stations) if k[1]=='3' or k[1]=='2' and b==170]
assert ids==[3,4,5,11,12,13]
S=np.array([-1.,1.])
def norm(x):return np.linalg.norm(x,axis=-2)
def wrench(E,t):
 N,Y,T=E.transpose(3,0,1,2,4)
 sm=lambda q:q.sum((1,2))
 a=5.5*S[None,:,None,None]
 b=np.asarray(t).reshape(1,1,2,1)
 return np.stack((sm(N),sm(Y),sm(T),-sm(b*Y),sm(b*N-a*T),sm(a*Y)),axis=1)
base=wrench(e0,S*14.65)
print('L3 110 752',base[4,:,752])
rows=[];work=[];masses=[];sens=[];interface=[]
def calc(tag,h=(1.5,1.5),th=2.2,bore=2,drop=None,offset=0,gaps=(0,0),alt=False):
 E=e0[:,:,:,:2].copy()
 T=e0[:,:,:,2]
 H=np.array(h)-gaps;B=S*(13-H/2-gaps)
 t=13.15+th/2+offset
 U=E.sum(axis=2)
 V=14.65*(E[:,:,1]-E[:,:,0])
 W=np.stack(((B[1]*U-V)/(B[1]-B[0]),(V-B[0]*U)/(B[1]-B[0])),axis=2)
 if drop is not None:
  i,s=drop
  remove=W[:,i,s].copy()
  W[:,i,s]=0
  W[:,1-i,s]+=remove
  W[:,i,1-s,1]+=remove[:,1]
  W[:,1-i,1-s,1]-=remove[:,1]
  assert not np.any(W[:,i,s])
 if tag=='baseline':assert np.max(abs(W-w0))<1e-7
 U=W.sum(axis=2);V=B[0]*W[:,:,0]+B[1]*W[:,:,1]
 E=np.stack(((U-V/t)/2,(U+V/t)/2),axis=2)
 for F,X in [(E,S*t),(W,B)]:
  delta=np.max(abs(wrench(np.concatenate((F,T[:,:,:,None]),axis=3),X)-base))
  assert delta<1e-7
 check=np.max(abs(np.stack((E[:,:,0]+E[:,:,1]-U,t*(E[:,:,1]-E[:,:,0])-V))))
 assert check<1e-7
 L1=(t-abs(B))[None,None,:,None]
 h1=H[None,None,:,None]
 D=4.5
 Ze=np.pi*(D**4-bore**4)/(32*D)
 A=np.pi*(D**2-bore**2)/4
 edgeY=np.array([8.89 if k in ('L4','R3') else 9.78 for k,b in stations])[:,None,None,None]
 Ry=E[:,:,:,1];Rn=E[:,:,:,0];a=np.array([5.5,16.5])[None,:,None,None]
 G=abs(Rn.sum(axis=1))/(12*th)+abs((a*Ry).sum(axis=1))/(24*th)+abs((a*T).sum(axis=1))/(2*th*th)
 # bending at n61, idealized rectangular section, including offset if any via extra couple
 if offset:G+=abs(offset*Rn.sum(axis=1))/(2*th*th)
 slope=W[:,:,:,0]
 vals=dict(wall_N=norm(W),wall_P=norm(W)/(6*h1),wall_edge=abs(slope)/(4.98*h1),wall_y=abs(W[:,:,:,1])/(2*h1*edgeY),
  tube_P=norm(W)/(D*h1),pin_B=norm(E)*L1/Ze,pin_S=np.maximum(norm(E),norm(E-W))/A,ear_P=norm(E)/(D*th),
  ear_edge_y=abs(Ry)/(2*th*3.73),ear_edge_n=abs(Rn)/(2*th*2.93),root=G[:,None],pin_T=abs(T.sum(axis=2))[:,:,None])
 if alt and h==(1.5,1.5) and not offset and drop is None:
  for thick in (.5,.7):
   pf=W*thick/h1
   resultant=pf.sum(axis=1)
   Mt=5.5*(pf[:,1,:,1]-pf[:,0,:,1])
   # same-side two pins x n +/-5.5, no free equilibrium for an unanchored doubler
   # uniform elastic shear foundation. Integrate rectangular patch minus two bores.
   area=19.8*12-2*np.pi*3.01**2
   pol=19.8*12*(19.8**2+12**2)/12-2*np.pi*3.01**2*(3.01**2/2+5.5**2)
   stress=np.hypot(abs(resultant[:,:,0])/area+abs(Mt)*6/pol,abs(resultant[:,:,1])/area+abs(Mt)*9.9/pol)
   for i in ids:
    for side in range(2):
     for metric,tens in dict(n=abs(resultant[:,side,0]),y=abs(resultant[:,side,1]),N=norm(resultant[:,:, :])[:,side],Mt=abs(Mt[:,side]),peak_MPa=stress[:,side],single_N=norm(pf)[:,:,side].max(axis=1)).items():
      k=tens[i].argmax()
      interface.append(dict(variant=tag,plate=thick,station=stations[i][0],angle=stations[i][1],side=S[side],metric=metric,value=tens[i,k],id=k))
 if alt:
  # actual stepped seat. Slim section n=62.5, thicker heel at 61.
  for label,section,thick in [('neck',62.5,th),('heel',61,3)]:
   arm=np.array([66.5-section,77.5-section])[None,:,None,None]
   dz=S[None,None,:,None]*(t-13.15-thick/2)
   bend=(dz*Rn-arm*T).sum(axis=1)
   gp=abs(Rn.sum(axis=1))/(12*thick)+abs((arm*Ry).sum(axis=1))/(24*thick)+abs(bend)/(2*thick**2)
   vals[label]=gp[:,None]
  del vals['root']
  vals['ear_edge_n']=abs(Rn)/(2*th*np.array([1.73,2.93])[None,:,None,None])
 if tag in ['baseline','full','new']: 
  for j,(station,deg) in enumerate(stations):
   if tag in ['full','new'] and j not in ids:continue
   work.append(dict(tag=tag,motor=station,deg=deg,critical=int(j in ids),**{k:v[j].max()for k,v in vals.items()}))
 for k,v in vals.items():
  subset=range(16) if tag=='baseline' else ids
  n,p,s,c=np.unravel_index(v[list(subset)].argmax(),v[list(subset)].shape)
  i=subset[n];station,angle=stations[i]
  rows.append(dict(tag=tag,metric=k,peak=v[i,p,s,c],motor=station,deg=angle,case_id=c,pin=p if k not in ('root','neck','heel') else '',side=S[s] if k!='pin_T' else ''))
 if alt:
  sens.append(dict(tag=tag,**{k:v[ids].max()for k,v in vals.items()}))
  return
 print(tag,' '.join(k+'='+str(round(v[ids].max(),2)) for k,v in vals.items() if k in ['wall_P','pin_B','pin_S','ear_P','root']))
calc('baseline',(1,1),3,3)
calc('plate_only',th=3,bore=3)
calc('bore_only',(1,1),3,2)
calc('plate_bore',th=3)
calc('full')
calc('minus_unseated',(1,1.5))
calc('plus_unseated',(1.5,1))
calc('neither_plate',(1,1))
calc('outer_04',offset=.4)
calc('outer_08',offset=.8)
for i in range(2):
 for s in range(2):
  calc('missing_%s_%s'%(i,s),drop=(i,s))
for h in (2.2,2.4,2.6,3.0):
 for bore in (2,2.5,3):
  if not(h in (2.2,3) and bore==2):calc(f't{h}_d{bore}',th=h,bore=bore)
  q=3-h
  al=12*.0027*q*(12*24.7-2*np.pi*2.27**2)
  steel=12*.00785*np.pi/4*((4.5**2-bore**2)*(35.7-2*q)-(4.5**2-9)*35.7)
  plate=12*.0027*.5*(19.8*12-2*np.pi*3.01**2)
  masses.append(dict(t=h,bore=bore,plate=plate,pins_delta=steel,ear_removed=al,delta=plate+steel-al))
for r in masses:
 r['revised_ear_removed']=12*.0027*(3-r['t'])*(12*20.2-2*np.pi*2.27**2)
 r['revised_delta']=r['plate']+r['pins_delta']-r['revised_ear_removed']
calc('new',gaps=(.1,.1),alt=True)
for i in range(2):
 for s in range(2):calc('open%d%d'%(i,s),gaps=(.1,.1),drop=(i,s),alt=True)
for drift in [-.04,0,.04]:
 gaps=(.1+drift,.1-drift)
 for h in [(1.5,1.5),(1,1.5),(1.5,1),(.8,1.5),(1.5,.8),(.8,.8),(1,1)]:
  for off in [0,.4,.8]:
   calc('h%g_%g_dr%g_off%g'%(*h,drift,off),h=h,offset=off,gaps=gaps,alt=True)
print('area and polar',19.8*12-2*np.pi*3.01**2,19.8*12*(19.8**2+12**2)/12-2*np.pi*3.01**2*(3.01**2/2+5.5**2))
wr('sensitivity',sens)
wr('interface',interface)
for h in (.5,.7):
 for k in ('n','y','N','Mt','single_N','peak_MPa'):
  print(max((v for v in interface if v['plate']==h and v['metric']==k),key=lambda r:r['value']))
wr('mass',masses);wr('station',work);wr('peaks',rows)
print(masses[0])

