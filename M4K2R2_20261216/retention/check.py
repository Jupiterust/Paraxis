from pathlib import Path
import math,hashlib,json,csv
from math import sqrt,pi,hypot
from itertools import product
import numpy as np
p=Path(__file__).resolve().parent
root=Path('E:/Paraxis')
q='M4K2_20261216'
k='M4K_20261216'
sources={}
def read(f,h):
 b=f.read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==h
 sources[f.relative_to(root).as_posix()]=h
 return b
def idx(n,h):
 d={z:y for y,z in [x.split('  ',1) for x in read(root/n/'SHA256.txt',h).decode('utf-8-sig').splitlines()]}
 def f(m):
  b=read(root/n/m,d[m])
  if m.endswith('.csv'):return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
 return f
a=idx(q,'CC7AF9A2F3CFDF45E8106922A446D1E6D81CDDC50E9A1B78B1FF38DA9A35B27D')
b=idx(k,'D675092981E91390E5D8D3D905574D6F28931099C83A2BC9A8A564D1F64BEB28')
for f in ['final.py','hub/hubmodel.py','final_check.py','return_dp.py','dogs/calc.py','dogs/REPORT.md','hub/REPORT.md']:a(f)
final=a('final.csv');fp=a('final_seat.csv');dp=a('return_dp.csv')
aff=b('shaft/affine.csv')
assert len(final)==176 and len(dp)==10560
(p/'sources.json').write_text(json.dumps(sources,indent=2))
def save(n,r):
 with (p/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,r[0]);w.writeheader();w.writerows(r)
def oc():
 out=[]
 for i,row in enumerate(final):
  r=aff[2*(i//2)];assert r['arm']=='C'
  A=abs(float(r['axial']));H,V,M=map(float,[r['L'],r['tangent'],r['M_O_j']]);N=float(row['Cn'])
  f=np.array([V,N]);v=np.array([H*V,M])
  for k in (20000,100000):
   hi=(v-108*f)/28;lo=f-hi
   assert max(abs(hi*136+lo*108-v))<1e-7
   D=np.linalg.norm(hi-lo);F=np.linalg.norm(f)
   tilt=(.04+D/k)/28
   y=fp[2*i+int(k==100000)]
   for key,gap in [('hole',.09-11*tilt),('head',.01-F/2/k-2.5*tilt),('shoulder',.04-11*tilt)]:assert abs(gap-float(y[key]))<1e-8
   for mode in ('K02E','widen','adjust','adjust_fit'):
    fit=mode.endswith('fit');adjust=mode.startswith('adjust')
    Dp=3.28 if mode!='K02E' else 3.20
    head=2.4 if adjust else 2.5;off=.095 if adjust else .03
    shoulder=.3 if adjust else .15
    gap=.025 if fit else .020
    c=(3.025-2.997)*.5 if fit else .010
    hmin=(Dp-(.01 if fit else 0)-3)*.5
    hmax=(Dp+(.01 if fit else 0)-(2.997 if fit else 3))*.5
    err=.01 if fit else 0
    tilt=(2*gap+D/k)/28
    # symmetric ideal bands and equal stiffness; at center offset <= gap+F/(2k)
    dc=gap+F/(2*k)
    pin_axis=c/9.30
    # Pin centerline anywhere in two diametral bore clearances, tube OD at most 11.01 for this scenario
    B=11+err
    radial=hmin-(hypot(B*tilt,dc)+c*B/9.3+err)
    travel=hmax+c*B/9.3+err
    face=shoulder-err-travel-B*tilt
    under=off-err-dc-(head+err)*(tilt+pin_axis)
    bend=A*3*32/pi/(2.997 if fit else 3)**3
    # azimuth about axis remains unconstrained
    out.append(dict(id=i,k=k,mode=mode,A=A,band=max(np.linalg.norm(hi),np.linalg.norm(lo)),pin_bend_MPa=bend,angle_mrad=tilt*1000,offset=dc,
      centered=radial,travel=travel,shoulder=face,head_centered=under,head_drift20=under-.020,head_overlap=head-err-(1.5+hmax)-hmax,
      outside_radius=hypot(11+off+(.580 if adjust else .67)+2*err+.020+(head+err)*pin_axis,head+err+11.75*pin_axis)))
 save('OC.csv',out)
 for k in [20000,100000]:
  for mode in ('K02E','widen','adjust','adjust_fit'):
   block=[r for r in out if r['k']==k and r['mode']==mode]
   print(k,mode,*[(h,round(func(r[h] for r in block),6)) for h,func in [('centered',min),('travel',max),('shoulder',min),('head_centered',min),('head_drift20',min),('head_overlap',min),('outside_radius',max),('pin_bend_MPa',max)]])
oc()
def tongue():
 rmin=sqrt(5.5**2-4**2)+.15;rmax=sqrt(9**2-16)-.15
 R=(rmin+rmax)/2;b=rmax-rmin;L=4.6;J=154.6739642347583
 # Compare every row. Even with 100% transfer to one side, lost flank sectors determine load scales
 x=[];example={}
 for row in dp:
  i=int(row['id']);T,U,W,H,Q,P,X=map(float,[row[k] for k in ('T','ta','tb','M','V','near','far')])
  assert abs(T-float(final[i]['T'])*1000)<1e-7
  assert max(abs(P+X+U+W-Q),abs(2.5*P+37.5*X-2.7*(U+W)-H),abs((U-W)*R-T))<1e-6
  tongue=max(abs(U),abs(W));foot=i<96
  assert abs(float(row['mean_face'])-tongue/(b*L))<1e-7
  for model,rf,lf in [('full',1,1),('80pct',.8,.8),('half',.5,.5)]:
   rr=rmin+rf*b/2;h=5-lf*L/2
   f=abs(T)/rr
   d=dict(i=i,end=row['end'],lead=row['lead'],k=row['k'],gap=row['gap'],mode=model,share=tongue*R/abs(T) if abs(T)>1 else None,
          single=f/(rf*lf*b*L),root=f*h*4/J,pair=tongue*R/rr/(rf*lf*b*L),root_pair=tongue*R/rr*h*4/J)
   if model=="half":assert abs(d['single']-float(row["edge"]))<1e-7
   x.append(d)
  key=(foot,row['end'])
  if key not in example or example[key][0]<tongue:example[key]=(tongue,i)
 save('strip.csv',x)
 for foot in [True,False]:
  for mode in ['full','80pct','half']:
   sel=[r for r in x if (r['i']<96)==foot and r['mode']==mode]
   print(foot,mode,*[(key,round(max(r[key] for r in sel),3)) for key in ['single','root','pair','root_pair']])
 # relative linear flank mismatch δ across each direction, low radial strip and tip contact first; fixed nominal torque share per tongue
 def face(F,k,dr,dx,n,relief):
  u=(np.arange(n)+.5)/n;r=rmin+b*u[:,None];h=5-L*u[None,:]
  # relief at 10% edges in both coordinates
  v=np.maximum(0,(abs(u-.5)-.4)/.1)**2
  gap=u[:,None]*dr+u[None,:]*dx+relief*(v[None,:]+v[:,None])
  D=b*L/n**2;M=R*F
  order=np.argsort(gap.ravel())
  wr=(r+np.zeros_like(gap)).ravel()[order]*D*k
  vals=gap.ravel()[order];top=(M+np.cumsum(wr*vals))/np.cumsum(wr)
  pos=np.argmin(top)
  pressure=np.maximum(0,top[pos]-gap)*k
  force=pressure.sum()*D;T=(pressure*r).sum()*D;assert abs(T-M)<1e-6
  return dict(loaded=np.mean(pressure>1e-8),force=force,lever=T/force,root=(pressure*h).sum()*D*4/J,peak=pressure.max(),avg=force/b/L,axial=((pressure*h).sum()*D/force),edge=max(pressure[0].max(),pressure[-1].max(),pressure[:,0].max(),pressure[:,-1].max()))
 faces=[]
 for (foot,end),(F,i) in example.items():
  for share,force in [('pair',F),('single',abs(float(final[i]['T']))*1000/R)]:
   for k,(dr,dx),rel in product([5000,15000,30000],[(.020,.020),(.010,.010),(.006,.006),(.003,.003)], [0,.003]):
    q=face(force,k,dr,dx,120,rel)
    r=face(force,k,dr,dx,60,rel)
    faces.append(dict(i=i,end=end,share=share,k=k,dr=dr,dx=dx,rel=rel,force0=force,dP=q['peak']-r['peak'],**q))
 targets=[]
 for foot in [True,False]:
  t0=max(abs(float(r['T'])) for r in dp if (int(r['id'])<96)==foot)
  high=[r for r in dp if (int(r['id'])<96)==foot and abs(float(r['T']))>.95*t0]
  for r in high:
   ta,tb,T,ka,go,near,far=map(float,[r[n] for n in ['ta','tb','T','k','gap','near','far']])
   assert ta*tb<0
   turn=(.02+abs(T)/R/253006.10365360818)/(2*R)
   axial=(go+abs(near-far)/ka)/35*L
   targets.append(dict(i=r['id'],end=r['end'],k=ka,gap=go,lead=r['lead'],foot=foot,turn=turn,d_rad=turn*b,d_ax=axial))
 save('slope.csv',targets)
 for foot in [True,False]:
  a0=[v for v in targets if v['foot']==foot]
  print('slope',foot,len(a0),min(v['d_rad'] for v in a0),max(v['d_rad'] for v in a0),max(v['d_ax'] for v in a0))
 cmp=[]
 for (foot,end),(F,i) in example.items():
  selected=[v for v in targets if v['foot']==foot and v['end']==end]
  for k,slope,err,rel in product([5000,15000,30000],[0,.0022],[.002,.005],[0,.003]):
   dr=max(abs(v['turn']-slope)*b for v in selected)+err
   dx=max(v['d_ax'] for v in selected)+err
   for signR,signL in product([-1,1],repeat=2):
    row=face(F,k,signR*dr,signL*dx,120,rel)
    cmp.append(dict(i=i,foot=foot,end=end,k=k,slope=slope,err=err,rel=rel,dr=signR*dr,dx=signL*dx,**row))
 save('combo.csv',cmp)
 for foot,slope,err,rel in product([True,False],[0,.0022],[.002,.005],[0,.003]):
  a0=[v for v in cmp if v['foot']==foot and v['slope']==slope and v['err']==err and v['rel']==rel]
  print('combo',foot,slope,err,rel,*[round(max(v[key] for v in a0),4) for key in ['dr','dx','peak','edge','root']],round(min(v['loaded'] for v in a0),4))
 save('flank.csv',faces)
 print(example)
 for foot in (True,False):
  for dr in (.02,.006,.003):
   for rel in (0,.003):
    a=[r for r in faces if (r['i']<96)==foot and r['share']=='pair' and r['dr']==dr and r['rel']==rel]
    print(foot,dr,rel,'peak',round(max(r['peak'] for r in a),2),'edge',round(max(r['edge'] for r in a),2),'loaded',round(min(r['loaded'] for r in a),3),'root',round(max(r['root'] for r in a),2))
 print('max dP',max(abs(r['dP']) for r in faces))
tongue()
