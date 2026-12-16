"""Free-ray root wrench bounds, mm, N. All geometry inherited from DP04 selected nominal rows."""
from pathlib import Path
import numpy as np,csv,hashlib,json,math
root=Path('E:/Paraxis');out=Path(__file__).resolve().parent
sources={}
def get(k,h):
 b=(root/k).read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==h,k
 sources[k]=h
 return b
def data(dir,h):
 idx={k:g for g,k in (t.split('  ',1) for t in get(dir+'/SHA256.txt',h).decode('utf-8-sig').splitlines())}
 return lambda k:get(dir+'/'+k,idx[k])
def rows(b):return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def save(k,r):
 with (out/k).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
J=data('M4J_20261216','EAC2B11303F06FF52659ED3104A6DF7FB6AA8656E36BB0A44735089B7421AAFD')
B=data('M4J2_20261216','780275D8F5E1480E469204E8DC977E479E3FF3870946F895FD3931CC27459A0A')
D=data('M4J2R3_20261216','811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8')
D('final.py'); B('balance/run.py')
rays=rows(D('final.csv'))[::2]
load=[r for r in rows(B('balance/share.csv')) if r['scenario']=='ref']
g=json.loads(get('F0F1_resume04/run/G0/context.json','7BCFCF372D85C3C0269F73BE519D742B7E6D501E9D4523A9A35CDF7BAAD53DF2'))
lc,ld,ce,L=np.array(g['des']['lengths'])*1000;cp=ce*g['des']['row'][4]
s=json.loads(J('host/inputs.json'))
def take(tag):
 k,=[k for k in s if k.endswith(tag)]
 return get(k,s[k]['sha256'])
components=json.loads(take('B_最终原生显示及质量索引.json'))['components']
ins=[]
for side in 'LR':
 for k in ('L2','L3','G2_L2','G2_L3'):
  n='OC' if k[0]=='L' else 'OD'
  h=components[side+'.'+k];t=np.array(h['transform']);c=np.array(components[side+'.'+n]['transform'])
  buf=take('/'+h['part']+'.f32')
  xyz=1000*(np.frombuffer(buf,'<f4').reshape(-1,3)@t[:9].reshape(3,3)+t[9:12]-c[9:12])
  u=xyz@c[6:9];rad=np.linalg.norm(xyz-np.outer(u,c[6:9]),axis=1)
  v=u[abs(rad-3.06)<.0001]
  ins.append(dict(side=side,name=k,X=n,min_r=min(rad),from_O=min(v),to_O=max(v),width=np.ptp(v)))
save('bore.csv',ins)
turn=lambda u:np.array([-u[1],u[0]])
out1=[];cases=[];sect=[]
for i,r in enumerate(load):
 y=lambda k:float(rays[i][k]);x=lambda k:float(r[k])
 assert i==int(y('index'))==int(x('index'))
 a=np.array([y('Cr'),y('Cs')]);g=np.array([y('Dr'),y('Ds')]);d=np.array([x('de'),x('dt')])
 b=turn(d);h=x('h');q=x('Qn')
 assert np.linalg.norm(lc*a-ld*g+L*d-[cp,0])<1e-7
 axes=np.stack([turn(a),turn(g)],axis=1)
 G=-1000*np.array([x('Me_Nm'),x('Mt_Nm')])+L*h*b-lc*q*turn(a)-2*ld*h*turn(g)
 m=np.linalg.solve(axes,G)
 diag=[]
 for j,t in enumerate('CD'):
  ray=(a,g)[j];ell=(lc,ld)[j]
  F=(np.array([x('Ce'),x('Ct')]),x('Dax')*d-x('Ptrans')*b)[j]
  A=ray@F;V=turn(ray)@F
  n0=(-q,-2*h)[j];n1=(-1,1)[j]
  diag.append((n0,n1))
  ident=dict(i=i,case=r['case'],side=r['side'],arm=t)
  out1.append(dict(**ident,L=ell,axial=A,tangent=V,N0=n0,N_z=n1,M_O_j=m[j],M_O_n=-ell*V,B0=m[j]-ell*n0,B_z=-ell*n1))
  for u in [80.46243,84.56243,90,100]:
   # N varies with z. n component of bending and j component of radial force are invariant.
   mn=-(ell-u)*V
   for dia in [6,8,10,12,14,16]:
    sig=abs(mn)*32/(math.pi*dia**3)+abs(A)*4/(math.pi*dia**2)
    sect.append(dict(**ident,u=u,dia=dia,Mn=mn,sigma_floor=sig))
  for span in [4.2,10,16,24,32]:
   u=80.46243;mn=-(ell-u)*V
   for sign in [-1,1]:
    # sign=+1 for more distal reaction.
    tang=V/2-sign*mn/span
    rn0=n0/2+sign*(m[j]-u*n0)/span
    rn1=n1*(.5-sign*u/span)
    cases.append(dict(**ident,span=span,sign=sign,u=u+sign*span/2,Rj=tang,Rn0=rn0,Rn_z=rn1,Floor=abs(tang),p4floor=abs(tang)/24))
 # free spin of both roots; reconstructed Kc,Kd must satisfy full lower equilibrium
 for z in [0,1,10]:
  nn=np.array([n0+n1*z for n0,n1 in diag])
  kc,kd=(axes@(np.diag(m-[lc,ld]*nn))).T
  kp=kd+L*(z-h)*b
  assert max(abs(kp+kc+1000*np.array([x('Me_Nm'),x('Mt_Nm')])-[0,cp*z]))<1e-6
  assert abs(a@kc)+abs(g@kd)<1e-7
for t in 'CD':
 rows1=[v for v in out1 if v['arm']==t]
 for k in ['axial','tangent','M_O_j','M_O_n']:
  print(t,k,max((abs(v[k]),v['i']) for v in rows1))
 for v in [4.2,10,16,24,32]:
  print(t,v,max((r['Floor'],r['i']) for r in cases if r['span']==v and r['arm']==t))
 print(t,max((r['sigma_floor'],r['i']) for r in sect if r['u']==84.56243 and r['dia']==6 and r['arm']==t))
save('affine.csv',out1);save('support.csv',cases);save('shaft.csv',sect)
(out/'sources.json').write_text(json.dumps(sources,indent=2,ensure_ascii=False),encoding='utf-8')
