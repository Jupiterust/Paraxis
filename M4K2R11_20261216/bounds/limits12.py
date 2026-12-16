from pathlib import Path
import hashlib, csv, json, itertools
import numpy as np
base=Path('E:/Paraxis')
def hashfile(f):return hashlib.sha256(f.read_bytes()).hexdigest().upper()
def load(k,h,files):
 p=base/f'M4K2R{k-1}_20261216';mf=p/'SHA256.txt'
 assert hashfile(mf)==h
 index={x[66:]:x[:64]for x in mf.read_text().splitlines()}
 for f in files:assert hashfile(p/f)==index[f],f
 return p
a=load(3,'462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC',['flange.csv'])
b=load(10,'294A1DC3B993ED4E397FD576630A6D13F6B7C3D65E78ABA2C788897F425A2FC1',['sections.json'])
c=load(11,'0845992C838ABE9560D2FFC8427A37A7D119ABD64A7182DF84673DF45D391FD9',['arm/face11.csv','arm/pin11.csv','arm/pinCheck.csv','stops.csv','head/Head11.step','Shell11.step'])
def read(f):return list(csv.DictReader(f.read_text(encoding='utf-8-sig').splitlines()))
def tab(n,rows):
 with Path(n+'.csv').open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def group(h):return 'foot'if h<96 else '450'if h>=172 else 'challenge'if 98<=h<170 else 'Q1'
if __name__=='__main__':
 old=read(c/'arm/face11.csv');tags=read(a/'flange.csv');res=[];peaks=[];audit=[];heads=[]
 for i in (2,3):
  S=json.loads((b/'sections.json').read_bytes())[str(i)]
  H=np.array(S['heads']);W=H[:,0,:]/H[:,0,:1]
  for j,v in enumerate(W):heads.append(dict(arm=i,j=j,X=v[1],Z=v[2]))
  A=np.array(S['face']);T=np.array(S['T'])[:3,:3]
  proj=np.linalg.solve(A,W.T).T
  signs=np.array(list(itertools.product([-1,1],repeat=6)))
  cases=[(int(t['i']),int(t['share']),sg,t)for t in tags if t['j']=='C' and int(t['k'])==i for sg in(1,-1)]
  forces=np.array([[sg*float(t['F'+k])for k in 'xyz']for h,f,sg,t in cases])@T.T
  moments=np.array([[1000*sg*float(t['M'+k])for k in 'xyz']for h,f,sg,t in cases])@T.T+np.cross([0,54.5-56.7,0],forces)
  u=np.linalg.solve(A,np.stack([forces[:,1],moments[:,2],-moments[:,0]])).T
  for mode in ['foot','challenge','Q1','450']:
   idx=np.array([j for j,r in enumerate(cases)if group(r[0])==mode])
   def pressure(P,dev):
    vec=u[idx,None,:]+(P*(1+dev*signs)@proj)[None,:,:]
    return vec[:,:,0]-22*np.linalg.norm(vec[:,:,1:],axis=2)
   for r in old:
    if int(r['i'])!=i or r['group']!=mode:continue
    val=pressure(1250,float(r['dev']))
    err=abs(val.min()-float(r['low']))
    audit.append(err);assert err<1e-6 and int(r['fail'])==int((val<0).sum())
   for P in [1250,1200]:
    for reserve in [0,.25,.5]:
     U=u[idx]+P*proj.sum(0);U[:,0]-=reserve
     V=P*signs@proj
     def q(v):return v[:,0]**2-484*(v[:,1:]**2).sum(1)
     coef=U[:,0,None]*V[None,:,0]-484*U[:,1:]@V[:,1:].T
     c0=q(U)[:,None];D=coef**2-c0*q(V)
     if min(U[:,0]-22*np.linalg.norm(U[:,1:],axis=1))<=0:continue
     # rationalized smaller positive crossing
     inv=(-coef+np.sqrt(np.maximum(D,0)))/c0;inv[D<0]=0
     j,g=np.unravel_index(inv.argmax(),inv.shape);dev=1/inv[j,g]
     assert abs(pressure(P,dev).min()-reserve)<1.e-7
     assert pressure(P,dev-1e-6).min()>reserve and pressure(P,dev+1e-6).min()<reserve
     h,f,sg,_=cases[idx[j]]
     res.append(dict(arm=i,group=mode,P=P,reserve=reserve,dev=dev,dN=P*dev,corner=g,signs=''.join('+'if t>0 else '-'for t in signs[g]),h=h,share=f,sg=sg,lo5=pressure(P,.05).min()))
     if P==1250 and mode=='challenge':print(res[-1])
   for j in idx:
    h,f,sg,_=cases[j]
    peaks.append(dict(arm=i,group=mode,h=h,share=f,sg=sg,a=u[j,0],b=u[j,1],c=u[j,2]))
  for j,v in enumerate(proj):heads[-6+j].update(a=v[0],b=v[1],c=v[2])
 print('C arm',len(peaks),len(audit),max(audit))
 tab('heads',heads);tab('remote',peaks);tab('limits',res)
 slopes=dict(flat=(0,0),inside=(1,-1),outside=(-1,1),left=(-1,-1),right=(1,1))
 w=5.156;rows=[];errs=[]
 for t in read(c/'arm/pinCheck.csv'):
  if t['metric']!='press':continue
  l,r=slopes[t['slope']]
  x=-2.582+w*l/6;y=2.582+w*r/6
  L=np.array([float(t['X1']),float(t['Y1'])]);R=np.array([float(t['X2']),float(t['Y2'])])
  p=float(t['r'])
  u=((p-y)*R-(p+y)*L)/(y-x);v=-u-L-R
  U=np.linalg.norm(u);V=np.linalg.norm(v)
  P=max(U*(1+abs(l)),V*(1+abs(r)))/(3*w)
  errs.append(abs(P-float(t['peak'])))
  rows.append(dict(**{k:t[k]for k in ['name','slope','dual','sign','group','i']},left=x,right=y,R1=U,R2=V,p=P))
 tab('pinForce',rows);print('DP05',len(rows),max(errs));assert max(errs)<1e-6

