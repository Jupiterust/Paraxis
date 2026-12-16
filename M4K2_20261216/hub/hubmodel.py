"""K02: local x from X to O per K01. Distances s measured O to X in mm."""
from pathlib import Path
import sys,csv,hashlib,json,math
import numpy as np
root=Path('E:/Paraxis');K=root/'M4K_20261216';prev=root/'M4J2R3_20261216'
base=Path(__file__).resolve().parent
sys.path.append(str(K))
from geom import cyl,union,cut,read,walk,TopAbs_SOLID,tx,matrix,mass,box,BRepCheck_Analyzer,compound,BRepAlgoAPI_Common,dist,STEPControl_Writer,STEPControl_AsIs
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax2
replace=['C_shaft','D_shaft','C_stop64','D_stop64','C_stop96.2','D_stop96.2','C_neck','C_beam',139]
H={'C':381.29542519976,'D':150.}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def locked():
 files={}
 for folder,tag,names in [(K,'D675092981E91390E5D8D3D905574D6F28931099C83A2BC9A8A564D1F64BEB28',['geom.py','weight.csv','K01.step','wide.csv','reactions.csv','shaft/affine.csv']),(prev,'811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8',['DP04_F0_L.step','DP04.html','model.py'])]:
  f=folder/'SHA256.txt';assert digest(f)==tag
  files[f.relative_to(root).as_posix()]=tag
  db={t.split('  ',1)[1]:t.split('  ',1)[0] for t in f.read_text(encoding='utf-8-sig').splitlines()}
  for n in names:
   f=folder/n;assert digest(f)==db[n]
   files[f.relative_to(root).as_posix()]=db[n]
 return files
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def save(n,records):
 with (base/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,records[0]);w.writeheader();w.writerows(records)
def frames(pose='C'):
 a=json.loads((prev/'DP04.html').read_text(encoding='utf-8-sig').split(',poses=')[1].split(',cent=')[0])[pose]
 return {j:matrix([0,0]+next(x[1] for x in a if x[0]=='O'+j+'_proxy')) for j in H}
def local(wide=False):
 out={}
 for j,L in H.items():
  def rod(s,t,d):return cyl(d/2,0,t-s,L-t,0,(1,0,0))
  def bore(s,t,d,r):return cut(rod(s,t,d),rod(s-1,t+1,r))
  washer=cut(bore(64,65.8,20 if wide else 18,14.1),rod(63,64.9,16.6))
  out[j+'_washer']=washer
  shaft=union(rod(64,64.9,16.4),rod(64.9,96.2,14))
  shaft=union(shaft,rod(96.2,98,20 if wide else 18))
  if j=='C':
   shaft=union(shaft,rod(98,105,22))
   for a,b,d in [(105,111,18.96),(111,133,18.6),(133,139,18.96)]:shaft=union(shaft,rod(a,b,d))
   shaft=cut(shaft,rod(63,140,8))
   shaft=cut(shaft,rod(98.2,140,14))
   def cross(d,z,h):return cyl(d/2,z,h,L-122,0)
   shaft=cut(shaft,cross(3.02,-11,22))
   out['C_beam']=cut(bore(105.15 if wide else 105,L-80,22,19),cross(3.20 if wide else 3.12,-14,28))
   rivet=cross(3,-11.03,22.06)
   for z in (-11.70,11.03):rivet=union(rivet,cross(5,z,.67))
   out['C_rivet']=rivet
  else:
   shaft=union(shaft,rod(98,134,14))
   shaft=union(shaft,BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(12,0,0),gp_Dir(1,0,0)),6,7,4).Shape())
   shaft=union(shaft,rod(138,145,12))
   shaft=union(shaft,cyl(10,-6,12))
   shaft=cut(shaft,cyl(4,-9,18))
   shaft=cut(shaft,rod(63,129,8))
  shaft=cut(shaft,rod(63,65.45,12))
  out[j+'_monobloc']=shaft
 for n,s in out.items():assert len(list(walk(s,TopAbs_SOLID)))==1 and BRepCheck_Analyzer(s).IsValid(),n
 return out
def parts():
 T=frames()
 return {n:tx(s,T[n[0]]) for n,s in local().items()}
def parts20():
 T=frames()
 return {n:tx(s,T[n[0]]) for n,s in local(True).items()}
def validate(wide=False):
 tag="20" if wide else ""
 (base/'source.json').write_text(json.dumps(locked(),indent=2,ensure_ascii=False),encoding='utf8')
 p=parts20() if wide else parts()
 old=dict(enumerate(walk(read(prev/'DP04_F0_L.step'),TopAbs_SOLID)))
 assert len(old)==148
 old.update(dict(zip([r['name'] for r in rows(K/'weight.csv')],walk(read(K/'K01.step'),TopAbs_SOLID))))
 weights=[]
 def weight(n,s,rho,label):weights.append(dict(name=n,status=label,mm3=mass(s),g_cm3=rho,grams=mass(s)*rho*.001))
 for n in replace:weight(n,old.pop(n),2.70 if n in ('C_neck','C_beam',139) else 7.85,'before')
 for n,s in p.items():weight(n,s,2.70 if n=='C_beam' else 7.85,'after')
 for q in ['before','after']:print(q,sum(r['grams'] for r in weights if r['status']==q))
 save('weight'+tag+'.csv',weights)
 assert not set(p)&set(old)
 allparts={**p,**old};boxes={n:box(s) for n,s in allparts.items()}
 pairs=[]
 for k,(n,s) in enumerate(p.items()):
  for l,t in list(allparts.items())[k+1:]:
   a,b=boxes[n],boxes[l]
   dg=max(max(a[i]-b[i+3],b[i]-a[i+3]) for i in range(3))
   if dg>2.0:continue
   q=BRepAlgoAPI_Common(s,t);assert q.IsDone()
   vol=sum(abs(mass(v)) for v in walk(q.Shape(),TopAbs_SOLID))
   pairs.append(dict(A=n,B=l,overlap=vol,gap=dist(s,t)))
 save('fit'+tag+'.csv',pairs)
 print(len(pairs),max(pairs,key=lambda r:r['overlap']))
 assert max(r['overlap'] for r in pairs)<1e-6
 sh=compound(list(p.values()));w=STEPControl_Writer()
 f=base/('Hub'+tag+'_F0_L.step')
 assert int(w.Transfer(sh,STEPControl_AsIs))==1 and int(w.Write(str(f)))==1
 rs=list(walk(read(f),TopAbs_SOLID));assert len(rs)==len(p)
 from OCP.GProp import GProp_GProps
 from OCP.BRepGProp import BRepGProp
 def exact(s):
  q=GProp_GProps();BRepGProp.VolumeProperties_s(s,q,1e-11);return q.Mass()
 audit=[]
 for s,(n,t) in zip(rs,p.items()):
  audit.append(dict(name=n,default_err=abs(mass(s)-mass(t)),adaptive_err=abs(exact(s)-exact(t)),valid=BRepCheck_Analyzer(s).IsValid()))
 save('stepcheck'+tag+'.csv',audit)
 assert all(r['valid'] and r['default_err']<.005 and r['adaptive_err']<1e-5 for r in audit)
 print('readback',len(p))
if __name__=='__main__':validate();validate(True)
