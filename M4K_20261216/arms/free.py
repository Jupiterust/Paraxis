import csv,json,hashlib,io,math
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
base=Path("E:/Paraxis")
inputs={}
def get(path,digest):
 data=(base/path).read_bytes()
 inputs[str(path)]=hashlib.sha256(data).hexdigest().upper()
 assert inputs[str(path)]==digest
 return data.decode("utf-8-sig")
def ledger(folder,h):
 idx={line[66:]:line[:64] for line in get(folder+"/SHA256.txt",h).splitlines()}
 return lambda name:list(csv.DictReader(io.StringIO(get(folder+"/"+name,idx[name]))))
def save(name,rows):
 with (p/name).open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
a=ledger("M4J2R3_20261216","811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8")
ref=a("sections.csv")
z=(p.parent/'rays.csv').read_bytes()
inputs['../rays.csv']=hashlib.sha256(z).hexdigest()
assert inputs['../rays.csv']=='11400a60acbf5651d9e4b7dfe24824d2e13e3f348f3c216a380fc668486bced9'
r=list(csv.DictReader(io.StringIO(z.decode('utf-8-sig'))))
assert len(r)==176 and all(q['free']=='True' for q in r)
raw=[s for s in ledger("M4J2_20261216","780275D8F5E1480E469204E8DC977E479E3FF3870946F895FD3931CC27459A0A")("balance/share.csv") if s["scenario"]=="ref"]
ctx=json.loads(get("F0F1_resume04/run/G0/context.json","7BCFCF372D85C3C0269F73BE519D742B7E6D501E9D4523A9A35CDF7BAAD53DF2"))
LC,LD,CE,L=np.array(ctx["des"]["lengths"])*1000
P=CE*ctx["des"]["row"][4]
E=69000;G=E/2.66
def beam(lo,hi,d,b):
 A=math.pi*(d*d-b*b)/4;I=math.pi*(d**4-b**4)/64;Z=2*I/d
 H=hi-lo;u=(hi+lo)/2
 aa=H/(2*G*I); bb=H/(E*I);bn=bb*u;nn=bb*(u*u+H*H/12)+H/(.85*G*A)
 return A,I,Z,A*H*.0027,np.array([[aa,0,0],[0,bb,bn],[0,bn,nn]])
turn=lambda v:np.array([-v[1],v[0]])
loads=[];profiles=[];summary=[]
U={"C":[(16,10),(16,12),(18,14),(18,15),(20,16),(20,17),(21,18),(22,19)],"D":[(14,0),(14,11)]}
for i,w in enumerate(r):
 x=lambda k:float(w[k])
 l=raw[i//2]; y=lambda k:float(l[k])
 assert x("index")==i//2 and w["case"]==l["case"] and w["side"]==l["side"]
 d=np.array([y("de"),y("dt")]);b=turn(d)
 cd=np.array([P,0])-L*d
 Oxy=LC*np.array([x("Cr"),x("Cs")])
 assert np.linalg.norm(Oxy-cd-LD*np.array([x("Dr"),x("Ds")]))<1e-7
 forces=[];moments=[]
 for X,H,lo,K,F in [("C",LC,80,np.array([x("Kce"),x("Kct")]),np.array([y("Ce"),y("Ct")])),("D",LD,48,1000*(x("T")*d+x("Bd")*b),y("Dax")*d-y("Ptrans")*b)]:
  u=np.array([x(X+"r"),x(X+"s")]);j=turn(u)
  Fa=u@F;Fj=j@F;N=x(X+"n");T=u@K;B=j@K
  assert abs(T)<1e-6
  assert abs(np.linalg.norm(K+H*N*j)/1000-x("root"+X))<1e-8
  assert abs(T-x(X+"_Ta"))<1e-7 and abs(B-x(X+"_Bb"))<1e-7
  q=dict(id=i,index=i//2,case=l["case"],side=l["side"],fit=w["fit"],arm=X,Fa=Fa,Fj=Fj,N=N,T_Nmm=T,B_Nmm=B,MOj_Nmm=B+H*N,MOn_Nmm=-H*Fj)
  loads.append(q)
  forces.append(np.r_[F,N]);moments.append(np.r_[K+H*N*j,-H*Fj])
  for ret in ([105,110,115] if X=="C" else [85,96,100]):
   hi=H-ret
   for D,bore in U[X]:
    A,I,Z,g,C=beam(lo,hi,D,bore)
    vm=lambda t:math.hypot(abs(Fa)/A+math.hypot(B+t*N,t*Fj)/Z,math.sqrt(3)*T/(2*Z))
    if ret==22 and (D,bore)==U[X][0]:assert abs(vm(hi)-float(ref[i][X+"root"]))<1e-7
    vr,vb,vn=C@np.array([T,B,N])
    va=Fa*(hi-lo)/(E*A);vj=Fj*C[2,2]
    profiles.append(dict(id=i,arm=X,D=D,bore=bore,ret=ret,g=g,A=A,I=I,Z=Z,MPa=max(vm(lo),vm(hi)),d_ax=va,d_plane=vj,d_normal=vn,d_total=math.sqrt(va*va+vj*vj+vn*vn),twist_mrad=1000*vr,bend_plane_mrad=1000*Fj*C[1,2],bend_normal_mrad=1000*vb))
 if i%2==0:cache=(sum(forces),sum(moments))
 else:
  assert np.max(abs(sum(forces)-cache[0]))<1e-7
  assert np.max(abs(sum(moments)-cache[1]))<1e-7
save("free_loads.csv",loads);save("free_profiles.csv",profiles)
for X in U:
 for D,bore in U[X]:
  for ret in ([105,110,115] if X=="C" else [85,96,100]):
   B=[q for q in profiles if (q["arm"],q["D"],q["bore"],q["ret"])==(X,D,bore,ret)]
   for foot in (True,False):
    m=[q for q in B if (q["id"]<96)==foot]
    z={k:m[0][k] for k in ("arm","D","bore","ret","g","I","Z")}
    z["group"]="foot" if foot else "wheel"
    for k in ("MPa","d_plane","d_normal","d_total","twist_mrad","bend_plane_mrad","bend_normal_mrad"):
     a=max(m,key=lambda q:abs(q[k]));z[k]=abs(a[k]);z[k+"_id"]=a["id"]
    summary.append(z)
    if ret in (85,105):print(X,D,bore,z["group"],*[round(z[k],3) for k in ("g","MPa","d_plane","d_normal","d_total")])
save("free_screen.csv",summary)
(p/"free_sources.json").write_text(json.dumps(inputs,indent=2))
