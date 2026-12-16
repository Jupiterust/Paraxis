import csv,math
from pathlib import Path
p=Path(__file__).resolve().parent
LC,LD=381.29542519976195,150.
def save(name,rows):
 with (p/name).open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
loads=[{k:(int(v) if k=='id' else float(v) if k not in ('case','side','arm') else v) for k,v in row.items()} for row in csv.DictReader((p/'free_loads.csv').open(encoding='utf-8-sig'))]
picked=[]
for j in loads:
 X=j["arm"];T=j["T_Nmm"];B=j["B_Nmm"];N=j["N"];Fj=j["Fj"];Fa=j["Fa"]
 H=LC if X=='C' else LD
 for ret in (80.462433,84.56,85,96 if X=='D' else 105):
  u=H-ret
  picked.append(dict(**j,s=ret,radial_plane_N=math.hypot(Fa,Fj),force_N=math.hypot(Fa,Fj,N),Mj_Nmm=B+u*N,Mn_Nmm=-u*Fj,bend_Nmm=math.hypot(B+u*N,u*Fj),moment_Nmm=math.hypot(B+u*N,u*Fj,T)))
save("free_interface.csv",picked)
for X in 'CD':
 for ret in (80.462433,84.56,85,96 if X=='D' else 105):
  for foot in (True,False):
   a=[q for q in picked if q['arm']==X and q['s']==ret and (q['id']<96)==foot]
   print(X,ret,foot,*[max((round(abs(q[c]),2),q['id']) for q in a) for c in ['force_N','N','T_Nmm','Mn_Nmm','Mj_Nmm','moment_Nmm']])
