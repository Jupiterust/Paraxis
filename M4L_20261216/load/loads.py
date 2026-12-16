"""Read-only transfer K03 flange wrench to K12S rear mounting interface in E0 body axes."""
from pathlib import Path
import csv,hashlib,json,numpy as np,itertools
from design import scenes,basis,ms,phase,frame,ref,rot
out=Path(__file__).resolve().parent
root=Path('E:/Paraxis')
motors={k:np.array(v) for k,v in json.loads((out.parent/'motors.json').read_text(encoding='utf-8-sig')).items()}
def read(name,rel):
 p=root/name
 h={row.split('  ',1)[1]:row.split('  ',1)[0]for row in (p/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()}
 assert hashlib.sha256((p/rel).read_bytes()).hexdigest().upper()==h[rel]
 return list(csv.DictReader((p/rel).open(encoding='utf-8-sig')))
def save(name,rows):
 with (out/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
assert hashlib.sha256((root/'M4K2R2_20261216/SHA256.txt').read_bytes()).hexdigest().upper()=='462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC'
q=read('M4K2_20261216' ,'final.csv')
w=read('M4K2R2_20261216','flange.csv')
a=read('M4K_20261216','shaft/affine.csv')
wheel=read('M4J_20261216','load/wheel.csv')
def vec(r,k):return np.array([float(r[k+c])for c in 'xyz'])
def vout(k,v):return {k+c:y for c,y in zip('xyz',v)}
d={}
for r in w:
 h,m,f=map(int,(r['i'],r['m'],r['share']))
 side=q[h]['side'];j=r['j'];t=scenes[q[h]['case'] if h>=96 else 'II_L_080']
 B=rot(ref,'Body.hip_reference')@rot(t,'Body.hip_reference').T
 k=side+str(m);V=motors[k];U=ms(t,side,m,phase[m],spin=True)
 p=V[:3,3]-42.1*V[:3,1]
 assert np.linalg.norm(B@ms(t,side,m,phase[m])[:3,:3]-V[:3,:3])<1e-8
 O=np.array([0,125 if side=='R' else -125,0])
 c=O+B@(U[:3,3]-.5*U[:3,1]-frame(t,side)[0])
 assert np.linalg.norm(c-(V[:3,3]-.5*V[:3,1]))<1e-6
 F=-B@U[:3,:3]@vec(r,'F')
 M=-1000*B@U[:3,:3]@vec(r,'M')+np.cross(c-p,F)
 d[h,m,f]=dict(side=side,m=m,motor=k,**vout('',p),**vout('F',F),**vout('M',M),h=h,share=f)
assert len(d)==1408
rows=[];checks=[];N=0
for i,ridx in [(i,i+1)for i in range(0,48,2)]+[(48,85),(86,87)]:
 for fit in [1,2]:
  hL,hR=[2*b+fit-1 for b in (i,ridx)]
  label=q[hL]['case'];pose=label if i>=48 else 'II_L_080';t=scenes[pose]
  B=rot(ref,'Body.hip_reference')@rot(t,'Body.hip_reference').T
  target=np.zeros(6)
  for h,s in [(hL,'L'),(hR,'R')]:
   assert (q[h]['side'],q[h]['case'],int(q[h]['fit']))==(s,label,fit)
   if i>=48:assert all(float(wheel[h//2-48][k])==0 for k in ['T_Nm','Z_N','e_m'])
   O=np.array([0,125 if s=='R' else -125,0])
   for n,j in enumerate('CD'):
    b=a[2*(h//2)+n]
    assert (b['case'],b['arm'],b['side'])==(label,j,s)
    A,V,N0,Z,M,H=[float(b[c])for c in ('axial','tangent','N0','N_z','M_O_j','L')]
    T=B@basis(t,s,j)[:3,:3]
    F=T@[A,V,-N0-Z*float(q[h]['Pn'])]
    G=T@[0,M,H*V]
    target+=np.r_[F,G+np.cross(O,F)]
  for mask,bits in enumerate(itertools.product((0,1),repeat=4)):
   z=dict(case_id=N,scene=label,fit=fit,mask=mask)
   net=np.zeros(6)
   for u,h in enumerate([hL,hR]):
    for m in range(1,5):
     bit=bits[2*u+(m-1)//2]
     src=d[h,m,bit if m%2 else 1-bit];rows.append({**z,**src})
     F=vec(src,'F');M=vec(src,'M');net+=np.r_[F,M+np.cross(vec(src,''),F)]
   f0=np.linalg.norm((net-target)[:3]);m0=np.linalg.norm((net-target)[3:])
   checks.append(dict(**z,**vout('F',net[:3]),**vout('M',net[3:]),**vout('worldF',B.T@net[:3]),dF=f0,dM=m0))
   N+=1
assert len(rows)==6656
for name in ['dF','dM']:
 print(name,max(r[name]for r in checks))
assert max(r['dF'] for r in checks)<1e-5 and max(r['dM']for r in checks)<.001
def check_or_save(name,rows):
 path=out/(name+'.csv')
 if not path.exists():
  save(name,rows)
 else:
  old=list(csv.DictReader(path.open(encoding='utf-8-sig')))
  for x,y in zip(rows,old,strict=True):
   assert x.keys()==y.keys()
   for k,v in x.items():
    if isinstance(v,str):assert v==y[k]
    else:assert abs(v-float(y[k]))<1e-7
check_or_save('cases',rows);check_or_save('net',checks)
m=1.0436+.40*.533857767+1.23+.48*.418504204
ideal=(15-2*m)*9.81
print('lower half kg, net target N',m,ideal)
summary=[]
for z in checks[::32]:
 sub=[r for r in checks if r['scene']==z['scene']]
 assert len(sub)==32
 delta=max(np.linalg.norm(vec(r,'worldF')-[0,0,ideal]) for r in sub)
 if z['case_id']>=768:assert delta<2e-9
 peak=sorted((r for r in rows if r['scene']==z['scene']),key=lambda r:np.linalg.norm(vec(r,'M')),reverse=True)[0]
 summary.append(dict(scene=z['scene'],start=z['case_id'],end=z['case_id']+31,world_diff_N=delta,highest_M_case=peak['case_id'],motor=peak['motor'],peak_M_Nmm=np.linalg.norm(vec(peak,'M')),paired_F_N=np.linalg.norm(vec(peak,'F'))))
check_or_save('groups',summary)
print('foot max diff N',max(r['world_diff_N'] for r in summary))
for r in sorted(summary,key=lambda x:-x['peak_M_Nmm'])[:3]:print(r)
for k in ('worldFx','worldFy','worldFz','Mx','My','Mz'):
 print(k,min(t[k]for t in checks),max(t[k]for t in checks))
