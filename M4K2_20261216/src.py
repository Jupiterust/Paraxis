from pathlib import Path
import numpy as np,csv,json,hashlib,math
base=Path(__file__).resolve().parent
e=Path('E:/Paraxis');r3=e/'M4J2R3_20261216'
old=e/'M4J_20261216/host'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
def check(f,v):
 assert sha(f)==v
 for row in f.read_text(encoding='utf-8-sig').splitlines():
  x,k=row.split('  ',1);assert sha(f.parent/k)==x
check(r3/'SHA256.txt','811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8')
s=json.loads((old/'inputs.json').read_bytes())
for n,r in s.items():assert sha(e/n)==r['sha256']
def match(k):
 a,=[x for x in s if k in x];return json.loads((e/a).read_bytes())
B=match('B_最终原生显示及质量索引.json')
def save(n,arr):
 with (base/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,arr[0]);w.writeheader();w.writerows(arr)
roles=[i for i in B['components'] if i=='Body.hip_reference' or i[2:] in ['L1','L2','L3','L4','G2_L1','G2_L2','G2_L3','G2_L4','M1','M2','M3','M4']]
def mesh(k):
 part=B['components'][k]['part']
 key,=[x for x in s if x.endswith('/'+part+'.f32')]
 return np.frombuffer((e/key).read_bytes(),dtype='<f4').reshape(-1,3)*1000.
meshes={k:mesh(k).astype(float) for k in roles}
scenes={'E0':{n:np.array(j['transform']) for n,j in B['components'].items()}}
for k in s:
 if 'C_逐实例实测_' in k:scenes[Path(k).stem.split('实测_')[1]]={n:np.array(j['T']) for n,j in match(k).items()}
def frame(t,side):
 pos=lambda k:t[side+'.'+k][9:12]*1000
 O=pos('OD');C=pos('C');D=pos('DP')
 z=t[side+'.P'][6:9];x=(C-O)/381.29542519976;y=np.cross(z,x)
 R=np.array([x,y,z]).T;assert np.max(abs(R.T@R-np.eye(3)))<1e-6
 A=(D-O)@R
 return O,R,math.atan2(A[1],A[0])
def world(t,k):return meshes[k]@t[k][:9].reshape(3,3)+1000*t[k][9:12]
if __name__=='__main__':
 print(list(scenes))
 t=scenes['E0'];o,r,th=frame(t,'L')
 print(th)
 for k in roles:
  if k.startswith('R.'):continue
  pts=(world(t,k)-o)@r
  print(k,len(pts),np.round(pts.min(0),2),np.round(pts.max(0),2),np.round(np.linalg.norm(pts,axis=1).min(),2))
 for k in ['L.L2','L.L3','L.G2_L2','L.G2_L3']:
  print(k,t[k][:9].reshape(3,3)@r,(t[k][9:12]*1000-o)@r)

