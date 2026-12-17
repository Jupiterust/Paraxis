"""Engineering loads, local n,y,t. SI-derived mm,N,MPa. No robot solves."""
from pathlib import Path
import csv, hashlib, itertools, math, numpy as np
root=Path(__file__).resolve().parent
L=Path('E:/Paraxis/M4L_20261216')
def rd(p):
 with open(p,encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def wr(name,rows):
 with (root/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
p=L/'Bjoint.csv'
assert hashlib.sha256(p.read_bytes()).hexdigest().upper()=='893295FFD00F7A00B141ABBF0ABA8C71E2D5CD5A8C0EF13C78F30CF5BCFB0193'
r=rd(p)
assert len(r)==13312 and len(set((q['station'],q['deg'],q['id']) for q in r))==13312
fn,fy,ft,mn,my,mt=np.array([[float(q[h])for h in ('Fn','Fy','Ft','Mn','My','Mt')]for q in r]).T
my+=11*ft;mt-=11*fy
def who(k):return {i:r[k][i]for i in ('station','deg','id')}
peaks=[];control=[]
def case(label,a,D,h,offset=0,towall=0,drop=None):
 # a half spacing, D OD, h effective wall, offset n and y of side-thrust plane
 b=13-h/2;e=14.65
 M=my+offset*ft;N=mn-towall*ft
 # indep split pin column loads. correction in y chosen to remove one wall station
 E={};W={}
 for s in [-1,1]:
  for i in [-1,1]:
   wn=(fn+s*M/b)/4
   wy=(fy-s*N/b+i*mt/a)/4
   if drop:
    j,u=drop
    if s==u:wn=wn*(1-i*j)
    wy-=i*s*j*u*(fy-u*N/b+j*mt/a)/4
   W[i,s]=np.array([wn,wy])
 for i,s in W:
  E[i,s]=(W[i,s]*(1+b/e)+W[i,-s]*(1-b/e))/2
 for H,z in [(W,b),(E,e)]:
  assert np.max(abs(sum(H.values())-[fn,fy]))<1e-7
  assert np.max(abs(sum(s*z*q[0]for (i,s),q in H.items())-M))<1e-7
  assert np.max(abs(sum(s*z*q[1]for (i,s),q in H.items())+N))<1e-7
  assert np.max(abs(sum(i*a*q[1]for (i,s),q in H.items())-mt))<1e-7
 if drop:assert np.max(abs(W[drop]))<1e-7
 results={}
 def add(k,v):
  results[k]=np.maximum(results.get(k,0.),np.abs(v))
 d=4.5;A=math.pi*(d*d-9)/4;Z=math.pi*(d**4-3**4)/(32*d)
 D0=D+.02;edge=11-a-D0/2
 for (i,s),v in W.items():
  n,y=v;w=np.hypot(n,y);u=E[i,s];g=np.hypot(*u)
  add('wall_N',w);add('ear_N',g)
  add('wall_P',w/(D*h));add('wall_edge',abs(n)/(2*edge*h))
  add('wall_y',abs(y)/(2*h*(np.where(np.isin([q['station']for q in r],['L4','R3']),11.9-D0/2,15.8-D0))))
  add('ear_P',g/(d*3));add('ear_edge_y',u[1]/(6*(6-2.27)))
  add('ear_edge_n',u[0]/(6*(10.7-a-2.27)))
  add('sleeve_P',w/(d*h));add('sleeve_web',w/(h*(D-4.54)))
  add('pin_M',g*(e-b));add('pin_bending',g*(e-b)/Z)
  add('pin_shear',np.maximum(g,np.hypot(*(u-v)))/A)
  # ear root n=61; t thrust borne by the single loaded side
  total=E[i,s]+E[-i,s]
  Mroot=sum((11+j*a)*E[j,s][1]for j in [-1,1])
  B=np.where(ft*s>0,ft,0)
  add('root',abs(total[0])/36+abs(Mroot)/72+abs(B)*(11+offset)/18)
 for k,x in results.items():
  j=x.argmax()
  peaks.append(dict(case=label,key=k,peak=x[j],**who(j)))
 if label=='D6':
  for j in range(len(r)):control.append(dict(**who(j),**{k:v[j]for k,v in results.items()}))
 return results
for a,D,h in [(5.5,6,1),(6.5,7,1),(5.5,6,2)]:
 label='D'+str(D)+('x2'if h==2 else '')
 case(label,a,D,h)
 for i,s in itertools.product([-1,1],repeat=2):case(f'{label}_lost{i}_{s}',a,D,h,drop=(i,s))
 for i,s in itertools.product([-1,1],repeat=2):case(f'{label}_face{i}_{s}',a,D,h,i*a,s*5)
wr('peaks',peaks);wr('rows',control)
for k in ['D6','D7','D6x2']:
 for t in ['','lost','face']:
  print(k,t,{j:round(float(max(x['peak']for x in peaks if (x['case'].startswith(k+'_'+t)if t else x['case']==k) and x['key']==j)),2)for j in list(control[0])[3:]})
print('max thrust',max(abs(ft)))
# Full side thrust diverted to one retainer, no dynamic factor.
F=max(abs(ft))
def area(r):
 # open ring slot is width 3 on upper half-plane
 return math.pi*r**2-1.5*math.sqrt(r*r-1.5**2)-r*r*math.asin(1.5/r)
face=area(2.25)-area(1.96)
print('clip shoulder mm2, nominal and 1/2 MPa',face,F/face,2*F/face)
print('groove net axial MPa, lip full circumferential shear MPa',F/(math.pi*(1.95**2-1.5**2)),F/(math.pi*3.9*(17.95-17.14)))
print('clip axial travel mm',16.25-16.15+16.47-16.15+(17.14-17.07))
print('gap spread mm radial install / axial install',3.9-3,4.5-3)

for pad in [0,0.20]:
 print('pad thickness, grams x32, min groove offset, float, clip-side rest gap, mean pad contact MPa',pad,32*7.85e-3*math.pi*(3.5**2-2.28**2)*pad,pad-(.72-.60),.49-pad,.32-pad,F/(area(3.5)-area(2.28)) if pad else None)
