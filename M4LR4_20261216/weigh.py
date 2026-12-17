from solver import *
from profile4 import zones
import hashlib,zipfile
last=Path('E:/Paraxis/M4LR3_20261216')
sha=lambda b:hashlib.sha256(b).hexdigest().upper()
assert sha((last/'L03_review.zip').read_bytes())=='636EEA08A7B3AE8064BFA2C5B9C00F42EA1EC06EBD477842B6B41D2A06391A94'
with zipfile.ZipFile(last/'L03_review.zip') as z:
 for line in (last/'SHA256.txt').read_text().splitlines():
  h,k=line.split('  ',1);data=(last/k).read_bytes();assert h==sha(data) and z.read(k)==data
 print('prior verified',len(z.namelist()))
length=sum(b-a for a,b in zones)+4*(len(zones)-1)
V=(22*24.6-20.4*23)*508+22*1.4*length-16*3*math.pi*3.01**2
print('land equiv',length,V)
q=np.zeros((2,3));m=np.zeros(2);groups={}
assembly={i['id']:float(i['V']) for i in rd('readR_E0')}
for j,lines in enumerate([rd('readR'),rd('tray/lock')[5:]]):
 for t in lines:
  name=t['id'];v=float(t['V']);g=v*(.00785 if name.startswith(('pin','key','washer','bolt'))else .0027)
  assert abs(g-float(t['g' if j else 'frame_g']))<1e-7 and abs(assembly['bay_'*j+name]-v)<.001
  if name.startswith('rail'):assert abs(V-v)<1e-5
  key='tray' if j else name[:3];groups[key]=groups.get(key,0)+g
  m[j]+=g;q[j]+=g*np.array([float(t['c'*j+c])for c in 'xyz'])
ad=109.87528411650112
m[0]-=ad;q[0]-=ad*np.array([.23243726,0,-.19503802])
print(groups,m,m.sum(),q/m[:,None], [1.47225163,.00869467,-9.80047039]+(q.sum(0)-[0,0,75*m.sum()-650*61])/15000)
rows=[]
for name in ['R','P3','P4']:
 credit=0
 if name!='R':
  rr=rd('motor/map'+name);assert len(set(r['key']for r in rr))==8
  credit=sum(float(r['grams_saved'])for r in rr)
 for x in rd('E:/Paraxis/M4L_20261216/mass/budget'):
  for case in ['allow_frame_etc','allow_after_OCD','allow_no_credit']:
   applied=0 if x["case"]=="B" else credit
   rest=float(x[case])-m.sum()+applied
   rows.append(dict(board=name,prior=x['case'],n16_g=210+int(x['n16_extra_total'])/4,allocation=case,frame=m[0],tray=m[1],credit=applied,remaining=rest))
 print(name,credit,[round(i['remaining'],4) for i in rows if i['allocation']=='allow_frame_etc' and i['prior']=='A' and i['board']==name])
wr('budget',rows)

