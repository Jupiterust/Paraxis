from pathlib import Path
import hashlib,csv,json,re,os,tempfile
from collections import Counter
import numpy as np
root=Path(__file__).resolve().parent
os.chdir(root)
from massM import rd,vec,steiner
from weigh import update
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert __debug__
if (root/'SHA256.txt').exists():
 lines=(root/'SHA256.txt').read_text().splitlines()
 for l in lines:
  h,k=l.split('  ',1);assert sha(root/k)==h,k
 print(len(lines),'hashes verified')
for f in root.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://'in s:continue
  p=(f.parent/s).resolve()
  if root in p.parents:assert p.is_file(),s
b=rd('BOM');ids={x['id'] for x in b}
assert len(ids)==len(b)==813 and Counter(x['state']for x in b)==dict(included=10,estimated=787,unknown=16)
assert all(x['accounted_by']in ids for x in b if x['state']=='included')
m=json.loads(Path('poses.json').read_bytes());r=rd('readback')
assert len(r)==801 and len(m)==11 and len(rd('joins'))==44 and len(rd('unweighed'))==352
assert all(row['valid']=='1'and abs(float(row['deltaV']))<1e-5 and float(row['centroid_error'])<1e-6 for row in r)
for s,w in m.items():
 assert set(w['T'])=={q['id']for q in r}
 assert all(abs(np.linalg.det(np.array(v)[:3,:3])-1)<1e-6 for v in w['T'].values())
assert all(r[int(x['STEP_index'])]['id']==x['id'] for x in b if x['STEP_index'])
for row in rd('joins'):
 assert max(float(row[k])for k in ['V','U','dp','ortho'])<1e-6
def mat(z):return np.array([[float(z['I'+'xyz'[min(i,j)]+'xyz'[max(i,j)]])for i in range(3)]for j in range(3)])
p=rd('properties');assert len(p)==44
for t in rd('ledger/cases'):
 d=t['drive_g'];mass=sum(float(x['g'+d])for x in b if x['state']=='estimated')
 assert abs(mass-float(t['partial_g']))<1e-6
 for i in [z for z in p if z['drive_g']==d and z['frame']=='body']:
  j,=[z for z in p if z['scene']==i['scene'] and z['drive_g']==d and z['frame']=='world']
  T=np.array(m[i['scene']]['world']);R=T[:3,:3]
  assert abs(float(i['estimated_g'])-mass)<1e-7 and np.linalg.norm(R@vec(i)+T[:3,3]-vec(j))<1e-7
  assert np.linalg.norm(R@mat(i)@R.T-mat(j))<1e-6
con=rd('E0_contributions')
assert len(con)==787 and np.linalg.norm(sum(mat(q)for q in con)-mat(p[0]))<1e-9
with tempfile.TemporaryDirectory()as temp:
 a=Path(temp)/'reply.csv';z=Path(temp)/'weights.csv'
 z.write_bytes(Path('weigh_template.csv').read_bytes())
 y=update(z,a)
 assert max(np.linalg.norm(mat(q)-mat(w))for q,w in zip(y,p))<1e-10
 u=rd('weigh_template');u[0].update(grams='100',source='synthetic')
 with open(z,'w',encoding='utf8',newline='')as f:
  wr=csv.DictWriter(f,list(u[0]));wr.writeheader();wr.writerows(u)
 assert all(abs(float(i['estimated_g'])+100-q['conditional_g'])<1e-8 for i,q in zip(p,update(z,Path(temp)/'new.csv')))
a=rd('booleans')+rd('expanded');v={t['uid']:float(t['common_mm3'])for t in a};pairs=rd('near')
assert len(v)==len(a)==12240 and len(pairs)==36371 and set(v)=={t['uid']for t in pairs}
bo=rd('bounds');assert len(bo)==11 and sum(int(r['missed'])for r in bo)==0
assert len(rd('aligned'))==len(rd('fit_axes'))==132 and max(float(r['common_mm3'])for r in rd('aligned'))<.0001
issues=[r for r in pairs if v[r['uid']]>1e-6 and r['a'][1:4]=='low']
assert len(issues)==9
for x in issues:
 w,=[r for r in rd('witness')if r['side']==x['a'][0]and r['scene']==x['scene'] and int(r['i'])==int(x['a'][-3:])and int(r['j'])==int(x['b'][-3:])]
 assert float(w['nearest_face_mm'])>.3 and abs(float(w['common'])-v[x['uid']])<.001
assert all(('monobloc'in x['a']or '_b'in x['b']or x['a'][1:4]=='low')for x in a if float(x['common_mm3'])>1e-6)
print('PASS M01 archive. 801 solids, 813 IDs, 44 mass rows, 9 collisions, no hardware release.')

