"""Conditional ledger in g/mm. World moment tensor in kg m², signed off-diagonals."""
import csv,json,sys
import numpy as np
from pathlib import Path
def rd(f):return list(csv.DictReader(open(f+'.csv',encoding='utf-8-sig')))
def out(f,a):
 with open(f+'.csv','w',newline='',encoding='utf-8-sig') as stream:
  z=csv.DictWriter(stream,list(a[0]));z.writeheader();z.writerows(a)
def steiner(x):return np.eye(3)*np.dot(x,x)-np.outer(x,x)
def sym(m):return {'I'+i+j:m[a,b] for a,i in enumerate('xyz')for b,j in enumerate('xyz')if a<=b}
poses=json.loads(Path('poses.json').read_bytes())
geo={x['id']:x for x in rd('integrals')}
b={x['id']:x for x in rd('upper/bom')+rd('lower/bom')}
index={r['id']:int(r['index'])for r in rd('readback')}
ex=rd('upper/extra')+rd('lower/drive')
assert len(b)==len(index)==801
vec=lambda x:np.array([float(x[k])for k in 'xyz'])
def book():
 allrows=[]
 for x in list(b.values())+ex:
  k=x['id'];u=x.get('accounted_by','')
  if x['status']=='in_drive_residual':u='residual_'+k[0]+k[2]
  if not x['grams'] and not u and k in b:m='unknown'
  elif u:m='included'
  else:m='estimated'
  cen=x.get('case',k if k in b else '')
  def grams(v):return x.get('net'+v,x['grams'])
  allrows.append(dict(id=k,STEP_index=index.get(k,''),category=x['category'],name=x.get('name',k),state=m,g220=grams('220'),g230=grams('230'),accounted_by=u,position=cen or 'body_point',model='point'if k not in b else 'shape',material=x.get('material',''),detail=x['status'],source=x['source']))
 return allrows
def calculate():
 rows=book();out('BOM',rows)
 assert len(rows)==len(set(r['id']for r in rows))==813
 assert all(r['accounted_by'] in {j['id']for j in rows if j['state']=='estimated'}for r in rows if r['state']=='included')
 mass=[];gaps=[];sub=[]
 for name,d in poses.items():
  for v in ['220','230']:
   for frame,W in [('body',np.eye(4)),('world',np.array(d['world']))]:
    items=[]
    for r in rows:
     if r['state']=='included':continue
     id=r['id'];k=r['position']
     if k=='body_point':
      z=next(x for x in ex if x['id']==id);p=vec(z);I=np.zeros((3,3));T=W
     else:
      T=W@np.array(d['T'][k]);q=geo[k if k in geo else k[1:]];p=vec(q)
      I=np.array([float(q['i'+i+j])for i in 'xyz'for j in 'xyz']).reshape(3,3) if r['model']=='shape' else np.zeros((3,3))
     R=T[:3,:3];p=R@p+T[:3,3];I=R@I@R.T
     if r['state']=='unknown':
      if v=='220':gaps.append(dict(scene=name,frame=frame,id=id,x=p[0],y=p[1],z=p[2],**sym((I+steiner(p))*1e-9)))
      continue
     items.append((float(r['g'+v]),p,I,id))
    m=sum(q[0]for q in items);c=sum(a*p for a,p,i,k in items)/m
    C=sum(a*(i+steiner(p-c))for a,p,i,k in items)*1e-9
    test=(sum(a*(i+steiner(p))for a,p,i,k in items)-m*steiner(c))*1e-9
    assert np.max(abs(test-C))<1e-10
    eig,V=np.linalg.eigh(C)
    assert eig[0]>0 and eig[0]+eig[1]>=eig[2]
    mass.append(dict(scene=name,frame=frame,drive_g=v,count=len(items),estimated_g=m,x=c[0],y=c[1],z=c[2],**sym(C),I1=eig[0],I2=eig[1],I3=eig[2]))
    if name=='E0' and frame=='body' and v=='220':
     for a,p,i,k in items:sub.append(dict(id=k,m_g=a,x=p[0],y=p[1],z=p[2],**sym((i+steiner(p-c))*a*1e-9)))
 out('properties',mass);out('unweighed',gaps);out('E0_contributions',sub)
if __name__=='__main__':calculate()

