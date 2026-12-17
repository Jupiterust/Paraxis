"""Incremental weighing for the sixteen unweighed representations only."""
from massM import rd,out,sym,steiner
import numpy as np,sys,csv
from pathlib import Path
def update(file,save):
 table=list(csv.DictReader(open(file,encoding='utf-8-sig')))
 gaps=rd('unweighed')
 if len(table)!=16 or {x['id']for x in table}!={x['id']for x in gaps}:raise ValueError('unknown, missing or duplicate ID')
 add={x['id']:float(x['grams'])for x in table if x['grams'].strip()}
 for x in table:
  if x['id']in add:
   a=add[x['id']]
   if not(x['source'].strip() and np.isfinite(a) and a>0):raise ValueError(x['id'])
 records=[]
 for r in rd('properties'):
  def center(z):return np.array([float(z[k])for k in 'xyz'])
  def matrix(z):return np.array([[float(z['I'+'xyz'[min(i,j)]+'xyz'[max(i,j)]])for i in range(3)]for j in range(3)])
  m=float(r['estimated_g']);p=m*center(r);H=matrix(r)+m*steiner(center(r))*1e-9
  for q in gaps:
   if q['frame']==r['frame'] and q['scene']==r['scene']and q['id'] in add:
    g=add[q['id']];p+=g*center(q);H+=g*matrix(q);m+=g
  c=p/m;I=H-m*steiner(c)*1e-9
  I1,I2,I3=np.linalg.eigvalsh(I)
  records.append(dict(scene=r['scene'],frame=r['frame'],drive_g=r['drive_g'],still_unweighed=16-len(add),conditional_g=m,x=c[0],y=c[1],z=c[2],**sym(I),I1=I1,I2=I2,I3=I3))
 with open(save,'x',encoding='utf-8-sig',newline='')as w:
  writer=csv.DictWriter(w,list(records[0]));writer.writeheader();writer.writerows(records)
 return records
if __name__=='__main__':update(*sys.argv[1:])
