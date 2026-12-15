from pathlib import Path
import numpy as np
d=Path(__file__).resolve().parent
r=d/'R';r.mkdir()
for n in ['geometry.json','copy.tsv','J_inputs.json']:(r/n).write_bytes((d/n).read_bytes())
for p in d.glob('r_*.tsv'):
 out=[]
 for line in p.read_text().splitlines():
  tag,t,*q=line.split('\t')
  if tag=='E_bolt':
   a=np.array(q,float);a[9:12]+=a[3:6]*(-1 if t.endswith('-1') else 1)*.00025
   line='\t'.join([tag,t]+list(map(str,a)))
  out.append(line)
 (r/p.name).write_text('\n'.join(out)+'\n')
s=(d/'make.cs').read_text().replace('M4F3','M4F3R').replace('"H_"','"I_"').replace('Directory.GetParent(root).FullName','Directory.GetParent(root).Parent.FullName')
for a,b in [('6.015,4.565','6.012,4.561'),('6.86,33)','6.86,33.1)'),('6.8,4.56,6.91,8.91','6.6,4.56,6.91,8.91'),('2.5,25,33.1','2.5,27.1,33.1'),('6.7,33.1,35.1','6.1,33.1,34.8'),('34.15,36','34.05,36'),('k*6.4','k*6.65'),('6.4*k','6.65*k'),('1.5,-15.65,-3.65','1.5,-15.65,-4.65'),('1.5,8.2','1.5,7.0'),('9.65,-6.5,6.5,2,49','9.65,-5.5,5.5,2,49'),('box(-9.65,-1.8,-9.6,9.6','box(-9.65,-3,-9.6,9.6')]:
 assert a in s,a
 s=s.replace(a,b)
(r/'make.cs').write_text(s)
(r/'make.ps1').write_text((d/'make.ps1').read_text().replace('M4F3]','M4F3R]').replace(str(d),str(r)))

