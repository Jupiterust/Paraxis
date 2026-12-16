from pathlib import Path
import csv
def rows(k,n):
 with Path(k+'.csv').open(encoding='utf-8-sig')as f:
  d=list(csv.DictReader(f))
 assert len(d)==n,(k,len(d))
 return d
for k,n,field in [('tool10',60,'hit'),('plunge',48,'hit'),('margin10',12,'miss'),('pairs10',39,'vol')]:
 assert max(abs(float(x[field]))for x in rows(k,n))<1e-6
for k,n in [('stress10',372),('slices',186),('split',24)]:
 print(k,len(rows(k,n)))
assert abs(sum(float(t['grams'])for t in rows('P10A',14))-146.260332)<.00001
z=Path('verify.log').read_text(encoding='utf-8-sig').splitlines()
assert len([r for r in z if r.endswith(' 0 0')])==21
assert len([r for r in z if r.startswith('seat') and abs(float(r.split()[-1])-13.08913)<1e-4])==6
print('checks OK')
v=rows('shellcheck',60)
assert sum(int(t['n'])for t in v)==6*(19*6+79*2)
