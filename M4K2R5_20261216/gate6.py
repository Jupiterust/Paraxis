from pathlib import Path
import csv, re, json, hashlib, math
base=Path(__file__).resolve().parent
def rows(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r))
 return r
def maxv(r,k):return max(abs(float(x[k])) for x in r)
def close(x,y):assert abs(x-y)<.00501,(x,y)
for name,n,field in [('Fpairs',709,'volume'),('pairs',503,'volume'),('corepairs',183,'v'),('path/audit',57,'V'),('seat/insert',44,'vol'),('seat/pairs',20,'vol')]:
 assert maxv(rows(name,n),field)<1e-6
 print(name,n,'overlap check passed')
v=rows('Fvolume',176)
assert len({i['k']for i in v})==176 and maxv(v,'delta')<.01 and abs(sum(float(i['delta'])for i in v))<.01
for name,n in [('K06',6313),('K06F',6743)]:
 s=rows(name+'_fit',26576)
 assert len({(v['scene'],v['side'],v['a'],v['b'])for v in s})==26576
 assert len({(v['scene'],v['side'])for v in s})==22 and sum(v['method']=='fcl' for v in s)==n
 assert min(float(v['d'])for v in s)>.09999
 print(name,n,'mesh distances, 22 discrete states')
a=rows('profiles',16);assert sum(int(q['samples'])for q in a)==5496 and maxv(a,'unmatched')==0
assert '66 renders OK' in (base/'render.log').read_text()
close(sum(float(i['grams'])for i in rows('K06_parts',116)),1213.48)
for table,vals in [('before',[108.18,200.19,72.91,142.10]),('after',[94.58,171.92,66.23,128.50])]:
 s=rows(table,594)
 for j,p in enumerate('CD'):
  for t,c in enumerate(['foot','challenge']):
   close(maxv([x for x in s if float(x['r'])<=22.99 and x['j']==p and x['group']==c],'sig'),vals[2*j+t])
print('Mass and arm station envelopes passed')
for name,n in [('joint/witness',16),('joint/keys',96),('joint/cases',1248),('joint/preload',144),('seat/partial',144),('path/load6',4224),('path/ear6',8448),('single_face',96)]:rows(name,n)
assert 'load, seat, preload, witnesses pass' in (base/'audit.log').read_text()
for q in rows('balance',180):assert abs(float(q['RA'])+float(q['RB'])-float(q['R']))<1e-6
a=rows('split',7040);b=rows('interfaces',1408)
assert len(set((x['i'],x['m'],x['share'],x['gap_um'])for x in a))==7040
for g,vals in [('foot',[720.87,640.90,526.82,393.41,386.31]),('challenge',[1749.97,1671.07,1553.40,1359.75,1093.14])]:
 for d,p in zip([0,2,5,10,40],vals):close(maxv([x for x in a if x['group']==g and int(x['gap_um'])==d],'P18'),p)
 print(g,'split peak checks passed')
s=rows('single',20400)
for g,n,h,j in [('foot',5640,1059,0),('challenge',960,465,305)]:
 a=[x for x in s if x['group']==g];t=.95*maxv(a,'T');r=[x for x in a if abs(float(x['T']))>t]
 assert len(r)==n and min(float(x['otherExtra']) for x in r)>0
 assert sum(float(x['slotRoom'])<0 for x in r)==h and sum(float(x['innerRoom'])<0 for x in r)==j
 print(g,n,'single-tongue high cases:',h,j)
for p in base.rglob('*.md'):
 for link in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
  if link.startswith('../M4K2R4_'): assert (Path('E:/Paraxis')/link[3:]).is_file()
  elif not link.startswith('http'):assert (p.parent/link).is_file(),link
print('Report paths checked. Candidate only. No manufacturing release.')
