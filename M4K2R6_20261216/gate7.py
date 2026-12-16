from pathlib import Path
import csv,re
root=Path(__file__).resolve().parent
def get(k,n):
 with (root/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def peak(r,k):return max(abs(float(x[k])) for x in r)
def eq(x,y):assert abs(x-y)<.0051,(x,y)
for k,n,w in [('Apairs',881,'volume'),('Fpairs',881,'volume'),('corepairs',130,'v'),('light/P7Aaudit',95,'V'),('adapter',8,'overlap')]:assert peak(get(k,n),w)<1e-6
for ver,tag in [('K07A','A'),('K07W','F')]:
 v=get(tag+'volume',200);assert len(set(q['k']for q in v))==200 and peak(v,'delta')<.01 and abs(sum(float(q['delta'])for q in v))<.01
 w=get(ver+'_fit',26576);assert min(float(x['d'])for x in w)>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
 print(ver,'volume and sampled clearance OK')
for name,grams,stress in [('P7A',144.665,115.50),('P7W',141.126,283.26)]:
 eq(sum(float(x['grams'])for x in get('light/'+name,20)),grams)
 eq(peak(get('light/'+name+'densechallenge',276),'peak'),stress)
assert '66 renders OK' in (root/'renderA.log').read_text()
assert (root/'contact.log').read_text().count('23.84468824')==12
q=get('profiles',16);assert sum(int(x['samples'])for x in q)==3800 and not peak(q,'unmatched')
for k,n in [('flange/witness',312),('flange/results',52),('dp/summary',20),('grid',24),('relief',60),('before',690),('after',690),('after_die',32)]:
 get(k,n)
v=get('coupled',33792);assert len(set((x['i'],x['m'],x['f'],x['K'],x['gap'],x['rho'])for x in v))==33792
t=get('tube',4224)
eq(peak([q for q in t if q['a']=='0.5' and q['group']=='challenge'],'P'),2346.73)
assert peak(get('dp/summary',20),'err')<1e-6
with (root/'dp/secondary.csv').open()as f:assert sum(1 for line in f)==66001
for p in root.rglob('*.md'):
 for x in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
  if x.startswith('../M4K2R5_'):continue
  if not x.startswith('http'):assert (p.parent/x).is_file(),x
print('Report paths and numerical summaries OK. Engineering study only.')
