from pathlib import Path
import csv,hashlib,math,json
if not __debug__:raise RuntimeError()
b=Path(__file__).resolve().parent
def rows(p):
 with (b/p).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def val(r,k):
 v=float(r[k]);assert math.isfinite(v);return v
if (b/'SHA256.txt').exists():
 h={}
 for x in (b/'SHA256.txt').read_text().splitlines():
  a,p=x.split('  ',1);assert p not in h and (b/p).resolve().is_relative_to(b);h[p]=a
  assert hashlib.sha256((b/p).read_bytes()).hexdigest().upper()==a,p
 print(len(h),'file identities OK')
def total(q,k):return sum(int(x[k])for x in q)
a=rows('calls65.csv');m=rows('meter.csv')
assert len(a)==2148==len(set((r['folder'],r['label'],r['id'])for r in a))
assert total(m,'steps')==10324 and total(m,'elastic')==2136 and total(m,'failed')==total(a,'failed')==82
assert sum(i['category']=='abort'for i in a)==26
for r in a:
 p=b/r['folder']/r['label']/(r['id']+'.npz')
 if r['category']=='tangent':assert (b/r['folder']/r['record']).exists()
 else:assert p.exists()==(r['failed']=='0')
for n in ('17','19'):
 tab=rows('whole'+n+'.csv')
 assert [int(r['tick'])for r in tab]==list(range(1,514))
 assert all(val(r,'ok') and val(r,'df')<=1e-4 and val(r,'dh')<.01 and val(r,'pk')<=80 and val(r,'mu')<=.45 and val(r,'gap')>=-1e-9 and val(r,'maxdeg')<51 and val(r,'margin')>0 for r in tab)
 assert abs(val(tab[210],'right'))<1e-10 and abs(val(tab[510],'right')-1.5)<1e-10
 d=[r for r in rows('distribution.csv')if r['n']==n]
 assert len(d)==515 and sum(val(r,'pk0')>80 for r in d)==54 and all(val(r,'railErr')<1e-8 and val(r,'preserved')<1e-7 and val(r,'pk')<=80 for r in d)
 print(n,min(val(i,'margin')for i in tab))
for name in ('corrected','highspin'):
 t=rows(name+'.csv')
 assert len(t)==12 and all(val(r,'margin')>0 and val(r,'df')<=1e-4 and val(r,'dh')<.01 and val(r,'rail')<1e-8 for r in t)
assert len(rows('baseline/ticks.csv'))==2062 and len(rows('touch/cases.csv'))==2268
assert [int(r['completed']) for r in rows('touch/overall.csv')]==[324,324,244,309,108,0,0]
assert len(rows('inputs.csv'))==439 and all('..'not in Path(x['relative']).parts for x in rows('inputs.csv'))
print('PASS archive',len(a),total(m,'failed'))
