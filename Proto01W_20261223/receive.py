from pathlib import Path
import csv,hashlib,zipfile,collections
if not __debug__:raise RuntimeError
p=Path('E:/Paraxis_Walk_20261222/06_dynamics/W33')
def sha(b):return hashlib.sha256(b).hexdigest()
def h(k):return sha((p/k).read_bytes())
def read(k):return list(csv.DictReader((p/(k+'.csv')).open(encoding='utf-8-sig')))
manifest={k:s for s,k in [x.split('  ',1)for x in (p/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()]}
assert len(manifest)==305
manifest['SHA256.txt']=h('SHA256.txt')
z='Walk_W33_joint.zip'
assert h(z)==(p/'Walk_W33_joint.sha256').read_text().split()[0]=='27b3cfa66919e540836fe0cdb0eaa11d22b37bcd0998d423f5bebff7963a426d'
with zipfile.ZipFile(p/z) as f:
 assert len(f.namelist())==len(manifest) and set(f.namelist())==set(manifest)
 for k,s in manifest.items():
  assert h(k)==s==sha(f.read(k)),k
a=read('status33');b=read('failures33')
assert len(a)==len({r['tag']for r in a})==114 and all(r['release']=='0'for r in a)
assert collections.Counter(r['result']for r in a)=={'fail':95,'partial':19}
assert len(b)==95 and {r['tag']for r in b}=={r['tag']for r in a if r['result']=='fail'}
with open('received.csv','w',encoding='utf-8-sig',newline='')as f:
 w=csv.DictWriter(f,'tag plan mass kg tick axis peak result release'.split(),extrasaction='ignore');w.writeheader();w.writerows(a)
with open('external.csv','w',encoding='utf-8-sig',newline='')as f:
 w=csv.writer(f);w.writerow(['relative','original','sha256'])
 for k in 'REPORT.md HANDOFF.md REPRO.md status33.csv failures33.csv SHA256.txt Walk_W33_joint.sha256 sync35.csv'.split():w.writerow(['W33/'+k,str(p/k),manifest[k] if k in manifest else h(k)])
print('PASS W33 ZIP and 306 members. fail 95 partial 19. 0 release.')

