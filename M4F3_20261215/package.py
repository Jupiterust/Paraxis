from pathlib import Path
import hashlib,json,zipfile
d=Path(__file__).resolve().parent;e=d.parent
def digest(b):return hashlib.sha256(b).hexdigest().upper()
z=d/'F3_review.zip';m=d/'SHA256.txt'
items={p for p in d.rglob('*') if p.is_file() and p not in [z,m]}
assert not any(p.name.startswith('~') for p in items) and not z.exists()
m.write_text(''.join(digest(p.read_bytes())+'  '+p.relative_to(d).as_posix()+'\n' for p in sorted(items)),encoding='utf8')
items.add(m)
base=e/'M4F_followup_20261215'
items.update([base/'SHA256.txt',e/'M4E_20261214/BOM.csv',e/'M4E_20261214/contact_risk.csv',e/'M4C_20261214/template.html.in',e/'F0F1_S_01/contact.py',e/'M4F_20261214/JP.md'])
for line in (base/'SHA256.txt').read_text().splitlines():
 v,n=line.split('  ',1);assert digest((base/n).read_bytes())==v
 items.add(base/n)
for n,v in json.loads((d/'J_inputs.json').read_bytes()).items():
 assert digest((e/n).read_bytes())==v
 items.add(e/n)
for line in (d/'copy.tsv').read_text().splitlines():
 n,p,v=line.split('\t');assert digest((e/p).read_bytes())==v
 items.add(e/p)
with zipfile.ZipFile(z,'x',zipfile.ZIP_DEFLATED) as pack:
 for p in sorted(items):pack.write(p,p.relative_to(e).as_posix())
with zipfile.ZipFile(z) as pack:
 assert pack.testzip() is None and len(set(pack.namelist()))==len(pack.namelist())==len(items)
 for x in pack.namelist():assert digest(pack.read(x))==digest((e/x).read_bytes())
print(len(items),z.stat().st_size,digest(z.read_bytes()))

