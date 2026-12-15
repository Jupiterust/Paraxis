from pathlib import Path
import hashlib,zipfile,json
d=Path(__file__).resolve().parent
e=d.parent
f=e/'M4F_20261214'
def sha(b):return hashlib.sha256(b).hexdigest().upper()
out=d/'F2_review.zip';manifest=d/'SHA256.txt'
files={p for p in d.rglob('*') if p.is_file() and p not in (out,manifest)}
assert all(not p.name.startswith('~') for p in files)
manifest.write_text(''.join(f'{sha(p.read_bytes())}  {p.relative_to(d).as_posix()}\n' for p in sorted(files)),encoding='utf8')
files.add(manifest)
for n in ['J_inputs.json','checks.json']:
 data=json.loads((d/n).read_bytes())
 for k,v in data.get('inputs',data).items():
  assert sha((e/k).read_bytes())==v.upper()
  files.add(e/k)
files.update(e/line.split('\t')[1] for line in (d/'copy.tsv').read_text().splitlines())
files.update(f/line.split('  ',1)[1] for line in (f/'SHA256.txt').read_text().splitlines())
assert all(p.is_file() for p in files)
with zipfile.ZipFile(out,'x',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(files):z.write(p,p.relative_to(e).as_posix())
with zipfile.ZipFile(out) as z:
 assert len(set(z.namelist()))==len(z.namelist())==len(files) and z.testzip() is None
 for n in z.namelist():assert sha(z.read(n))==sha((e/n).read_bytes())
 print(len(files),out.stat().st_size,sha(out.read_bytes()))
