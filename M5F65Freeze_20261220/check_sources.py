import hashlib,csv,json,zipfile
from pathlib import Path
b=Path(__file__).resolve().parent
root=Path('E:/Paraxis')
old=root/'M5F65_20261220'
backup=Path('D:/Paraxis_Backups/M5F65_20261220_091422')
def sha(x):return hashlib.sha256(x).hexdigest().upper()
def check():
 data=list(csv.DictReader((b/'inputs.csv').open(encoding='utf-8-sig')))
 for r in data:
  p=root/r['relative']
  assert p.is_relative_to(old) and sha(p.read_bytes())==r['sha256'] and p.stat().st_size==int(r['bytes'])
 for line in (backup/'SHA256.txt').read_text().splitlines():
  h,fn=line.split('  ',1)
  assert sha((backup/fn).read_bytes())==h
 with zipfile.ZipFile(backup/'M5F65_increment.zip')as z:
  assert sha(z.read(old.name+'/M5F65_review.zip'))==sha((old/'M5F65_review.zip').read_bytes())
 source={fn:h for h,fn in (line.split('  ',1)for line in (old/'SHA256.txt').read_text().splitlines())}
 source['SHA256.txt']=sha((old/'SHA256.txt').read_bytes())
 with zipfile.ZipFile(old/'M5F65_review.zip')as z:
  assert len(z.namelist())==len(source)==2541
  for fn,h in source.items():assert sha(z.read(fn))==sha((old/fn).read_bytes())==h
 print('PASS disk, zip, D backup',len(data),len(source))
if __name__=='__main__':check()
