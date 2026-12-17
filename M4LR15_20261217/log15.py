from audit15 import *
for l in (base/'SHA256.txt').read_text().splitlines():
 h,k=l.split('  ',1);assert hashlib.sha256((base/k).read_bytes()).hexdigest().upper()==h
print('L14 originals matched',len((base/'SHA256.txt').read_text().splitlines()))
for k,field in [('audit','bal'),('audit','law'),('diff','error'),('catch','energy'),('energy','err'),('assembly','res'),('lead','res'),('reinstall','res')]:
 a=read(k); print(k,len(a),field,max(abs(float(z[field]))for z in a))
for k in ['assembly','lead','reinstall']:
 v=read(k);print('max p',max(float(t['peak'])for t in v))
for t in read('matchSummary'):print(t['Et'],t['deg'],t['h'],t['noGuarantee'],t['minFit'])
for t in read('budget')[-2:]:print(t)
print('L15 independent checks from stored data. Read gate.py for validation.')
