from pathlib import Path
import csv,math
def read(f):return list(csv.DictReader(Path(f+'.csv').open(encoding='utf-8-sig')))
def log(f,k):return [line.split() for line in Path(f+'.log').read_text(encoding='utf-8-sig').splitlines() if line.startswith(k)]
p=read('P9E');assert len(p)==14
assert abs(sum(float(x['grams'])for x in p)-146.46417)<1e-4
q=read('pairs9');assert len(q)==39 and max(float(x['vol'])for x in q)<1e-6
r=read('reach');assert len(r)==24 and max(float(x['hit'])for x in r)<1e-6
z=log('reach9','cone');assert len(z)==6 and max(abs(float(x[-1]))for x in z)<1e-6
z=log('reach9','driver');assert len(z)==6 and all(x[-2:]==['0','0']for x in z)
z=log('build9','nut');assert len(z)==6 and all(abs(float(x[2])-math.pi*(3.68**2-2.9**2))<1e-6 and float(x[3])<1e-6 for x in z)
z=log('shell9','missing');assert len(z)==18 and all(abs(float(x[-1]))<1e-6 for x in z if x[2]!='-31.98')
print('14 solids, mass, 39 assembly pairs, 24 tool sweeps, six holders, seats and relief bands OK')
for p in [1526,1602.332]:print('at load',p,'seat head',p/(math.pi*(3.68**2-2.9**2)),'average tail',p/(math.pi*(2.3**2-1.5**2)))

