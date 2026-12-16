from pathlib import Path
import numpy as np, csv,json,hashlib
from math import pi,sqrt
from itertools import product
root=Path("E:/Paraxis")
log={}
def file(path,digest):
 raw=(root/path).read_bytes();h=hashlib.sha256(raw).hexdigest().upper()
 assert h==digest,(path,h,digest)
 log[str(path)]=h
 return raw.decode('utf-8-sig')
def loader(prefix,digest):
 m={v[66:]:v[:64] for v in file(prefix+'/SHA256.txt',digest).splitlines()}
 return lambda a:file(prefix+'/'+a,m[a])
k8=loader('M4K2R7_20261216','844B712CA0AA3823380707EB5B7474ABF4C9A788B39DCFB6314398D36BDE0AEC')
k7=loader('M4K2R6_20261216','9D2F601F21193283507340A704C7AEC177B7902D6E3DE2D2F05045441EB75C75')
for f in ['pin/offset8.py','pin/pin8.py','key/key8.py']: k8(f)
for f in ['pin/source.json','key/sources.json']:
 for key,h in json.loads(k8(f)).items():log[key]=h
def parse(t):return list(csv.DictReader(t.splitlines()))
def rd(a):return parse(file(a,log[a]))
def save(name,rows):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)

