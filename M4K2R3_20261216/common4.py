from pathlib import Path
import sys,os
d4=Path(__file__).resolve().parent
prev=Path(os.environ.get('K03','E:/Paraxis/M4K2R2_20261216'));sys.path.insert(0,str(prev))
from integrate import *
check(prev/'SHA256.txt','462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
def put(n,rows):g.put(n,rows) if g.out==d4 else write4(n,rows)
def write4(n,rows):
 with (d4/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def boltgroup():
 return np.array([[16*math.cos(a),0,16*math.sin(a)] for a in np.arange(6)*math.pi/3])
def seat(j,i):
 m=mnum(j,i);return np.linalg.inv(frameM(ref,'L',j,i))@ms(ref,'L',m,phase[m])
def bolt(r,p,l,h):return g.cyl(r,p[2],h-l,p[0],l,(0,1,0))
def holes(j,i,s):
 T=seat(j,i)
 for p in boltgroup():s=g.cut(s,g.tx(bolt(2.15,p,-.6,7.1),T))
 assert valid(s)[:2]==(1,True)
 return s
def screws():
 # actual blind threads not modeled, end anchored on existing motor surface
 return {str(i):g.union(bolt(2,p,-.5,7),bolt(3.75,p,7,9.2)) for i,p in enumerate(boltgroup())}
def flag(h):return 'foot' if h<96 else 'challenge' if 98<=h<170 else '450' if h>=172 else 'Q1'
def loads():
 r=readcsv(prev/'flange.csv')
 for a in r:
  F=np.array([float(a['F'+k]) for k in 'xyz']);M=1000*np.array([float(a['M'+k]) for k in 'xyz'])
  yield int(a['i']),a['j'],int(a['k']),int(a['share']),F,M
