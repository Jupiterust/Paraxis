from meter import *
from legacy import indexed,probe
def rows0(n):
 t=[Path(v['path']) for v in indexed.values() if Path(v['path']).name==n]
 assert len(t)==1,n
 p=t[0]; probe(p);return p.read_text('utf-8-sig').splitlines()
def show(n,f,N):
 s=rows0(n);i=next(i for i,v in enumerate(s) if v.startswith(f))
 print('\n'.join(s[i:i+N]))
with reserve('read','历史主动N16原矩阵的弹簧禁用路径'):
 show('r62_detailed.py','def best_yaw_twists',36)
 show('n16_model.py','def prepare',71)
 show('n16_model.py','def evaluate',71)
