from meter import *
import numpy as np
m=j('A',P/'signed.json')
for k,p in m.items():
 p=Path(p)
 if p.suffix=='.json':
  a=j('A',p);print(k,list(a)[:50])
  if k.startswith(('02_','A_Q1','A_450','A_四','03_')): 
   for name,val in a.items():print(' ',name,str(val)[:125])
 if p.suffix=='.csv':cs=list(csv.DictReader(io.StringIO(txt('A',p))));print(cs[0],cs[-1])
q=Path(m['C_同点原始向量.npz']).parent
print('q1files',[a.name for a in q.glob('*')]);s=one('A',BASE,'*空间协调降足与偏航窗口效率');print('files2',[a.name for a in s.glob('*')])
z=np.load(io.BytesIO(src('A',q/'CD_同点力学矩阵.npz')));print([(i,z[i].shape) for i in z]);print(z['A'][:,:9],z['b'],z['motor'][:,:9],z['gravity'])
