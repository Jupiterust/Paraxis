from meter import *
import numpy as np
m=j('A',P/'signed.json');q=Path(m['C_同点原始向量.npz']).parent
print('q1files',[a.name for a in q.glob('*')]);s=one('A',BASE,'*空间协调降足与偏航窗口效率');print('files2',[a.name for a in s.glob('*')])
z=np.load(io.BytesIO(src('A',q/'CD_同点力学矩阵.npz')));print([(i,z[i].shape) for i in z]);print(z['A'][:,:9],z['b'],z['motor'][:,:9],z['gravity'])
a=j('A',Path(m['A_Q1速度和三域.json'])); print({k:str(v)[:150] for k,v in a.items()})
s=next(BASE.glob('*SolidWorks冻结构型三维重建_G0及执行'));aa=j('A',s/'C_十配置'/'C_上部与姿态锚点.json'); print(aa.keys());print(str(aa)[:800])
for name in m:
 if name.startswith('Paraxis_') and 'v1.0a_' in name and '正式研究' in name:print('\n'.join(x for x in txt('A',Path(m[name])).splitlines() if 'W2' in x and ('初样' in x or '理想例' in x)))
