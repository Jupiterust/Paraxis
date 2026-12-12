from meter import *
m=j('A',P/'sources.json');a=Path(m['六输入、秩、配载与物理速度']);q=Path(m['Q₁几何与滚动']);w=j('A',a)
for k in ['Q1_static','rank','inverse_map','rank_argument','row_keys','forward_basis_with_air_free_rotor','closed_basis','input_caps']:print(k,str(w[k])[:1100])
for k in ['C_轮带力变量索引.json','D_独立配载.json','CD_原向量与门限复核.json','交付_SHA256.json']:
 z=j('A',q.parent/k);print(k,list(z)[:18] if isinstance(z,dict) else str(z)[:200]);print(str(z)[:850])
for k in ['bounds_space.py','audit_domains.py']:
 v=txt('A',a.parent/k);print(k,'lines',[(i+1,s) for i,s in enumerate(v.splitlines()) if any(t in s for t in ('np.load','row_keys','scaled','sfile','spaces','坐标','矩阵','axis_'))][:32])
print(txt('A',Path(m['同帧十二轴与角度']))[:360])
