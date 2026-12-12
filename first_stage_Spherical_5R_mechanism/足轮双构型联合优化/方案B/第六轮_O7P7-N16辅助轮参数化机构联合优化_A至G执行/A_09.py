from meter import *
import numpy as np
m=j('A',P/'signed.json');q=Path(m['C_同点原始向量.npz']).parent;cad=Path(m['最终验收报告.md']).parents[2]
sc=j('A',cad/'C_十配置'/'C_上部与姿态锚点.json')['configs'];s=sc['Q1_K012'];print(s['sides']['R'])
geo=j('A',q/'B_唯一端点四项改善与滚动.json');print('geo',list(geo));p=j('A',q/'A_唯一目标与接触键.json');print('plan',list(p))
w=j('A',Path(m['A_Q1速度和三域.json']));print('met',w['metric_coeff']);print('material',w['material'][0].keys());print('reg',w['rank'].keys());print('roi', [r['key'] for r in w['row_keys']])
a=j('A',Path(m['02_五模型八分支速度提升及对偶.json']));print('r',a['physical_regressions']['K0'].keys())
r=j('A',Path(m['03_同任务效率载荷与工程接口.json']));print('common',r['common_input'])
cv=list(csv.DictReader(io.StringIO(txt('A',Path(m['D_W0双侧22张定姿接口记录.csv']))))); force=[np.load(io.BytesIO(src('A',Path(m[key]))))['x'].tolist() for key in ('C_同点原始向量.npz','D_同点原始向量.npz')];assert len(cv)==22 and len(set(x['配置'] for x in cv))==11 and force[0]==force[1]
save('A',P/'01_参数源键字典.json',dict(cad_cards=cv,presets='冻结任务书II及IV；W0,K0/KI直接对应W0物理轴',common=r['common_input'],historical_loads=r['per_point'],archived_vectors=force,metrics=w['metric_coeff_enclosure'],world_registration='Q₁/右侧宿主，左侧反射与CPE姿态传播;mm/rad',static_ideal='W0零切向比较档，消除真实摩擦未知的依赖。自研轮理想零被动阻力；若分体重力不同以显式质量平衡条件作有标签比较。',solver='HiGHS dual simplex / IPM independent; iteration cap 500, time limit 25s; geometry tolerance follow source and conditioning, else unresolved',registers={key:str(p) for key,p in m.items()}))
