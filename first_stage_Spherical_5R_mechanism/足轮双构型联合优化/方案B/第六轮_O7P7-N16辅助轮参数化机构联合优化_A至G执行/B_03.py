from base import *
m,q,w,v,sc,cs=cfg('B');ref=j('B',Path(m['03_同任务效率载荷与工程接口.json']))['w0_and_KI'];res={}
for typ,config,side in [('KI','Q1_K012','R'),('W0','Q1_K012','L'),('W0','Wheel_450','R'),('KI','Q1_K012','L'),('KI','Wheel_450','R')]:
 reserve('B',config+side,typ+' explicit',1,3);c=next(r for r in cs if r['配置']==config and r['侧']==side);res[typ+config+side]=dict(gap_mm=float(c['最低点对地高mm']),center=json.loads(c['轮心世界mm']))
 if typ=='KI' and side=='R' and config=='Q1_K012':
  oo,rows,G,M,met=raw('B',w,v);B=a(w['closed_basis']);sel=[r for r in rows if r['kind']=='等式' and not(r['key'].startswith('WA-R/') and r['key'].endswith('横向'))];ma=a([r['row'] for r in sel]);out=dict(KI_rank=int(np.linalg.matrix_rank(ma)),W0_KI_common_kernel_residual=np.max(abs(G@B)),matrix_max_diff=np.max(abs(G-a(w['rank']['physical_constraint']))),metric_reg={k:np.max(abs(x@B-w['metric_coeff'][k])) for k,x in met.items()},actuator_reg=np.max(abs(M@B-a(w['actuator_coeff_rad']))),ref=ref);print(out)
  save('B',P/'base_matrix.json',plain(dict(obj=[dict(V=o['V'],S=o['S'],om=o['om'],upper=[g[0] for g in o['upper']]) for o in oo],M=M,met=met,rows=rows,rank_reg=out)))
save('B',P/'B_冻结回归.json',plain(res))
