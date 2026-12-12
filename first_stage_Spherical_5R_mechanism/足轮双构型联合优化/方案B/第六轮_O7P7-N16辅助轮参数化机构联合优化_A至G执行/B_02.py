from base import *
m,q,w,v,sc,cs=cfg('B');r=j('B',Path(m['02_五模型八分支速度提升及对偶.json']));reference=j('B',Path(m['03_同任务效率载荷与工程接口.json']))['w0_and_KI'];res={}
for model,lab in [('W0','K0'),('KI','KI')]:
 for cfgname,side in [('Q1_K012','R'),('Q1_K012','L'),('Wheel_450','R')]:
  reserve('B',cfgname+side,model+' explicit',1,3)
  card=next(z for z in cs if z['配置']==cfgname and z['侧']==side);out=dict(center_mm=json.loads(card['轮心世界mm']),gap_mm=float(card['最低点对地高mm']))
  if cfgname=='Q1_K012' and side=='R':
   if model=='W0':
    os_,rows,GG,MM,MT=raw('B',w,v);old=a(w['rank']['physical_constraint']);out['matrix_diff']=float(np.max(abs(old-GG)))
    BB=a(w['closed_basis']);out['act_reg']=float(np.max(abs(MM@BB-a(w['actuator_coeff_rad']))));out['metric_reg']={k:float(np.max(abs(t@BB-w['metric_coeff'][k]))) for k,t in MT.items()}
    core=dict(obj=[dict(V=o['V'],S=o['S'],om=o['om'],upper=[g[0] for g in o['upper']]) for o in os_],M=MM,metrics=MT,rows=rows)
    save('B',P/'base_matrix.json',plain(core))
   sel=[x for x in w['row_keys'] if x['kind']=='等式' and not(model=='KI' and x['key'].startswith('WA-R/') and x['key'].endswith('横向'))];M=a([x['row'] for x in sel]);B=a(w['forward_basis_with_air_free_rotor']);out.update(rank=int(np.linalg.matrix_rank(M)),null_closure=float(np.max(abs(M@B))),caps=w['input_caps'],reference=reference,source_rows=[x['key'] for x in sel]);assert out['rank']==17
  res[model+cfgname+side]=out
 print(model,res[model+'Q1_K012R'])
save('B',P/'B_冻结回归.json',plain(res))
