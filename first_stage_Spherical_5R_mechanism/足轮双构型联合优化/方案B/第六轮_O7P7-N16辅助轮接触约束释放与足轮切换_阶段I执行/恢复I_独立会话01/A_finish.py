from meter import *
m={k:Path(v) for k,v in j('A',P/'sources.json').items()};q=j('A',m['Q₁几何与滚动']);w=j('A',m['六输入、秩、配载与物理速度']);f=j('A',m['同任务阈值证书']); csvrows=lambda path:list(csv.DictReader(io.StringIO(txt('A',path))))
reserve('A','11 configurations in one stable source, same 22 cards','configs',11,11);reserve('A','22 interface keys','cards',22,22);reserve('A','one Q1 + B11','anchor',1,1)
cards=csvrows(m['W0 两侧接口卡']);assert len(cards)==22 and len({(v['配置'],v['侧']) for v in cards})==22 and len({v['配置'] for v in cards})==11
cad=j('A',m['W0 v1.0a 发布校验']);cp=m['W0 v1.0a 发布校验'].parent;zb=src('A',cp.parent/cad['corrected_release']);assert hashlib.sha256(zb).hexdigest().upper()==cad['corrected_sha256'];reopen=txt('A',cp/'最终验收报告.md');assert '警告码均为 32' in reopen
sd=m['Q₁几何与滚动'].parent;wd=m['六输入、秩、配载与物理速度'].parent
ck=[]
for d,names in [(sd,['C_轮带力变量索引.json','D_独立配载.json','CD_原向量与门限复核.json','CD_两结果六维扳手.csv','C_同点原始向量.npz','D_同点原始向量.npz']),(wd,['bounds_space.py','audit_domains.py','B_见证全部窗口速率.csv'])]:
 manifest=j('A',d/'交付_SHA256.json')
 for n in names:
  raw=src('A',d/n);assert len(raw)==manifest[n]['bytes'] and hashlib.sha256(raw).hexdigest().upper()==manifest[n]['sha256'].upper()
  ck.append({'file':str(d/n),'source_manifest':str(d/'交付_SHA256.json'),'sha256':manifest[n]['sha256']})
slot=j('A',sd/'C_轮带力变量索引.json');assert slot==w['wheels'];assert q['only_mode']=='K012' and w['key']==q['key'] and w['reference_progress']==17/1024
fr=w['Q1_static']['C']['force_rows'];assert fr==w['Q1_static']['D']['force_rows'] and len(fr)==len(slot)==6
assert [k['wheel'] for k in slot]==['WM-L','WM-R']+['WA-R']*4;by_pt=[dict(**z,F_N=v) for z,v in zip(slot,fr)];assert all(tuple(x['world_point'])==tuple(y) for x,y in zip(slot[2:],q['contacts'][3]['tread_positions_m']));assert q['contacts'][1]['force_slots']==0
stat=j('A',sd/'D_独立配载.json'); assert stat['call']['status']==0 and stat['WA_L_each_zero']
f0=next(x for x in f if x['domain']=='D2' and x['case']['id']=='B02')
ars=csvrows(m['同帧十二轴与角度']);wt=csvrows(sd/'CD_两结果六维扳手.csv');ph=j('A',m['四轮运动副及驱动来源']);cert=j('A',m['B11 符号证书'])
save('A',P/'01_W0基线与接口源键.json',dict(gate='I-A PASS',task_sha='BDD98102BB476117B7361A2C8F6C4F096B4ED26200A8A1540B06CF376E2CB482',source_sha_verification='11/11 signed references matched; source manifests verified for additional used rows; matched archive zip, prior accounting and this session remain separate',inputs=m and {k:str(v) for k,v in m.items()},extra_integrity=ck,configs=list(dict.fromkeys(v['配置'] for v in cards)),cards=cards,static=stat['three_wheel_lower_N'],forces_by_material_world_N=by_pt,torques=ars,wrenches=wt,capacity_margins=w['Q1_static'],wheels=q['contacts'],wheel_cards=ph,source_rows=w['row_keys'],reference_rank=w['rank']['point_geometry_rank'],q1_geometry_key=q['key'],all_foot_slots=[2,720,3],free_air_phase=q['nominal_phases']['WA-L'],endpoint=q['target_quantities'],input_caps=w['input_caps'],b_fixed=w['b_fixed'],F0_archive=f0['range'],B11_archive=cert['yaw_nonpositive_implies_collective_b_upper'],CAD_zip_sha=cad['corrected_sha256'],reopen='警告32；4项冷启动补查恢复，其余7配置未补测；本次仅从已发布CAD和逐侧接口卡读回。'))
print('F0',f0['range'],list(f0),str(f0.get('witness'))[:200]);print('rank',[(k, (len(v),len(v[0]) if isinstance(v[0],list) else '') if isinstance(v,list) and v else str(v)[:120]) for k,v in w['rank'].items()]);print('wrench',wt[0]);print('B02 fields sample',[(k,str(v)[:230]) for k,v in f0.items() if 'witness' in k or 'unit' in k or 'speed' in k])
