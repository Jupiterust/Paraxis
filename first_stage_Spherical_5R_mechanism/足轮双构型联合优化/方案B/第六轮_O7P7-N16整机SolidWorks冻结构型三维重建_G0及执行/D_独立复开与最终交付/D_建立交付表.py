import sys, json, shutil, csv, hashlib, math, collections, os, zipfile
from pathlib import Path
p=Path.cwd();c=p.parent/'C_十配置';b=p.parent/'B_共同E0';n=p/'独立复开'/'Native';dest=p/'D';dest.mkdir(exist_ok=True)
def read(f):return json.loads(Path(f).read_text('utf-8-sig'))
def dump(f,d):Path(f).write_text(json.dumps(d,ensure_ascii=False,indent=2),'utf8')
def hash_file(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest().upper()
def table(f,ls):
 with open(dest/f,'w',encoding='utf-8-sig',newline='') as o:
  w=csv.DictWriter(o,fieldnames=list(dict.fromkeys(k for v in ls for k in v)));w.writeheader()
  for v in ls:w.writerow({k:json.dumps(x,ensure_ascii=False) if isinstance(x,(list,dict)) else x for k,x in v.items()})
def publish():
 m=read(c/'C_逐配置数学回测目标.json'); old=read(c/'C_原生依赖及指纹.json'); e0=read(b/'B_实体特征测量.json'); book=[json.loads(t) for t in (p/'D_流水.jsonl').read_text('utf8').splitlines() if t.strip()]
 allrows=[]; checks=[]; motors=[]; gaprows=[]; sig={}; pathlog=[]; events=[]; native_manifest=[]; reps=0
 for cfg,math in m.items():
  d=read(p/('D_判定_'+cfg+'.json'));pair=read(p/('D_白名单_'+cfg+'.json'))
  prev=e0 if cfg=='E0' else read(c/('C_判定_'+cfg+'.json'))['rows']
  pc={v['item']:v for v in prev if v['item'] in math['angles_deg']}; assert len(pc)==12
  for phase in ['before_save','reopen']:
   s=read(p/('D_状态_'+cfg+'_'+phase+'.json')); assert s['active']==cfg and s['needs_rebuild'] in ([0] if phase=='before_save' else [0,1]) and not s['feature_diagnostics'] and len(s['instances'])==113
   assert sum(not v['suppressed'] for v in s['top'])==1
   for x in s['instances']:assert Path(x['path']).resolve().is_relative_to(n.resolve()) and Path(x['path']).is_file() and x['fixed_instance'] and x['suppression']==2
   pathlog.append(dict(config=cfg,read=phase,active=s['active'],parent=s['parent'],parent_path=s['parent_path'],resolved=113,intentionally_suppressed=[x['name'] for x in s['top'] if x['suppressed']],zero_unexplained=True,subassembly_classification='配置专用定姿子装配，其他十个定姿子装配有意抑制',original_raw_path='原始读回/D_状态_'+cfg+'_'+phase+'.json'))
  current=[t for t in book if t.get('key')==cfg]
  saved=next(t for t in current if t['event']=='rebuilt_saved')
  opens=[t for t in current if t['event']=='opened' and t['case']=='reopen'];assert len(opens)==1 and opens[0]['error']==0 and saved['saved']
  diagpath=p/('D_复开原生状态诊断_'+cfg+'.json')
  diag=read(diagpath)['states'] if diagpath.is_file() else []
  checks.append(dict(config=cfg,source_key=math['source_key'],native_pose_read=d['config'],instances=113,deliberately_suppressed=10,reopen_error=opens[0]['error'],reopen_warning=opens[0]['warning'],save_error=saved['error'],save_warning=saved['warning'],resolve_native=saved['resolve'],rebuild_native=saved['rebuild'],before_save_after_explicit_full_rebuild=read(p/('D_状态_'+cfg+'_before_save.json'))['needs_rebuild'],immediate_reopen_NeedsRebuild2=s['needs_rebuild'],additional_cold_reopen_after_explicit_rebuild=diag[-1]['doc_ext_status'] if diag else '',additional_diagnostic_status='独立复开后已显式重建' if diag else '未进行该补充复测',acceptance='离散几何与错误码通过；独立打开自动标记待重建',feature_diagnostics=0,geometry_checks=len(d['rows']),geometry_pass=d['counts'].get('通过',0),axis_count=sum(t.get('type')=='active' for t in d['rows']),queried_pairs=len(pair),resolved_part_files=len(set(x['path'] for x in s['instances'])),source_contact_label=math['contact']))
  for r in d['rows']:
   obj=dict(config=cfg,source_key=math['source_key'],**r);allrows.append(obj)
   if r.get('type')=='active':
    first=pc[r['item']];motors.append(dict(config=cfg,source_key=math['source_key'],axis=r['item'],physical_role=r['role'],first_stage='B' if cfg=='E0' else 'C',math_target_deg=r['target'],first_native_deg=first['actual'],reopened_native_deg=r['actual'],difference_two_native_deg=r['actual']-first['actual'],math_error_deg=r['error'],reading_allowance_deg=r['reserve'],tolerance_deg=r['tolerance'],pass_status=r['status'],feature=r['method']))
   if '最低点'in r['item'] or r['unit']=='rad':events.append(obj)
  for q in pair:gaprows.append(dict(config=cfg,source_key=math['source_key'],**q,change_mm=q['distance_mm']-q['prior_mm'],geometric_category='有意设计接触' if q['slot']==1 else '冻结形体分离' if q['distance_mm']>1e-6 else '零附近，需要判断'))
 refs=read(p/'D_依赖最终读回.json');paths=[Path(x).resolve() for x in refs[1::2]]
 assert len(set(paths))==89 and all(x.is_relative_to(n.resolve()) and x.is_file() for x in paths)
 for f in old['files']:
  src=n.parent/f['file']; sha=hash_file(src)
  if src.name!='Paraxis_O7P7_N16_W0_11配置.SLDASM':assert sha==f['sha256'],src
  native_manifest.append(dict(path=f['file'],bytes=src.stat().st_size,sha256=sha,C_original_sha256=f['sha256']))
 for name,rows in [('复开验收表.csv',checks),('十二轴两次读数.csv',motors),('实体及签批误差表.csv',allrows),('白名单复测.csv',gaprows),('定姿关键事件.csv',events)]:table(name,rows)
 can=all(x['geometry_checks']==x['geometry_pass'] for x in checks)
 assert can and len(checks)==11 and len(motors)==132 and len(gaprows)==88
 assert all(abs(x['change_mm'])<=.02 for x in gaprows)
 dump(dest/'依赖与状态索引.json',{'active_project_files':89,'each_configuration':pathlog,'used_reference_paths_absolute':list(map(str,paths)),'resolved_root':str(n.resolve()),'accepted_new_process':read('D_新会话开机验收.json'),'W0_only':True})
 dump(dest/'原生文件清单.json',native_manifest)
 reserves=[t for t in book if t['event']=='reserve']
 totals=dict(kernel=sum(t.get('kernel',0) for t in reserves),pairs=sum(t.get('pair',0) for t in reserves),retries=sum(t.get('retry',0) for t in reserves),geometric_rows=len(allrows),pass_geometry=sum(t['status']=='通过' for t in allrows),axis=len(motors),max_angle_error=max(x['math_error_deg'] for x in motors),max_repeat_angle=max(abs(x['difference_two_native_deg']) for x in motors),max_pair_offset=max(abs(t['change_mm']) for t in gaprows),manifest_files=len(native_manifest),references=len(paths),master_hash=next(t['sha256'] for t in native_manifest if t['path'].endswith('_11配置.SLDASM')))
 dump(dest/'终检摘要.json',totals)
 print(json.dumps(totals,ensure_ascii=False))
if __name__=='__main__':publish()