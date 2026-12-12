from pathlib import Path
import json,hashlib,zipfile,csv,os,ctypes
from collections import Counter
import numpy as np
w=Path.cwd();jp=w/'JP_E0';read=lambda n:json.loads((w/n).read_text('utf-8-sig'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
q=read('B_同版定姿与原生引用终检.json'); meta=read('../A_E0原生刚体注册与双侧接口.json')
components=q['components'];idx=read('B_最终原生显示及质量索引.json');mes=read('B_实体特征测量.json')
assert q['config']=='E0' and len(components)==113 and set(components)==set(idx['components'])
for k,c in components.items():
 assert c['fixed_pose'] and np.max(np.abs(np.array(c['tf'])-idx['components'][k]['transform']))<1e-12
refset={Path(x).resolve() for x in q['dependencies'][1::2]};nodes={Path(x['path']).resolve() for x in components.values()};assert nodes<=refset and all(x.is_file() and (w/'Native').resolve() in x.parents for x in refset)
geom=Path(q['file']);native_hash=sha(geom)
mtypes={};vm={}
for r in (w/'B_实施实例.tsv').read_text('utf8').splitlines():
 v=r.split('\t');mtypes[v[0]]=v[-1]
for s in 'LR':mtypes[s+'.CPE_other']='简化功能实体'
with (jp/'E0_CAD实体BOM.csv').open('w',encoding='utf-8-sig',newline='') as f:
 wt=csv.writer(f);wt.writerow(['实例','物理类别','相对引用','配置','定姿固定','SW抑制状态码','CAD体质量kg','CAD密度kg/m3','材料','质量覆盖','数学质量处理'])
 for k,c in components.items():
  p=Path(c['path']); mass=idx['parts'][p.stem];wt.writerow([k,mtypes[k],str(p.relative_to(w/'Native')),q['config'],c['fixed_pose'],c['suppression'],mass['mass_kg'],mass['density'],mass['material'],mass['overridden'],'数学15 kg独立；代理及无可信材料项不计入实物质量认证'])
r=read('B_定姿白名单件对.json');fk=read('B_第二轮架杆原生数据.json')
for row in r:
 slot=row['slot'];side=row['side']
 if slot==1: row['status']='内圆与指定外圆设计接触，双侧数值间隙接近零';row['additional']=q['additional']
 if slot==2:
  f=next(x for x in fk['gaps'] if x['a']==side+'clamp2');row['additional']=f;row['status']='新增分叉支杆最近面已测。另一分叉与主杆同体，单杆区与分叉边界按注册站位区别'
 if slot in (17,18):row['status']='耳板未定型，交参考眼心与销向。实际耳板最近面与交体量待证'
 if slot==3: row['status']='E0横桥起段简化外形对CPE间距；保守代理历史下界仍独立'
(jp/'E0_白名单36槽.json').write_text(json.dumps(r,ensure_ascii=False,indent=1),'utf8')
cards={}
for side in 'LR':
 raw=next(i for i in meta['E0'][side]['W0'] if i['wheel']=='WA-'+side);obs=next(x for x in mes if x['side']==side and x['item']=='aux_wheel.center');gap=next(x for x in mes if x['side']==side and x['item']=='aux_wheel.gap')
 cards[side]=dict(source='I/A_C_000',host=raw['host'],host_center_m=raw['host_center_m'],host_ax=raw['host_axis'],center_mm=obs['actual'],axis_world=raw['E0']['axis'],radius_mm=1000*raw['radius_m'],width_mm=40,ground_gap_mm=gap['actual'],shaft=raw['shaft_proxy_mm'],material_bound=raw['tyre_proxy_mm'],nearest_rods_mm=[x['distance_mm'] for x in r if x['side']==side+'.' and x['slot'] in (11,12)],interface='固定共同横销，胎带外端面作为轴向界；实际快拆与连接件占用仍待设计',allowed_volume='当前仅测E0白名单件对。完整连续邻件排除、工具空间及替代轮均待另审。')
(jp/'E0_W0双侧接口.json').write_text(json.dumps(cards,ensure_ascii=False,indent=1),'utf8')
ledger=[json.loads(l) for l in (w/'B_流水.jsonl').read_text('utf-8-sig').splitlines() if l.strip()]
reserve=[x for x in ledger if x.get('event',x.get('ev'))=='reserve'];retry=[x for x in ledger if x.get('event')=='retry'];pair=[x for x in reserve if x.get('pair')];assert len(reserve)<=2000 and len(pair)<=80 and len(retry)<=8
review=jp/'E0_负责人验收页.md'
review.write_text(f"""# O7P7–N16 · 共同 E0 安装意图审阅

数学源键 I/A_C_000。原生主装配 Paraxis_O7P7_N16_W0.SLDASM，配置 E0，SHA-256 为 `{native_hash}`。本轮实测 {len(components)} 个定位实例，{len(nodes)} 种原生零件；SolidWorks 解析的全部 {len(refset)} 个依赖均落在独立 Native 研究副本。

## JP 确认项目

1. 对照 [整机正视](01_整机正视.png) 和 [整机侧视](02_整机侧视.png)，确认 800 mm 共同站姿的整机布置。机身以髋安装基准示意，参考电机为八台髋部驱动的历史外形。W0 固定双带辅助轮按同侧轮架装配。
2. 对照 [CPE 剖视](03_CPE局部安装剖视.png)，确认全部受力脚落在主轮上方、分叉前的 Ø12 单杆上。两段夹持面 z=224～228、230～234 mm，分叉端名义留边 0。已将左右两副轮架各自的两条分侧杆全部列入原生主装配。
3. 对照 [公共输出端视](04_公共输出轴端视.png)，确认双驱动背靠背、各自朝外、公共轴线平行主轮，中心距 120 mm。两侧法向站位偏置 24 mm。
4. 对照 [足踝传力局部](05_足踝传力局部.png)，确认两足各两根长杆跨主轮两侧，曲柄半径 24 mm、初相 135°，杆眼距 315.706431 mm，支承链 Pitch→I→Roll→S、有向轴间偏置 +14 mm。脚端耳板以眼心和销向保留安装接口，耳板外形及真实承载仍待设计。

五张图以最终原生装配的显示三角面作尺寸一致的正投影和截线展示；第三张切过物理左侧 CPE 的真实显示面。精确尺寸取独立原生圆柱面、端面、轴和实例变换，图面像素仅作观察。

## 测量和证据

72 行原生特征测量覆盖四根杆的两端眼心、两侧低站安装带和宿主轴、双输出轴方向、12 个有符号主动角、两侧轮心、轮地间隙和足底接触等。归档数值与全精度 CAD 反读最大位置或尺寸差约 1.61×10⁻¹³ mm，最大角差约 8.53×10⁻¹⁴°。读回中轴线与端面取交、投影和夹角独立计算；铰心轴与截面近正交，物理方向由零位及壳体至曲柄的实际位移判定。检查脚本采用 10⁻⁶ mm 或 10⁻⁶° 数值预留。该预留是理想解析曲面的算术比较口径，未进行 CAD 内核独立计量标定。全表按此口径在签批门限内。真实装配、设计间隙、强度与持续输出待后续工程取证。

E0 两足底最低点在数学地面，主轮胎面离地约 137.446 mm、W0 辅轮约 462.153 mm。冻结标签两足各 73.575 N。横桥 E0 简化起段距本侧 CPE 约 2.000 mm；历史代理保守下界 −0.343750 mm 保留原证据等级。内圆与 CPE 接触面数值间隙约 2.8×10⁻¹⁴ mm，按名义接触登记。分叉端夹环到另侧分叉实体的 E0 距离约 1.410 mm。研究壳体、压杆、销轴与夹环的显示尺寸属于占用包络或简化体。已记录两侧共36个件对槽位，两侧各两个实际耳板待定。完整设计、实际装拆和各配置相互转换仍待复核。

B包累计 {len(reserve)} / 2000 内核请求，其中 {len(pair)} / 80 件对查询，{len(retry)} / 8 次重试。首次会话在第584次内核请求失联，改在新的独立会话分批保存。第一版少显示了 AA2_CPE_other，最终版已经补齐并读取两侧分叉实体及间隙。各包累计时钟以 B_流水.jsonl 的 B_open 和 B_close 为准。每个原件封装使用实际解析路径。B版包尚未进行D包规定的独立解包复开。

本页对应五图和上述同一 SHA-256。由 JP 确认四项安装意图后，可进入 C 包其余十个归档配置。
""",'utf8')
rows=[]
for p in sorted([geom,*refset]):rows.append(dict(path=p.relative_to(w/'Native').as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
(jp/'E0_原生依赖清单.json').write_text(json.dumps(rows,ensure_ascii=False,indent=1),'utf8')
with zipfile.ZipFile(w/'Paraxis_O7P7_N16_W0_E0_负责人审阅.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
 for r in rows:z.write(w/'Native'/r['path'],'Native/'+r['path'])
 for p in jp.iterdir():
  if p.is_file():z.write(p,'审阅/'+p.name)
 for n in ['B_实体特征测量.json','B_原生面读回.json','B_主动连杆和辅助轮面读回.json','B_第二轮架杆原生数据.json','B_同版定姿与原生引用终检.json']:z.write(w/n,'测量/'+n)
with zipfile.ZipFile(w/'Paraxis_O7P7_N16_W0_E0_负责人审阅.zip') as z:
 assert z.testzip() is None
 for r in rows:assert hashlib.sha256(z.read('Native/'+r['path'])).hexdigest().upper()==r['sha256']
print('published',len(nodes),len(refset),native_hash,len(reserve),len(pair),len(retry),sha(w/'Paraxis_O7P7_N16_W0_E0_负责人审阅.zip'))
f=ctypes.c_longlong();counter=ctypes.c_longlong();ctypes.windll.kernel32.QueryPerformanceFrequency(ctypes.byref(f));ctypes.windll.kernel32.QueryPerformanceCounter(ctypes.byref(counter));first=ledger[0];assert f.value==first['frequency'];seconds=(counter.value-first['tick'])/f.value
with (w/'B_流水.jsonl').open('a',encoding='utf8') as fd:
 fd.write(json.dumps(dict(event='B_close',tick=counter.value,frequency=f.value,seconds=seconds,kernel=len(reserve),pairs=len(pair),retry=len(retry),status='提交 JP 同版 E0 审阅，C 关闭',assembly_sha256=native_hash),ensure_ascii=False)+'\n');fd.flush();os.fsync(fd.fileno())
print('B elapsed',seconds)