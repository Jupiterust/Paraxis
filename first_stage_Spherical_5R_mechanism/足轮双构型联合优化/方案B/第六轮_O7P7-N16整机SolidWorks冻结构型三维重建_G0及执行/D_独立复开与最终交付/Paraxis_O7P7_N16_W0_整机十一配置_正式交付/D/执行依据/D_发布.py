from D_建立交付表 import *
def release():
 audit=read(dest/'终检摘要.json')
 first=read('D_新会话开机验收.json'); m=read(c/'C_逐配置数学回测目标.json')
 with (dest/'复开验收表.csv').open(encoding='utf-8-sig') as f: summary=list(csv.DictReader(f))
 with (dest/'定姿关键事件.csv').open(encoding='utf-8-sig') as f: events=list(csv.DictReader(f))
 q=[r for r in events if r['config']=='Q1_K012' and r['unit']=='rad'][0]
 header="""# Paraxis O7P7–N16 整机 SolidWorks 冻结构型三维重建验收报告

## 打开与选择姿态

请先解压整个 ZIP，保持目录关系，在 SolidWorks 中打开 `Native/Paraxis_O7P7_N16_W0_11配置.SLDASM`。默认打开 E0。切换命名配置即可查看双足站立、双侧卸载、单足抬升、四轮与三轮支撑。负责人观察页含 E0 安装剖面、十态总览，以及 W0 和部件质量记录。

## D 包独立复开结果

"""
 header+=f"本次从 C 包 SHA-256 `BD5589AFA1A27CECC7BFADCE9724AB6A883895778D7C3540FC971C5461258DF9` 解出 90 个原生文件。核实身份后清空 B/C 自有研究会话中的项目文档，新启动 SolidWorks 进程 {first['pid']}，确认起始文档数为 0。每次只开新目录主装配，逐个切换、全解析、重建和保存，再关闭全部文档至 0，以默认打开选项重新打开同一主装配。11 次均恢复刚保存的具名配置。每次活动顶层只有对应的一个定姿子装配，其中 113 个固定实例全解析，其他十个顶层有意抑制。所有访问的原生引用均在新目录。最后一次以 E0 保存，并再次独立打开确认。\n\n"
 header+="|配置|数学源键|D 实测通过|十二轴|归档接触事件|\n|---|---|---:|---:|---|\n"
 for t in summary:header+=f"|{t['config']}|{t['source_key']}|{t['geometry_pass']}/{t['geometry_checks']}|{t['axis_count']}/12|{t['source_contact_label']}|\n"
 header+=f"""
D 包 {audit['geometric_rows']} 项数值检查通过。每配置从当次复开的主装配重新读取 61 个关键刚体变换、六个足底或轮体的实体最低点、八个白名单最近距离，另核查全部 113 实例的文件、解析、固定及抑制状态。零件局部柱面及平面基准来自与交付零件指纹一致的既有面数据。Q₁ 微航向还在复开后直接反读左轮外柱面，得到 {float(q['actual']):.13e} rad，签批反读误差上限为 1×10⁻⁶ rad，数值区间保持负号。132 个有向主动轴的最大数值目标差为 {audit['max_angle_error']:.8g}°，与 B/C 首次读数的最大差为 {audit['max_repeat_angle']:.8g}°。数学侧持载及格力身份均以归档源键关联。

同键件对从各侧选择夹具设计接触和三项较紧可测件对，累计复测 88 项；近零设计接触保留原类别。已测件对与 B/C 首次原生读数的最大差为 {audit['max_pair_offset']:.8g} mm。原 18 槽完整白名单中，各配置仍有四个足板端眼壳—耳板槽缺少冻结耳板实体。完整名单和原件证据附入，既有横桥/CPE 的 −0.343750 mm 保守包络未分离继续登记。冻结简化支承桥当前几何与 CPE 的距离应按所查姿态和实体定义读取。

## 交付边界

本包把冻结数学模型重建为 11 个独立定姿的 W0 原生装配。BOM 记录零件表示类别与质量来源；15 kg 为冻结数学账。工程夹持承载、防转、支承、实际装拆及工具空间待验证。足轮完整双向切换、步内连续承载、全程机械避让仍由各自专项取证。D₁、P₀、P₁ 没有已生成的构型；本包仅含具名的 11 姿态。

11 个配置的原生重建返回成功，保存前 NeedsRebuild2 均为 0，保存和复开错误码及警告码均为 0。刚独立复开时，每个配置的文档级 NeedsRebuild2 均为 1，表示有非冻结特征待重建；主装配树逐项错误为空，所有几何比较仍通过。另对 E0、I_L_080、Wheel_450、Q1_K012 四个配置各作一次冷启动补查，显式执行完整重建后均回到 0，其余七个配置未做此项补测。此项按“复开可用，原生状态带条件”登记。打开后可使用 Ctrl+Q 完整重建。未将补查写回，以保留明确经过各次复开的同一发布版本。

C 包的首次 I_L_064 默认抑制异常在 C 包内修正。D 包在独立会话对此配置完成相同复开程序。D 启动前脚本编译曾提示未用字段，经删除后进入 CAD；该编译期间计时持续，CAD 调用为零。第一次离线总表因假定复开状态为零触发断言，其后按原生枚举和原始读数修正验收表。归档后的脚本、原始读数、引用索引与分项计数可供复核。

最终主装配 SHA-256 为 `{audit['master_hash']}`；安装树 89 个依赖均在本包，自包含原生文件共 90 项。D 包内核调用 {audit['kernel']}/1200，白名单件对 {audit['pairs']}/88，CAD 重试 {audit['retries']}/4。数学求解、研究姿态新增均为 0。项目累计数学求解仍为 12,377／24,000 次，原完整区间证书 1 项，整机 0 晋级。
"""
 (dest/'最终验收报告.md').write_text(header,'utf8')
 sources={}
 def tag(prefix,file):sources[prefix+'/'+file.name]=file
 def tree(base,prefix):
  for f in sorted(base.rglob('*')):
   if f.is_file():sources[prefix+'/'+f.relative_to(base).as_posix()]=f
 for f in read(dest/'原生文件清单.json'):sources[f['path']]=n.parent/f['path']
 tree(p/'交付资料','交付资料')
 for f in sorted(dest.iterdir()):
  if f.is_file() and f.name!='交付文件指纹.json':tag('D',f)
 for pattern in ['D_状态_*.json','D_逐实例实测_*.json','D_足轮材料最低点_*.json','D_白名单_*.json','D_判定_*.json','D_Q1_胎环原生轴.json','D_依赖最终读回.json','D_新会话开机验收.json','D_复开原生状态诊断_*.json']:
  for f in p.glob(pattern):tag('D/原始读回',f)
 for fname in ['D_native.cs','D_run.ps1','D_prepare.py','D_实体验收.py','D_建立交付表.py','D_发布.py','D_input_names.json','D_input_root.json','D_input_selected.json','D_input_pairs.json']:tag('D/执行依据',p/fname)
 sources['D/执行依据/D_内核流水_至封包前.jsonl']=p/'D_流水.jsonl'
 for fname in ['B_实体特征测量.json','B_原生面读回.json','B_主动连杆和辅助轮面读回.json','B_第二轮架杆原生数据.json','B_同版定姿与原生引用终检.json']:tag('源记录/E0',b/fname)
 for fname in ['C_判定_*','C_足轮材料最低点_*','C_逐实例实测_*','C_逐配置数学回测目标.json','C_原生依赖及指纹.json','C_执行封账.json','C_几何近零及工程缺口.json','C_十配置完整误差表.csv','C_白名单汇总.csv','C_构造位姿.tsv']:
  for f in c.glob(fname):tag('源记录/C',f)
 for f in (p.parent).glob('G0_放行卡.md'):tag('源记录',f)
 for f in (p.parent).glob('A_E0原生刚体注册与双侧接口.json'):tag('源记录',f)
 fp=[dict(path=k,bytes=v.stat().st_size,sha256=hash_file(v)) for k,v in sources.items()]
 dump(dest/'交付文件指纹.json',fp);sources['D/交付文件指纹.json']=dest/'交付文件指纹.json'
 z=p/'Paraxis_O7P7_N16_W0_整机十一配置_正式交付.zip'
 with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as pack:
  for name,f in sources.items():pack.write(f,name)
 with zipfile.ZipFile(z) as pack:
  assert pack.testzip() is None and len(pack.namelist())==len(sources)
  for d in fp:
   buf=pack.read(d['path']);assert len(buf)==d['bytes'] and hashlib.sha256(buf).hexdigest().upper()==d['sha256']
  for name in ['负责人观察页.md','E0五视图/01_整机正视.png','D_逐实例注册及自由度.csv','D_历史原件发布前指纹核验.csv']:
   assert '交付资料/'+name in pack.namelist(),name
 print(z.name,z.stat().st_size,hash_file(z),len(sources),flush=True)
if __name__=='__main__':release()