from pathlib import Path
import csv,json,hashlib,zipfile,collections,sys,os,ctypes
from datetime import datetime,timezone
from C_汇编交付 import p,load,h,base,dump,count_ledger
def rd(f):return list(csv.DictReader(Path(f).open(encoding='utf-8-sig')))
s=rd('C_十配置汇总.csv'); m=rd('C_十配置完整误差表.csv'); a=rd('C_十二轴实测.csv'); gaps=rd('C_白名单汇总.csv'); W=load('C_原生依赖及指纹.json');l,r=count_ledger()
checked=[v for v in l if v['event']=='configuration_verified']
assert {d['key'] for d in checked}==set(W['configs']) and len(checked)==11
assert sum(int(x['passed']) for x in s)==3211 and sum(int(x['checks_pending_or_failed']) for x in s)==0
assert len(a)==120
unique=collections.Counter(q.get('category') or q['status'] for q in gaps)
K=sum(x.get('kernel',0) for x in r);P=sum(x.get('pair',0) for x in r);R=sum(x.get('retry',0) for x in r)
ref=[v for v in W['files'] if v['file'].endswith('_11配置.SLDASM')][0]
baseline=[v for v in W['files'] if v['file'].endswith('/Paraxis_O7P7_N16_W0.SLDASM')][0]
assert baseline['sha256']=='DE031D5E5600ED89EF45A399544EA62BC8F2CCB05F32F3A02F9A048172289BFA'
def values(n):
 return max(float(t['error']) for t in m if t['unit']==n)
text=f"""# Paraxis O7P7–N16 整机冻结构型 C 包验收页

主装配 `Native/{Path(ref['file']).name}` 共 11 个命名配置。打开主装配后在配置管理器中双击任一配置。当前保存配置为 E0。CAD 表示采用 11 套独立定姿子装配，每个定姿含 113 个固定刚体实例，共用 78 个冻结零件文件；动力学、连续运动配合、承载与装拆需另行验证。

任务书原稿 SHA-256 为 `8C77287F6AD45E67ED63F77FD0E752EE76C82D5D825AB929970A153829FAC6BC`。B/E0 子装配 SHA-256 为 `{baseline['sha256']}`。C 版主装配 SHA-256 为 `{ref['sha256']}`。JP 对四项安装布置的原始确认已关联 C 流水。

## 配置及读数

| 配置 | 数学源键 | 原生几何检查通过 | 接触角色（数学归档） |
|---|---|---:|---|
|E0|I/A_C_000|B 包已验，本轮回切核对 113 实例|双足贴地|
"""
for d in s:text+=f"|{d['config']}|{d['source']}|{d['passed']} / {d['checks']}|{d['contact_role']}|\n"
text+=f"""
10 个新增展示配置共读回 1,130 个实例变换、120 个有向主动轴角、60 组真实足底或胎面最低点。3,211 项数值比较通过。一般位置和距离项目的最大实测与归档差为 {values('mm'):.8g} mm，角度项目最大差为 {values('deg'):.8g}°。同一装配全部写入后逐个回切 11 个配置，均仅解析对应一个定姿子装配及其 113 个实例。配置复制和抑制状态在本会话完成复查。D 包独立目录复开另行登记。

四个 080 构型的物理弱足均实际离地 5 mm。轮式构型两足最低 21.779031 mm。Q₁ 左、右足分别为 11.141362 与 21.779031 mm，左辅轮最低点为 20.450585 mm，双主轮及右辅轮停在零附近。Q₁ 另在当次配置中直接读取左主轮半径 83.5071878102 mm 的外圆柱及其世界轴，反算航向 −5.82465607781947×10⁻⁶ rad，带联立数值余量后的区间全部位于负侧。数学力值和接触角色随源键保存；CAD 此次验证的是位置、方向与几何间隙。

实例坐标从活动主装配实际读取。实体特征沿用哈希相同的原生零件面记录，并通过本轮实际组件变换转换到世界系；足底及胎面最低点使用各配置的原生实体极值查询。差值、数值预留、允差、基准、物理侧和测量方法逐行记载于完整误差表。计入预留的验收仅涵盖冻结模型的数值复现。W0 两侧永久参考卡、逐配置位置和近邻查询另表附入。每姿态维持原来的零件分类、78 零件的版本及 E0 的实体BOM，数学质量仍为 50 项 15 kg。

## 件对与工程缺口

360 个白名单槽位中，320 项取得原生构件间距离和最近点，另外 40 项均因四个足板端对应耳板缺少冻结实体暂留待设计。最小距离接近零的条目依组件角色归类，数据表保留所有有向最近点坐标（m）和距离（mm）。既有横桥/CPE 的 −0.343750 mm 属于数学保守包络未分离。白名单仅涵盖离散姿态与已有实体外形，不能从本轮距离推定全程避让、实际装拆或足底载荷交接。W1/W2/W3 保留备选，实际装配沿用 W0。

## 装配纠正与执行额度

I_L_064 首次新配置因新子装配被 SolidWorks 默认抑制而中断。该配置使用一次恢复机会，重新启用同一已写入、已定位的子装配，随后完整测量并在十套均写入后回切复查。最终回切前的离线文件存在性检查曾因 Windows PowerShell 脚本编码中断；转换脚本编码后运行，首次预检没有触发 CAD。全部异常仍留档。

C 包共 {K} / 3000 次内核、{P} / 800 次件对查询及 {R} 次 CAD 恢复，逐配置计数见汇总。外部单调计时及持久化流水随交付附录收口。新增数学求解 0，新研究姿态 0；此处十个配置均复现既有归档。第六轮累计 12,377 / 24,000 次，原证书 1 项，整机 0 晋级。
"""
Path('C_负责人验收页.md').write_text(text,encoding='utf8')
# Published version contains only resolved native artifacts and auditable C/E0 records.
z=p/'Paraxis_O7P7_N16_W0_十一配置_C包审阅.zip'
sources={}
for d in W['files']:sources[d['file']]=p/d['file']
for f in [*p.glob('C_*.json'),*p.glob('C_*.csv'),*p.glob('C_*.md'),*p.glob('C_*.tsv'),*p.glob('C_*.py'),*p.glob('C_*.cs'),*p.glob('C_*.ps1'),*p.glob('C_*.png')]:
 if not any(w in f.name for w in ['在制','配置状态','执行封账']):sources['C/'+f.name]=f
for tag in ['B_原生面读回.json','B_主动连杆和辅助轮面读回.json','B_第二轮架杆原生数据.json','B_实例原生读回.json','JP_E0/E0_W0双侧接口.json','JP_E0/E0_CAD实体BOM.csv','JP_E0/E0_原生依赖清单.json']:
    sources['E0参考/'+Path(tag).name]=base/tag
sources['C/C_流水_至主装配回切.jsonl']=p/'C_流水.jsonl'
with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=2) as file:
    for name,f in sources.items():file.write(f,name)
with zipfile.ZipFile(z) as file:
    assert file.testzip() is None
    for d in W['files']:assert hashlib.sha256(file.read(d['file'])).hexdigest().upper()==d['sha256']
print('C ZIP',z.name,z.stat().st_size,h(z),len(sources), K,P,R,flush=True)
