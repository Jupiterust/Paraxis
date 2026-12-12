from pathlib import Path
import csv, hashlib, json, re, shutil, zipfile, collections
g=Path(__file__).resolve().parents[1];d=Path(__file__).resolve().parent;b=next(g.glob('B_*'));c=next(g.glob('C_*'));h=next(g.parent.glob('*数学数据交接_待联合审核'));dest=d/'交付资料';dest.mkdir(exist_ok=True)
def J(p):return json.loads(p.read_text('utf-8-sig'))
def csvr(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wcsv(name,rows):
    with (dest/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def txt(name,s):(dest/name).write_text(s.strip()+'\n','utf8')
def sha(p):
    hh=hashlib.sha256()
    with p.open('rb') as f:
        while chunk:=f.read(1024*1024):hh.update(chunk)
    return hh.hexdigest().upper()
def document_proof():
    rows=[];cache={}
    def test(f,expect,source):
        f=f.resolve()
        if f not in cache:
            cache[f]=(sha(f),f.stat().st_size) if f.is_file() else ('',None)
        real,n=cache[f]
        rows.append({'群组':source,'原件路径':str(f),'字节数':n,'归档SHA256':expect.upper(),'实读SHA256':real,'结论':'一致' if real==expect.upper() else '不一致或缺失'})
    book=next(g.parent.glob('*任务书待联合审核/*SolidWorks冻结构型三维重建*任务书*v1.0*待三方*.md'))
    test(book,'8C77287F6AD45E67ED63F77FD0E752EE76C82D5D825AB929970A153829FAC6BC','三方同版执行原件')
    pattern=r'\]\(<([^>]+)>\).*?`([A-Fa-f0-9]{64})`'
    for p,tag,n in [(h/'04_原生CAD资源及缺口索引.md','历史64项资源',64),(book,'执行稿附录8项',8)]:
        pairs=re.findall(pattern,p.read_text('utf-8-sig'));assert len(pairs)==n,(p,len(pairs))
        for target,fp in pairs:test(p.parent/target,fp,tag)
    for row in J(next(g.glob('A_数学Agent_11*.json')))['records']:
        s=row['source'];test(h/s['path'],s['sha256'],'11个配置数学源键')
    for k,item in J(b/'B_来源指纹.json').items():test(Path(item['source']),item['sha256'],'B包实际引用来源')
    dep=J(b/'JP_E0/E0_原生依赖清单.json')
    for r in dep:test(b/'Native'/r['path'],r['sha256'],'B包已验原生')
    cs=J(c/'C_执行封账.json');test(next(c.glob('*.zip')),cs['zip_sha256'],'C包源ZIP');test(c/'Native/Paraxis_O7P7_N16_W0_11配置.SLDASM',cs['assembly_sha256'],'C包源主装配')
    wcsv('D_历史原件发布前指纹核验.csv',rows)
    assert all(r['结论']=='一致' for r in rows)
    return len(rows),len(cache)
count,unique=document_proof()
for img in sorted((b/'JP_E0').glob('*.png')):
    folder=dest/'E0五视图';folder.mkdir(exist_ok=True);shutil.copyfile(img,folder/img.name)
shutil.copyfile(c/'C_负责人姿态总览.png',dest/'十个定姿总览.png')
for f in [b/'JP_E0/E0_CAD实体BOM.csv',b/'JP_E0/E0_W0双侧接口.json',c/'C_W0双侧接口逐配置.csv',c/'C_白名单汇总.csv',b/'JP_E0/E0_白名单36槽.json',c/'C_接地材料点及间隙.csv',c/'C_十二轴实测.csv']:
    shutil.copyfile(f,dest/f.name)
shutil.copyfile(next(g.glob('A_E0原生刚体注册*.json')),dest/'E0_原生注册变换.json')
shutil.copyfile(next(g.glob('A_数学Agent_11*.json')),dest/'十一配置数学源键与注册锚点.json')
mass=next(g.parent.glob('*十二轴整机与双侧卸载/E0_分布式质量与宿主.csv'));shutil.copyfile(mass,dest/'数学质量原始双版本.csv'); massbins=collections.defaultdict(list)
for row in csvr(mass):massbins[row['version']].append(float(row['mass_kg']))
bom=csvr(b/'JP_E0/E0_CAD实体BOM.csv');bins=collections.defaultdict(list)
for row in bom:bins[row['物理类别']].append(float(row['CAD体质量kg']))
def massrow(k):return f'| {k} | {len(bins[k])} | {sum(bins[k]):.9f} |'
txt('D_质量双账.md',f"""# 数学质量与原生 CAD 实例质量

| 数学版本 | 条目数 | 质量合计 |
|---|---:|---:|
| O7P7–N16 | {len(massbins['N16'])} | {sum(massbins['N16']):.6f} kg |
| 历史 AA2 槽质量 | {len(massbins['AA2槽质量'])} | {sum(massbins['AA2槽质量']):.6f} kg |

[数学分项、宿主与质心](数学质量原始双版本.csv)保留原始单位。两版本各自独立。N16 数学比较采用 15 kg，维持八腿轴 11.16 N·m 与四足踝轴 ±10 N·m 容量基准。

| 已确认 E0 的 CAD 实例类别 | 数量 | 所存密度下的几何质量小计（kg） |
|---|---:|---:|
{chr(10).join(massrow(k) for k in ['正式设计零件','简化功能实体','占用包络','数学代理'])}

正式设计零件与简化功能实体按当前 CAD 密度合计 **{sum(bins['正式设计零件']+bins['简化功能实体']):.9f} kg**。占用包络和数学代理分列。113 条数据均缺少已指定材料名称，历史参考髋电机、N16 壳体、机身基准和真实紧固件的装机质量待设计方取证。当前没有可签发的实物整机质量。各展示姿态共享同一套 78 种零件；每个姿态所用的实例与抑制状态以复开记录为准。

逐件材料、密度、质量覆盖及证据分类见 [原生实例 BOM](E0_CAD实体BOM.csv)。""")
def desc(role):
    if role.startswith('Body.'):return ('世界／机身','归档机身刚体位姿、左右髋球心','整车浮动基座按配置定姿')
    s,k=role.split('.',1)
    if k in ('M1','M2','M3','M4'):return ('机身髋安装座','历史同手安装变换、法兰面及有向驱动轴；历史电机参考外形','定子固定；驱动轴有符号主动转动')
    if k in ('L1','L2','L3','L4') or k.startswith('G2_'):return (s+'侧球面5R','同侧球心、J2/J3/J4有向轴与原装配支','主动或闭链从动转动，取对应源键')
    if k in ('OC','OD','CPE','CPE_other','DP','C','P'):return ('同侧O7P7下部闭链','O/C/D/P/E与轮轴方向；CPE_other为轮架第二杆','闭链决定构件位姿')
    if k in ('wheel','hub','aux_axle','aux_wheel'):return ('同侧CPE轮架','本侧轮心、轮轴、轮宽及载入相位','轴线固定；轮子允许自转。无特征绝对相位以数学档为准')
    if k.startswith(('clamp','bridge')) or k in ('CPE_seat',):return ('同侧CPE单杆','局部站位、E0夹持面及轴向基准','固定连接；桥与夹持形状为研究表示')
    if k in ('footplate','sole_pedestal','yaw_key','carrier','Roll_axis','Pitch_axis','Roll_bearing_positive','Pitch_bearing_positive'):return ('同侧CPE—Pitch—I—Roll—S','E、两有向正交轴、+14 mm偏置、板姿和基准点','Pitch/Roll两自由度；踝部相对Yaw锁定')
    if k.startswith('N'):
        t=k.split('_',1)[-1]
        if t in ('case','near','far','shaft'):return ('同侧CPE高位驱动','O1/O2、有向输出轴、12/30 mm参考支承站位','两驱动独立；无特征旋转件绝对相位可自由')
        if t in ('crank','Ueye','Upin'):return ('同侧对应主动曲柄','输出中心至曲柄眼向量、曲柄半径及有向零位','曲柄转动；杆端球铰')
        if t in ('rod','Veye','Vpin'):return ('两球铰眼心／足板挂点','同侧同杆U、V及销向；315.706431 mm眼距','定长杆、两端球铰；对称外廓绕杆自由，耳板待实体')
    raise KeyError(role)
reg=[]
for row in bom:
    role=row['实例'];host,reference,dof=desc(role)
    reg.append({'实例':role,'物理侧':role.split('.')[0],'零件引用':row['相对引用'],'类别':row['物理类别'],'宿主或传力链':host,'零位注册依据':reference,'机构自由度':dof,'CAD配合': '定姿固定；仅所属定姿子装配启用'})
wcsv('D_逐实例注册及自由度.csv',reg)
w0=J(b/'JP_E0/E0_W0双侧接口.json');refs=csvr(c/'C_W0双侧接口逐配置.csv');pairs=csvr(c/'C_白名单汇总.csv'); cards=[]
for side,entry in w0.items():
    for opt in [None]+[w for w in refs if w['side']==side]:
        if opt:
            ref=json.loads(opt['math_reference']);mat=json.loads(opt['native_matrix']); center=[1000*x for x in mat[9:12]];axis=mat[6:9]; config=opt['config'];gaps=[(float(v['distance_mm']),v['a']) for v in pairs if v['config']==config and v['b']==side+'.aux_wheel' and v['distance_mm']!=''];zmin=ref['min_gap_mm']
        else:
            center=entry['center_mm'];axis=entry['axis_world'];config='E0';gaps=[(v,side+'.N'+str(i+1)+'_rod') for i,v in enumerate(entry['nearest_rods_mm'])];zmin=entry['ground_gap_mm']
        assert len(gaps)==2
        fmt=lambda x:json.dumps(x,ensure_ascii=False)
        cards.append({'配置':config,'侧':side,'角色':'W0 固定横销分带转子','轮心世界mm':fmt(center),'轴线正向世界':fmt(axis),'宿主内轮心mm':fmt([1000*x for x in entry['host_center_m']]),'宿主内轮轴':fmt(entry['host_ax']),'转子胎带外径mm':2*entry['radius_mm'],'最大轴向宽mm':40,'横销名义直径及长度mm':'10 × 61','正侧外端面参考原点mm':fmt([x+20*y for x,y in zip(center,axis)]),'负侧外端面参考原点mm':fmt([x-20*y for x,y in zip(center,axis)]),'两端面外法向':'分别为有向轮轴的正向与负向','端面含义':'转子胎带轴向边界；实际固定座安装面、孔系与拆卸空间待证','轮心对地高mm':center[2],'最低点对地高mm':zmin,'较近的已查长杆':min(gaps)[1],'相对该杆最小实测净距mm':min(gaps)[0],'空间范围':'取本定姿对两根杆的比较，其余邻件、工具与连续扫掠另证'})
wcsv('D_W0双侧22张定姿接口记录.csv',cards)
txt('D_W0双侧接口说明.md',"""# W0 左右安装接口

W0 为本版固定分带辅助轮。每侧的轮架固定一根共同横销，转子绕销自转。E0 两侧轮心在世界坐标的 x、z 均约为 −308.851664、526.318162 mm，左侧 y 为 −125 mm，右侧为 +125 mm。横销名义 Ø10 × 61 mm，胎带外径 128.331304 mm，转子最大轴向宽 40 mm。

[左右 22 条接口记录](D_W0双侧22张定姿接口记录.csv)给出同侧宿主坐标、轮心、轮轴、两侧外端面及其法向、轮心对地高、材料最低点和相对两杆的最近净距。端面按同姿原生轴心和距中心 ±20 mm 的截面定位。外端面可供当前轴向包络比对，物理支架固定面、可用工具空间及安装孔系待详细设计。

Q₁ 的右辅轮四个归档胎带材料点共属一个转子，具有共同相位。左辅轮的绝对相位留空。W1 被动万向轮、W2 牛眼轮、W3 全向轮均保留独立备选登记。""")
txt('负责人观察页.md',f"""# Paraxis O7P7–N16 整机 · 负责人观察页

将最终交付包完整解到独立目录，在 SolidWorks 中打开 `Paraxis_O7P7_N16_W0_11配置.SLDASM`，用配置管理器切换下表所列配置。每个配置用一套已注册的定姿子装配表达。停用其他十套子装配是有意的配置设置。机身以髋部安装基准示意，N16 壳体、支承桥及部分连接件采用研究包络或简化件。

| 配置管理器名称 | 观察重点 | 接触角色的数学来源 |
|---|---|---|
| E0 | 800 mm 站姿及分叉前单杆安装 | 共同基准，双足各 73.575 N |
| I_L_064、I_R_064 | 强足侧分别为物理左、右 | 阶段 I，弱足贴地零载 |
| I_L_080、I_R_080 | 对侧足全板离地 5 mm | 阶段 I，单足支撑 |
| II_L_064、II_R_064 | 阶段 II 对应的修正机身姿态及有符号轴角 | 同版触地零载 |
| II_L_080、II_R_080 | 两侧分别比对阶段 II 的局部修正 | 同版 5 mm 离地 |
| Wheel_450 | 四轮着地，双足净空约 21.779 mm | 450 mm 四轮端点 |
| Q1_K012 | 三轮接触、左辅轮有正间隙，左主轮具有微小负航向 | 已验证 Q₁ 空间有限步端点 |

[整机正视](E0五视图/01_整机正视.png) · [整机侧视](E0五视图/02_整机侧视.png) · [CPE 安装剖面](E0五视图/03_CPE局部安装剖视.png) · [输出端视](E0五视图/04_公共输出轴端视.png) · [足踝传力](E0五视图/05_足踝传力局部.png) · [其余十配置总览](十个定姿总览.png)

JP 已确认 E0 的受力脚落在分叉前 Ø12 mm CPE 单杆。两段接触带为局部 z＝224～228、230～234 mm，靠分叉端名义轴向留边为零。背靠背驱动两端朝外，中心距 120 mm，双杆分走主轮两侧，杆眼心距 315.706431 mm。Pitch—I—Roll—S 保留 +14 mm 有向偏置。

**工程待查。** 足板端眼壳至耳板有四个槽位／姿态缺少冻结耳板实体。夹持防转、支座实际承载、完整工具通道、实物质量及连续足轮切换另待取证。横桥／CPE 历史 −0.343750 mm 为保守包络未分离；各定姿的简化件读回及其几何类别另表给出。载荷身份来自原数学归档。

[质量双账](D_质量双账.md) · [W0 两侧接口](D_W0双侧接口说明.md) · [逐实例注册与自由度](D_逐实例注册及自由度.csv) · [C 包定姿件对](C_白名单汇总.csv) · [E0 件对](E0_白名单36槽.json) · [几何与接地材料点的 C 包基线](C_接地材料点及间隙.csv)

发布源检查实读 {unique} 个唯一路径，覆盖 {count} 项引用检查。对照范围包括历史 64 项资源、三方执行稿及其附录、11 项姿态源、B 与 C 输入档案。[原件终检表](D_历史原件发布前指纹核验.csv)

D 包独立复开结果以最终包内复开验收报告、同配置两次读数及实际解析路径为准。数学物理求解累计 12,377／24,000 次，原冻结模型区间证书 1 项，整机 0 晋级。""")
print(count,unique,len(reg),len(cards),[p.name for p in dest.iterdir()])
