from base import *
from collections import Counter
from zipfile import ZipFile,ZIP_DEFLATED
ST='G';m=j(ST,P/'signed.json');G=j(ST,P/'G_endpoint.json');E=j(ST,P/'E_screen.json');C=j(ST,P/'C_screen.json');D=j(ST,P/'D_sensitivity.json');F=j(ST,P/'F_local.json');core=j(ST,P/'base_matrix.json');old=j(ST,Path(m['03_同任务效率载荷与工程接口.json']));wh=j(ST,Path(m['A_450端点原键重建.json']));Qpath=Path(m['C_同点原始向量.npz']).parent;wren0=list(csv.DictReader(io.StringIO(txt(ST,Qpath/'CD_两结果六维扳手.csv'))))
def md(name,data):
 reserve(ST,'交付 '+name);p=P/name;p.write_text(data,encoding='utf-8');assert txt(ST,p)==data
rows=[];wf=[];diagn={}
for typ,g in G.items():
 r=g['E_seed'];k=g['checks'];extra={}
 for side,holder in zip('LR',wh['complete']['support']):
  rot=a(holder['R_comp_to_world']);e=a(holder['E_world_m']); 
  for label,pp,w0 in [('O1',holder['O_comp_m'][0],holder['O_on_support'][0]),('O2',holder['O_comp_m'][1],holder['O_on_support'][1]),('F',holder['F_comp_m'],holder['F_on_CPE']),('E',[0,0,0],holder['E_on_CPE'])]:
   extra[side+label]=plain(dict(point_m=e+rot@pp,force_world_N=rot@w0[:3],moment_world_at_point_Nm=rot@w0[3:]))
 for conf in ['Q1_K012','Wheel_450']:
  for alg in ['DS','IPM']:
   x=k[conf+'_'+alg];y=k['F'] if conf=='Q1_K012' else None
   wf.append(dict(typ=typ,archive=conf,algorithm=alg,axes12_Nm=x['axes12_Nm'],WM_host_Nm=x['main_drive_and_host_Nm'],wheel_loads=x['loads'],passive_residual=x['passive_equilibrium_residual_Nm'],map_ports=wren0 if conf=='Q1_K012' else extra,signed_joint_speed_Q1=y['axes12_rad_per_mm'] if y else None,passive_speed_Q1=y['passive_rates'] if y else None,shape_reference='两足无外载、当前踝质量与姿态相同，O/F/E为踝子系统的原分体扳手；变轮作用直接由CPE宿主承受',complete_solver_output='G_endpoint.json#'+typ+'/checks/'+conf+'_'+alg))
 for pkg in ['C','E']:
  ls=j(ST,P/f'{pkg}_{typ}_geometry.json')
  for s in ls:rows.append(dict(pkg=pkg,typ=typ,id=s['id'],hardware=hashlib.sha256(json.dumps([s['typ'],s['g'],s['h']],sort_keys=True,allow_nan=False).encode()).hexdigest(),geometry_eligible=s['geom_ok'],params=s['g'],h=s['h'],gap_R=s['rows'][0]['gap_mm'],gap_L=s['rows'][1]['gap_mm'],features_R=[x['index'] for x in s['rows'][0]['features']],reasons=[x['problems'] for x in s['rows']]))
 rk=g['samples'][0]['rows'][0];diagn[typ]=dict(g=g['E_seed']['g'],h=g['E_seed']['h'],G_Q1_source_row=rk,passive_rates=k['F'].get('passive_rates'),WM_speed=k['F'].get('WM_rates'),Q1_tangent_F=k['F']['objective'],Q1_tangent_F_second=k['F_ind']['objective'],all_active_velocity_residual=k['F']['contact_velocity'],Q1_loads=k['Q1_K012_DS']['loads'],Wheel450_loads=k['Wheel_450_DS']['loads'],D_unit_sensitivities=D[typ]['sensitivities'])
schema=dict(W0='K0与KI保留四个相连零隙点与共同相位，纵向差行和刚体角速度仍钉住侧向约束；阶段I档及本次KI实算秩17。',W1='点支撑。Vr(p)=Vhost(O)+ωhost×(p−O)+(k×(p−S))ψdot+(e×(p−C))φdot。回转及滚动被动轴分别承受接触矩与分体重力矩；有效拖距按轮轴地面交点至实际接触点投影。',W2='球心随座，三个球角速度。水平切向两分量消去滚动，法向自旋为无任务零空间。球上接触力和球重力对球心自由轴平衡。',W3='每只滚子由同一毂相位和独立滚子相位决定，真实端部/圆柱边缘接触。最低母线两端共用同一滚子转速及同一毂速；母线上刚体速度为仿射，两端足以约束全线。端点法向分配描述该线接触合力与一阶矩；接替/多支仍依初相而变。',duality='同一列e×(p−o)与轮地力f的内积等于轴上的力矩e·((p−o)×f)，被动自由轴计分体重力、主轮单列驱动及宿主反矩。',attributions=['K0到KI横向单行的独立释放等效性可证','单支/母线/多支改变接触点及共相位；仅显式并列原形态，不把合成变化拆为虚构独立增益','新支点力臂由G_endpoint记录，面内外分别输出','被动速度及对偶物理行在对应种子建立','新静力逐型重新配载；不得用W0四点法向分配替代'],quantitative=diagn,scope='输入像为共同内域，额外受控自由量只在旧十二轴像中比较；未覆盖更大的物理可用速度域。W3全接触分支的误差下界/秩分离未全部完成；首点的被动列奇异值仅作局部诊断。')
save(ST,P/'02_运动与力对偶和归因.json',plain(schema));save(ST,P/'03_筛查覆盖与灵敏度索引.json',dict(rows=rows,D='D_sensitivity.json',F='F_local.json',G='G_endpoint.json',thresholds='任务书原盒，按C/E各自编号；几何准入含已证穿透反例。W3中点未证穿透不等同整滚子已证分离。',gaps='W2空中三态球面最低点处于未露出侧。两侧球体离地极远；完整壳体外廓与安装在这些姿态未证，不能据此判定着地碰撞或整机不可行。'));save(ST,P/'04_十二轴轮轴与安装接口.json',plain(dict(checks=wf,interface=old['interfaces'],reference_mass='冻结15 kg，各新转接座及假定配重以旧组件总质量与一阶矩为目标。W1动轮0.04 kg，叉0.04 kg在支座轮心中点；W2球0.04 kg；W3相同滚子总质量0.04 kg按节圆对称，剩余质量用于固定座平衡。新质心/惯量及补偿配重可装性无证明。',frame='Q1原空间有限步端口归档；450由自身轮式源的O/F/E计算基坐标转世界，保留原作用端。两次配置独立；未生成新姿态。')))
ev=events();budget={s:{typ:[sum(e.get('qty',0) for e in ev if e['event']=='reserve' and e['stage']==s and e['category']==typ+' '+k) for k in ['explicit','tangent','static']] for typ in ['W0','KI','W1','W2','W3']} for s in 'ABCDEFG'};cnt={s:np.sum(list(v.values()),axis=0).astype(int) for s,v in budget.items()};total=np.sum(list(cnt.values()),axis=0);assert list(total)==[458,53,55]
glog=[json.loads(lin) for lin in txt(ST,P/'guard.jsonl').splitlines()];times={r['pkg']:r['elapsed_s'] for r in glog if r['event']=='closed'};gstart,hz=map(int,txt(ST,P/'G.origin').split());times['G_交付前快照秒']=time.perf_counter()-gstart/hz
save(ST,P/'05_独核与执行账.json',plain(dict(budget=budget,counts=cnt,total=total,physical=int(total[1]+total[2]),cumulative=12377+int(total[1]+total[2]),times=times,external_clock='完整G实测取同目录guard.jsonl最后event=closed。全部程序派发、退出状态、超时测试与每次预占见guard.jsonl和流水.jsonl。',exceptions=['A_04文件定位歧义、A_07对list误作dict均发生在读取检查；实际失败已记录。','B第一项W0右侧回归遇到不可辨踝逆映射及7行尺寸处理失败，计为一次W0显式，未重跑该槽。KI右侧的同一原物理行与旧W0全文基线交叉回读。新轮使用同源完整矩阵作共同闭合回归。','B阶段W3最低水平母线初记未决；C起利用同一滚子两个端点的构造进场，仅在后续原有槽位重新评价。','B原规定独立公式/秩测试最多18项；脚本用6项W0/KI物理组合、每型4类公式/退化/对偶，未另发查询。源记录中没有单独逐项编号的18行试验清单。','采用限时25秒的HiGHS数值选项和工作进程树外层监控；单个LP在工作进程内，相应独立25秒强杀看门狗未另设。','部分程序编辑、读取本轮输出的排查由运行中的同包外层单调时钟覆盖，未逐次写入输入文件hash；物理调用均逐项预占。','E/C表中LP的对偶/原向量在成功时保存；失败为HiGHS状态，没有取得含原误差的不等式Farkas排除证书。','附加形状的可比性仅在旧主动力矩轴速度像的保守内域；新轮全域及严格收益未决。'],decision='工程推荐0，数学双端条件见证三套。未取得正效率增益下界。')))
md('三方联合审核报告.md','''# Paraxis O7P7–N16 辅助轮参数化机构联合优化 A～G 联合审核报告

**提交三方审核。W1、W2、W3 各保留一个具名理想数学组合，工程推荐 0 套。** 三者均在 Q₁ 和 Wheel_450 两个原姿态取得理想正轮载及十二轴容量数值见证。Q₁ 上 W1 与 W2 的偏航消耗落在历史 W0 的同任务区间内，W3 的本次见证消耗更高。没有严格正收益下界。两端相接、真实轮体安装和足板接载继续待证。

## 1．同任务与实际覆盖

无扰 Halton 的固定样本和根种子按同一硬件左右镜像。C 每型各 12 组，W1/W2/W3 有 12/2/8 组进入后续排序。E 每型各 32 组，有 32/1/14 组进入排序。同组可能同时出现多个退回原因。E 的 W2 有31组未满足赤道总宽、其中7组也超出h窗。W3有14组在轴宽上出现冲突、8组有邻滚子内部重叠见证。某组未发现中点交体只构成该筛查通过，不能签发全实体分离证明。覆盖包括竖轴、单／双倾角、零／非零后伸、球座尺寸、不同滚子数与初相。完整交接事件、连续转向扫掠和全部组合没有遍历。

唯一搜索姿态 Q₁，物理左辅轮与足板零载。实际 a=1、ρ=2.716648710660 mm/mm，两项 X 恢复率均≥0.60 mm/mm，横滚≤0.010°/mm。**为使新释放的自由量不取得无来源主动资源，实际 LP 同时约束六输入，并要求十二轴速度向量可以由旧六输入速度映射和同一资源盒生成。** 这是可回代的共同保守子域。位于此像以外的新增有效形状方向没有在相同物理资源下完成归因；本轮结果不能给出新结构全域极小值或排除零偏航。非零被动速率来自同一运动输入及实际接触行；球的无任务法向自旋可叠加。单位为rad/mm降足，实速取决于时标。

|G归档种子|Q₁ F，°/mm|Q₁左辅轮间隙 mm|Q₁右辅轮合载 N|450两辅轮各 N|
|---|---:|---:|---:|---:|
|W1 编号0，竖轴带后伸|1.415128483|19.596411|48.019126|26.772245|
|W2 编号0，理想球座|1.415128483|20.522761|45.954056|25.620901|
|W3 编号0，8滚子、0相位|1.534245452|20.070433|45.954056|25.620901|

F 代表可行速度，所有数是理想模型名义结果。历史W0区间为1.41512773730～1.41512922857°/mm。E中领先的Z/Y及其参数见E_screen；W3的E领先数值节点与用于独核的静力合格种子可以不同。数值LP正值和无有限对偶误差界的不可行返回不能充作全域排除证书。D计算十八项解析高度／支承函数导数及受限设计扰动；F两批对三坐标轮询，未取得经误差界验证的替代胜者，G沿用E见证。

## 2．几何、力矩与鲁棒性

固定原生宿主与轮心，Q₁右侧生成一次 h，转到左侧及450时保持同一硬件，镜像角速度按轴矢处理。W1实际轴线对地交点及倾轴有效拖距均在逐样本原行。W2使用球面／壳口与赤道宽；W3使用有限滚子圆柱，水平最低母线的两端作为独立材料点，共用滚子及毂相位，刚体速度沿线为仿射。Q₁指令双足保持水平。W1的正负初向压力试验都取得几何及切向结果；W2的两种半径变化在固定h时产生约±0.501294 mm轮隙；W3初相±1/64时出现约0.102764 mm穿地。全部名义组合安装高±R₀/128扰动均在冻结整机姿态改变接地。该项检查的结果限于指定数值的扰动。三个附加定姿为I_L_064、I_R_064、II_L_064；W2在远离地面的脚式姿态出现球面最低点转入壳口之外，真实座壳包络另验。

历史主轮±4 N·m按参考档，真实制动曲线和轮胎摩擦未知。采用历史Q₁零切向对照；μ=0 时内／外八边形都退化为零切向，数值不可行不意味着正摩擦条件下不可行。两主轮保留有向驱动轴矩与反作用，新增被动轴独立闭合重力和接触矩。相同15 kg质量与原轮组件一阶矩由理想固定配重承担。W1把0.04 kg分别分配给轮和叉；W2球0.04 kg、W3对称滚子合计0.04 kg；实际壳体质量、配重位置可装性和惯量未定。Q₁三套的腿轴/曲柄轴最小名义容量余量均约5.960965/9.985824 N·m；450下约8.774628/9.987189 N·m。450足板原基础净空21.779031 mm，保留20 mm通过及39 mm待满足的原证据范围。

每套两端均使用真实双单纯形及内点两次求解，槽位顺序独立重排。Q₁对同一宿主上平面接触力的广义映射由不同非共线W0点的仿射移点关系复建；450采用同一解析宿主导数、同一历史配载恢复重力，重新组装轮槽／力矩平衡。同一数学内核和质量假设由两次复核共用，450不是第二套独立整机模型。详见04项的两端四个踝口、各轮与十二轴。G所有名义静力原行残差最大约2.85×10⁻¹⁴，名义点两后端轴矩差小于3.56×10⁻¹⁵ N·m；该回代不能替代模型误差上界。

## 3．停点与执行证据

新增458次显式评价、53次切向LP、55次静力LP，含失败、独核。新增整机姿态0个、非线性闭环求根0次，严格区间盒0次。第六轮累计12,485／24,000；原冻结完整区间证书1项，整机0晋级。此前12及42次封存额度独立。W0首条右侧显式回归脚本异常、W3初次母线未解析、A包两次读表异常分别保留。后续使用独立预留模板核对了原W0物理行，KI秩为17；共同原行最大差1.11×10⁻¹⁵，六输入十二轴投影回归误差2.23×10⁻¹⁶。W0单项没有重新占用已耗槽。逐包数量、失败记录、时钟及未决项见05与guard.jsonl。读表更正、模板失败和后续独立占额实算在原流水分列。

申请综合晋级还缺新自由量在原十二主动轴资源下的完整界、各被动轴允许速率／阻力矩、正摩擦与分体质量依据、装配接口/包络及连续接替证据。W1/W2数学见证保留为同点对照，W3按真实母线接触保存。后续研究另行审批。

## 4．五项交付

1. [双侧参数及数据来源](01_参数源键字典.json)，包括22卡、两份历史向量、输入界及数学误差来源。
2. [运动与力对偶及归因](02_运动与力对偶和归因.json)，包括同点速率、支点及被动轴。
3. [覆盖与灵敏度索引](03_筛查覆盖与灵敏度索引.json)，连接D/F/G逐样本原始结果。
4. [十二轴、轮轴及安装接口](04_十二轴轮轴与安装接口.json)，含同一硬件两端的材料点载荷及O₁/O₂/F/E。
5. [审核与执行总账](05_独核与执行账.json)，含执行偏差、分类账及终检；包级封账原文为同目录guard.jsonl。
''')
print('五项交付已核对',total,flush=True)

