from meter import *
from collections import Counter
S='C';a=j(S,P/'01_W0基线与接口源键.json');b=j(S,P/'02_五模型八分支速度提升及对偶.json');f=j(S,P/'B_12证书与同任务见证.json');br=j(S,P/'B_工作量及终检.json')
cards=a['cards'];ci=[]
for z in cards:
 reserve(S,z['配置']+'/'+z['侧'],'interface',1,22);ci.append(z);emit(S,'success',label=z['配置']+'/'+z['侧'])
def limiting(side):
 rows=[z for z in ci if z['侧']==side];v=min(float(z['相对该杆最小实测净距mm']) for z in rows);return [z for z in rows if abs(float(z['相对该杆最小实测净距mm'])-v)<1e-7]
out={};tags=[['K0'],['KI'],['K1T','K1Z'],['K2'],['K3a','K3ab','K3b']]
dim=['固定横销、转子宽度与两根杆既有包络；参考端面距离轮心±20 mm。','相同接触几何的数学诊断，没有可采购或制造的独立实体。','给出回转轴和完整轮架/轮子外廓、初向、拖距d、轮心高度；以回转轴为中心逐点求水平转动包络半径；加装配公差、额定承载和拆销空间。','给出球心、球半径、座高、壳体和支承外廓；在载荷方向下验证球面露出，壳口不能早于球体触地，保留装拆通道。','给出毂轴、轮心、全滚子初相和包络、j/j+1轴向最外端、径向波动与间隙；分别核验单滚及双滚子支点的最早接地与卸离。']
for i,model in enumerate(['W0','KI','W1','W2','W3']):
 reserve(S,model,'demand_card',1,5);out[model]=dict(branches=tags[i],interface_scope='22项宿主、安装高度、端面、最低点、原W0相对两根长杆读数，附对照原行。实际固定孔和支座承力、扳手工具空间、连续扫掠待证。',envelope=dim[i],mass='15 kg理想比较；实际替换需m、宿主内质心、完整惯量张量与旧轮拆装质量差，含轮座与紧固件。实际质量未回代。',load='同帧W0轮载作为比较；新轮重分、主轮驱动反矩、被动轮轴零矩与支承载荷用各自运动副建立。',evidence='同点运动学有证' if i<2 else '参数化模型；承载、实际空间及六输入同域未定',comparison='安装外廓应包含于由原固定面与邻件界限定的可用体，同时地面最高/最低点按活动分支核实；22条原卡有限件对距离只能核验原体。',specific={k:b['models'][k] for k in tags[i]});emit(S,'success',label=model)
reserve(S,'具名轮型综合决策','decision',1,1)
p=b['physical_regressions'];ref=f['F0_D2_B02']
save(S,P/'03_同任务效率载荷与工程接口.json',dict(w0_archive_geometry_and_wrenches='01',common_input=f['limits'],normals_WM_L_WM_R_WA_R_N=[69.8704344305693,30.973808812377325,46.30575675705337],per_point=a['forces_by_material_world_N'],nominal_leg_and_N16_margins_Nm=[a['capacity_margins']['C']['leg_margin_Nm'],a['capacity_margins']['C']['crank_margin_Nm']],main_drive_reaction='如WM主动轴施τ，宿主承受−τ。在轮体力矩平衡中加入接触合矩、重力和有来源的阻力；旧±4 N·m只作对照，静止无制动来源。WA自由轴满足合外矩零。',static_form='分别对基座与各刚体列ΣF=0、Σ[(p−o)×f]+ΣM=0；闭链内力等反，重力在相应刚体只加载一次。广义平衡 Sᵀτ + Jextᵀf + Jloopᵀλ + Qg=0，逐被动轴净广义力零，独立虚功以允许速度上各项功之和为零复核。法向及摩擦遵循当前材料，足底与离地WA-L逐槽为零；重新配载另审。',cards=out,interfaces=ci,closest_W0_measured_pair_by_side={s:limiting(s) for s in 'LR'},w0_and_KI=dict(rank=17,projected_shape=6,free_phase=1,B11_upper=a['B11_archive'],B02_range=ref['range'],rB_min=.60,rL_min=.60,roll_upper_deg_mm=.010,regressed_full_scope='同源B02与413行逐窗见B_12证书；比率仅用于整面正降足。'),real_candidate_efficiency='Z1/Z2/Z3,F1/F2/F3均为未决，无可与W0直接相减的严格收益边界。'))
doc=f"""# Paraxis O7P7–N16 辅助轮接触约束释放与足轮切换能力联合研究 · 阶段 I 联合审核

**建议按同点技术停点结项，推荐实际轮型 0 种。** 在已承载的 Q₁，单独解除右辅助轮的四条侧向无滑行，机身与原六输入能够实现的速度集合与 W0 相同。该结论适用于原四个材料点、共同轮相位、两只主轮和原窗口。真实单点脚轮、球轮和滚子轮会改动支点、轮轴或滚动相位，现有档案留下的是具名条件，而非排除这些方案的结论。

## 两个相隔 40 mm 的着地点解释了结果

右辅轮 WA-R 的第 1、3 号材料点（零起始）位于同一横销两侧。两点的纵向速度相减，宿主共同平移和共同轮转项抵消，留下 0.040 m 乘右轮架的竖向角速度。两个纵滚行都要求零滑，故该角速度为零。右主轮与右辅轮的地面点同高，两轮自转均无横向分量；两处横向速度之差只随轮架该角速度变化。右主轮已限制横滑，右辅轮的四个横向行于是由保留行恢复。归档原单位行给出恢复系数 +9.32528806014，四行最大回代差 2.22×10⁻¹⁶。该系数依原行方向；轮架角速度与机身偏航各有物理定义。

原 26 条等式回归秩 17，删四行后 22 条仍为秩 17。缩放矩阵第 17 个奇异值分别约为 0.13605741 与 0.09733619；两组均有同一组 7 个零空间基向量，其中一个仅为离地左辅轮相位。右辅轮各零隙行与两只主轮的活动边缘条件维持原值。K0 与 KI 在运动学上同域；删除侧向乘子后的候选传力能力须按它自己的功共轭方程判定。

|Q₁共同查询|W0 固定分带轮 / KI 理想释放|W1、W2、W3|
|---|---|---|
|单位左足整面下降，收差率≥0，κ=0或κ<0|两个命题分别排除。B11 在 κ≤0 时给出的收差率上界为 −1.3187254066 mm/mm|六个物理分支仅有条件式；零偏航与偏航恢复均未决|
|固定同源收差率（区间 2.716647717～2.716649705 mm/mm），两项 X 恢复各≥0.60 mm/mm，横滚消耗≤0.010°/mm|最低偏航消耗有证区间为 [1.41512773730, 1.41512922857] °/mm（全精度见原表）；可行见证、12 轴速率及 413 项窗口随附|缺同姿实际接触、共同六输入提升及可靠效率界，严格优势未定|

在 Q₁ 的归档配载中，WM-L、WM-R、WA-R 的法向合力分别为 69.870434、30.973809、46.305757 N。WA-R 四个点按源序的法向力为 0、0、0、46.305757 N；四点在 K012 均保持接触几何。两足各 720 格及 WA-L 零载，WA-L 正隙约 20.450585 mm。八腿轴与 N16 四曲柄轴最小名义力矩余量为 6.344315、9.985824 N·m。上述均为既有 W0 数学配载，真实替代轮未重新配载。

## 真实轮型下一步所缺的最小证据

- W1 须固定真实回转轴、初向、拖距与安装高度。有拖距时被动转向可消解侧向速度；标准零拖距时转向轴在触点的瞬时速度投影为零，该方向仍受限。需分别证明单支点在 Q₁ 可接地、支架可容纳整周扫掠并能接收载荷。
- W2 须固定球心、球半径、露出球面与球座允许转动。两条水平球转轴均自由时单点切速可消解，但须给出支座受力和阻力矩来源。
- W3 须提供实际毂轴、滚子角、初相、轮径与相邻滚子的支点。单滚子切向投影有条件可逆；相邻共同接触还要求两个滚子共享同一轮毂速度、各自符合非负法向力。
- W0 已有 11 个配置、22 张定姿接口卡。原横销 Ø10×61 mm，原转子宽 40 mm、胎带外径 128.331304 mm。端面、对长杆的已测净距仅定位既有外廓，载荷安装面及固定孔、工具空间和真实替代全包络尚待取证。

W0 v1.0a 的 11 次复开均记录警告 32，其中四项另作重建恢复；本轮只读该发布与接口资料。固定 15 kg、八腿轴 11.16 N·m、N16 四轴 ±10 N·m。新增物理求解、姿态、配载和 CAD 均为 0；累计 12,377／24,000，原证书 1 项，整机 0 晋级。封存 12 次及 42 次额度继续分别保留。本结论未覆盖全程窗口、连续承载、足底接载、横桥／CPE 包络未分离、实体拆装和 800↔450 mm 双向切换。阶段 II 同点静力、有限姿态及连续切换仍须依前置证据分别审批。

## 四项交付

1. [W0 基线、接口和同帧原始来源](01_W0基线与接口源键.json)
2. [五模型八分支的约束、提升及功共轭](02_五模型八分支速度提升及对偶.json)
3. [同任务效率、轮载与工程接口](03_同任务效率载荷与工程接口.json)；[十二项证书、逐轴及逐窗见证](B_12证书与同任务见证.json)
4. 本页决策与最小缺证。实际包级时长以[外层进程监督日志](guard.jsonl)为准；操作预占见[持久流水](流水.jsonl)，首次启动的独立异常记录保留在父目录。此次恢复先通过预占、失败/重试、零额度、强制终止超时进程树的空数据验收，再按顺序启用 I-A/B/C。数值计算仅含同点固定阶代数，W0 与 KI 各进行一次奇异值分解。既有审阅与恢复前 I-A 的 26.5339169 s 分列。
"""
reserve(S,'write decision');path=P/'04_联合审核决策页.md';path.write_text(doc,encoding='utf8');assert src(S,path).decode('utf8')==doc
reserve(S,'physical counters, four deliverable fingerprints, budget gate')
files=[P/'01_W0基线与接口源键.json',P/'02_五模型八分支速度提升及对偶.json',P/'03_同任务效率载荷与工程接口.json',path,P/'B_12证书与同任务见证.json',P/'B_工作量及终检.json'];hashes={z.name:hashlib.sha256(src(S,z)).hexdigest().upper() for z in files}
cnt={};types={}
for ev in events():
 if ev['event']=='reserve':
  pkey=ev['stage']; kind=ev['category'];cnt.setdefault(pkey,{});cnt[pkey][kind]=cnt[pkey].get(kind,0)+ev['qty']
assert cnt['C']['interface']==22 and cnt['C']['demand_card']==5 and cnt['C']['decision']==1
save(S,P/'终检及工作量.json',dict(hash_sha256=hashes,counts=cnt,physical=0,CAD=0,poses=0,finite_steps=0,static_solve=0,total_math=12377,first_stop_s=26.5339169,trace='guard.jsonl 各包外层闭合，A加首次停点用时；B回归工作量另见独立表',standing='停在联合审核，三方尚未最终结项。'));print('W0/KI rank, confirmed',pr if False else list(f['certs']),len(ci),len(out));print('C+all counts',cnt)
