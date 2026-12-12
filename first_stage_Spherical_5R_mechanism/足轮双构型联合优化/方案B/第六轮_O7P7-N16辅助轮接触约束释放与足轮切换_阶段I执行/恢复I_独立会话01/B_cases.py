from meter import *
import numpy as np
S='B';m={k:Path(v) for k,v in j(S,P/'sources.json').items()};a=j(S,P/'01_W0基线与接口源键.json');pr=j(S,P/'B_K0_KI矩阵回代.json');fq=j(S,m['同任务阈值证书']);w=j(S,m['六输入、秩、配载与物理速度']);f0=next(z for z in fq if z['case']['id']=='B02' and z['domain']=='D2');orig=j(S,m['Q₁几何与滚动']);ws=list(csv.DictReader(io.StringIO(txt(S,m['六输入、秩、配载与物理速度'].parent/'B_见证全部窗口速率.csv'))));print('window header',list(ws[0]),str(ws[0])[:220])
models=['W0','KI','W1','W1','W2','W3','W3','W3'];tags=['K0','KI','K1T','K1Z','K2','K3a','K3ab','K3b'];win=[x for x in ws if 'D2' in x.values() and 'B02' in x.values()]
spec={
'K1T':('转向轴 k、轮轴 e、固定有符号拖距 d≠0、ψ₀、轮半径 R','单支点 p，g(p)=0；k 竖直且 p 相对回转轴水平偏置为 −d t 的标准构型，取 l=k×t。以 u 为所有被动速率取零时的接触点速度。v_t=t·u−Rϕ̇；v_l=l·u−dψ̇；v_n=n·u。非标准倾斜轴在同一 p 使用 [k×(p−S),e×(p−C)] 实际三维列。','标准几何且 R,d≠0 时横纵被动块秩2，ϕ̇=t·u/R, ψ̇=l·u/d，地面切向条件不进一步限制宿主。有限拖距趋零时速率可能无界，未知速度许可保留。','各自关于回转轴及轮轴的接触、重力和可证阻力矩之和等于零；准静态无阻水平模型下自由轴两式通常消去切向反力。','实际回转轴、初向、拖距、安装高度、轮心偏置、允许转向扫掠与滚阻'),
'K1Z':('零几何拖距 d=0，其余沿用同一 ψ₀','标准直立回转轴，p 在其竖直线上；v_t=t·u−Rϕ̇，v_l=l·u，v_n=n·u。','R>0 时被动块秩1，回转角速度在该接触点投影为零；当前朝向固定时横向宿主约束仍在，空转轴不能即时指定有利朝向。','轮轴自由消去其合转矩；竖直回转力臂为零，余下法/侧向反力须满足支座能力和轮地摩擦。','真实零拖距及同姿首触点、初始方向、支承偏置和轮轴阻力'),
'K2':('球心 C、球半径 R、球座转动许可 S、露出球面','p=C−Rn；v= u−R ω_rel×n，ω_rel∈im S。p 的零隙、球座最低点及额定方向分别核验。','若 S 允许两条独立水平球转轴，切向块秩2；取 ω_rel=(n×u_t)/R+c n，球绕法线自旋对触点无作用。若座限轴，使用 rank(P_t [p−C]× S)。','球对地与对座均有接触合力和对球心矩，座反力与对宿主反力配对；若球中心承托且无阻力矩，单支点切向力必须为零。实际滚阻、支撑小球阻滞或夹紧须证。','球心、露出高度、球座及支承方向、滚阻与允许侧向载、壳体边缘最低面'),
'K3a':('转子相位 φ、单滚子 j、局部滚子相位 ξj','以主轴 e 和滚子轴 e_j，接触点 p_j。V_j=u_j+[e×(p_j−O)]φ̇+[e_j×(p_j−c_j)]ξ̇_j。贴地要求 n·V_j=0；纵横各一切平面等式。','投影到切平面的两列组成 D_j；若 det D_j≠0，可用唯一被动两速抵消给定切向 u_j，另回代法向行；退化用列空间相容，不假设无滑可解。','轮毂自由轴、活动滚子自由轴的接触、重力、支承及已知阻力矩分别平衡。','滚子排布、旋向、轴斜角、初相、有效半径、单支点及邻滚子的正隙'),
'K3ab':('同一 φ、j 与 j+1 两个滚子相位及实际接触点','对 p_j,p_{j+1} 分别写上述三分量；同一个 φ̇ 配合两个不同 ξ̇，两个法向行独立登记。','先给每个接触点的横纵兼容块，再要求轮毂速相同。即使两个单支点各有解，共享轮毂速的两个值也须相同；某个滚子临界开离时按分支条件另判。','两个法向力独立非负；每只滚子各自合矩平衡，轮毂承受两点合矩。两点同隙不保证双点都能正载。','相邻滚子高差、中心距、轴向突出处、共触相位与载荷接替'),
'K3b':('同一相位基准，邻滚子 j+1 单支','用 V_{j+1} 三行，原滚子开离要 g_j>0 或 g_j=0 且对应允许分离的法向速度、λ_j=0。','新单支的二维 D_{j+1} 可逆性独立判定；与 K3a、K3ab 的相位相容及沿途无滑不能由同点分支表推出。','主轴矩和新滚子的被动轴矩独立平衡，原滚子脱离后不再提供反力。','下一滚子活动相位、实际支点、上一滚子的离地条件与反转回程')}
geometry={'K0':{'source':'归档26条等式，主轮双缘的活动不等式保留并与横倾锁定行并列；WA-R四点三向，三保留轮正载，WA-L正隙零力。'},'KI':{'source':'原26条等式中仅删四条WA-R横向，保留法向、纵向、同转子共同相位和WM-R横向。'}}
row_attrib=['侧向行','法向点数','接触位置及力臂','活动分支','重配载荷']
for i,tag in enumerate(tags,1):
 if i<3:continue
 reserve(S,tag,'model_branch',1,8);base=dict(variables=spec[tag][0],kinematic_equations=spec[tag][1],conditional_passive_projection=spec[tag][2],static_dual=spec[tag][3],missing=spec[tag][4])
 for h,claim in enumerate(['scaled_geometry_rank','lift_and_input_domain','objective_and_power'],1):
  label=f'R({i},{h})';reserve(S,label,'R',1,24);base[claim]={'method':['接触点与被动轴符号行','取同宿主输入，按自由轴消元/存在性投影','逐轴共轭及约束外功'][h-1],'numeric_status':'未决，未取得实际接口、初相、Q₁接触高度、与原六输入域的同姿对应','new_decomposition':0};emit(S,'conditional_stop',label=label,reason=base['missing'])
 base['attribution']=dict(zip(row_attrib,['依上列被动投影条件','W0四点；候选'+('两点' if tag=='K3ab' else '单点'),'候选支点与作用臂待据','依本支，三轮标签与候选真实几何须共存','新载荷未知，本阶段无配载']))
 geometry[tag]=base
def checkcert(z,branch,statement,check=None):
 k=z+'/'+branch;reserve(S,k,'cert_pair',1,32);reserve(S,k+'/primary','pass',1,64)
 if check is not None:assert check()
 emit(S,'success',label=k+'/primary',status=statement)
 if check is not None:
  reserve(S,k+'/readback','pass',1,64)
  if z.startswith('Z'):assert a['B11_archive']<-1.318725
  elif z.startswith('F'):assert a['F0_archive'][1]>a['F0_archive'][0] and a['F0_archive'][0]>1.415127
  else:assert pr['KI']['recovered_lateral_all_max']<1e-12
  emit(S,'success',label=k+'/readback')
 return statement
certs={}
for n,k0,k1 in [('Z','K0','KI'),('F','K0','KI')]:
 for j0,mm in enumerate(['W0','KI','W1','W2','W3']):
  z=n+('I' if j0==1 else str([0,0,1,2,3][j0]));reserve(S,z,'query',1,12);rows={}
  for t,model in zip(tags,models):
   if model!=mm:continue
   numerical=t in ('K0','KI')
   msg=(('κ=0 排除；κ<0 排除，a=1, b≥0；B11 保守上界 b≤−1.318725406611921。' if n=='Z' else f'同任务最低κ的有证区间 {f0["range"]} °/mm，闭紧比较域上取到；原始见证及误差区间附表。') if numerical else '未决；符号被动投影仅给同点条件，不具备可实现的实际几何、初相和六输入域同任务见证。')
   c=(lambda: pr['KI']['recovered_lateral_all_max']<1e-12 and (a['B11_archive']<0 if n=='Z' else w['b_fixed'][0]<=2.716649<=w['b_fixed'][1])) if numerical else None
   rows[t]=checkcert(z,t,msg,c)
  certs[z]=rows
for z in ['U','G']:
 reserve(S,z,'query',1,12);certs[z]={}
 for t in tags:
  real=t not in ('K0','KI')
  if z=='U':msg='同共同宿主速度、相位及相同单边条件，K0和KI相等。' if not real else '尚无对KI投影包含证明；单支点、双支点与共同四点行的支点、法向、轮相位不同。'
  else:msg='严格运动学收益为零；静力对偶按模型单列。' if not real else '无可计入误差的严格优势且空间、承载未闭合；暂不推荐。'
  certs[z][t]=checkcert(z,t,msg,(lambda:pr['KI']['rank_nominal']==pr['K0']['rank_nominal']) if not real else None)
numerical_proof={'model':'冻结右 CPE 宿主，两轮轴向为同一横向。共同胎带转子的自由自转对两接触点差速度的贡献为零，因为材料点差向量与自转轴共线。选 WA-R/1 与 /3，同高度、横向间距0.040 m；在原地面正交基下，逐点纵滚相减给 ±0.040 Ω_z=0。相位项严格抵消，Ω_z=0。两主辅着地点的有向纵向间隔绝对值0.3730115224055496m；地面同高，主/辅的自转速度对横向投影为零，侧向差只剩 Ω_z 乘该纵距。右主轮横向为零，于是 WA-R 全部四条横向均自动成立。四条法向仍在KI，压力为零的点也在 K012。','same_inequalities':'横向删行外，几何、两个主轮双缘原活动单边、WA-L正隙、关节、分支、两足水平及全部窗口逐条相同，故同点可行切锥与原六输入投影相等。','error':'0.04 m 为同一刚体的 ±20 mm 固定胎带边距，刚性转动、同轴相位及同一地面高度构成代数恒等。世界坐标显示舍入不代替此结构。按归档缩放，K0 的源算子扰动保护量2e−5；删行映射欧氏范数≤1，KI第17奇异值0.0973361914扣同一保护仍>0.09731619，秩上界由相同7列核及其左逆固定。','static_scope':'速度域相等并不恢复被删除的四点侧向乘子；其余允许接触反力及历史零切向见证可逐项注明。因候选真实接触不同，不能把W0反力、材料摩擦和额定移用给实际轮型。'}
for tag in ['K0','KI']:geometry[tag]['attribution']=dict(zip(row_attrib,['四条横向仍在' if tag=='K0' else '删四条，余行代数恢复','同一四点','同一接触点与同一作用端','同K012','K0历史配载；KI新增配载0']))
g=j(S,P/'B_K0_KI矩阵回代.json')
save(S,P/'02_五模型八分支速度提升及对偶.json',dict(models=geometry,claims=numerical_proof,physical_regressions=g,common_operator='对第i点和第j被动轴，以v_i=J_h,i q̇+Σ[e_j×(p_i-o_j)]σ̇_j；三向投影、互补或零隙按该行逐项施加，容许反力满足相同运动副的转置及真实轮地摩擦。被动转动对宿主输入投影用存在σ̇消元；关节转矩与轮轴矩独立计。'))
save(S,P/'B_12证书与同任务见证.json',dict(certs=certs,limits=dict(input_caps=w['input_caps'],rho=w['b_fixed'],tB=.60,tL=.60,positive_roll_cap=.010),F0_D2_B02=f0,window_source_rows=win,window_file=str(m['六输入、秩、配载与物理速度'].parent/'B_见证全部窗口速率.csv'),world_rates='见F0_D2_B02.physical_rates24与各物理轴分量；轮相位率为20..23列，机身角速度为3..5列（零起始）。轮架航向独立于机身偏航窗口。',signed_windows='见收缩、偏航、两项X、横滚及归档见证逐窗表；未新造有限端点。'))
print('windows',len(win),'branches',len(geometry),'certs',list(certs))
