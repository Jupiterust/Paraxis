from pathlib import Path
import html,csv,math
d=Path(__file__).parent
def save(n,t): (d/n).write_text(t,encoding='utf-8')
def csvsave(n,cols,r):
 with (d/'data'/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(cols);w.writerows(r)
def read(n):
 with (d/'data'/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
ink='#132f46';blue='#23627e';green='#007967';orange='#a34a1a';light='#ddebf1'
svg=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 910" width="1000" height="910" font-family="Microsoft YaHei, sans-serif">
<defs><marker id="arr" viewBox="0 0 8 8" markerWidth="7" markerHeight="7" refX="7" refY="4" orient="auto-start-reverse"><path d="M0 0 L8 4 0 8Z" fill="#23627e"/></marker></defs>
<rect width="1000" height="910" fill="white"/>''']
def txt(x,y,t,size=17,c=ink,a='middle',bold=0):
 svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{c}" text-anchor="{a}" font-weight="{700 if bold else 400}">{t}</text>')
def line(x,y,u,v,c=blue,mode=0,dash=False):
 attr=(' marker-end="url(#arr)"' if mode else '')+(' marker-start="url(#arr)"' if mode==2 else '')+(' stroke-dasharray="9 5"' if dash else '')
 svg.append(f'<path d="M{x} {y}L{u} {v}" stroke="{c}" stroke-width="1.6"{attr}/>')
def rect(x,y,w,h,c,stroke=ink):
 svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}" stroke="{stroke}" stroke-width="1.3"/>')
def dim(a,b,y,z,label):
 for x in [a,b]:line(x,z,x,y+5 if y>z else y-5,'#93abb6')
 line(a,y,b,y,mode=2);txt((a+b)/2,y-7,label,17,blue)
def title(y,t):
 rect(0,y,1000,36,light,light);txt(15,y+25,t,19,ink,'start',1)
title(0,'A   /   CPE 原生系 · 沿 −z 看向安装平面 z = 229 mm')
for x in [140,764]:rect(x,98,96,60,'#b5d4e3')
rect(236,120,528,16,'#c4ddd5')
line(70,128,925,128,dash=True)
dim(140,860,73,98,'O₋  至  O₊     120')
dim(236,764,173,140,'88    横桥占用 · Ø6 / Ø4.4')
line(500,130,500,232,dash=True)
for x,label,end in [(140,'L1 / R2',52),(860,'L2 / R1',948)]:
 line(x,128,end,128,mode=1);txt(x,187,label,18,ink,'middle',1);txt(x,211,'−x  外向' if x==140 else '+x  外向',17,green)
 svg.append(f'<circle cx="{x}" cy="128" r="5" fill="{orange}"/>')
rect(494,222,12,12,orange,orange)
txt(518,237,'F (0, 0, 229)',17,orange,'start');line(717,128,717,228,mode=2);txt(730,207,'24',17,blue,'start')
line(315,229,384,229,mode=1);line(315,229,315,187,mode=1);txt(399,235,'x');txt(295,195,'y')
txt(18,263,'O₋ = (−60, 24, 229)  /  O₊ = (+60, 24, 229)  ·  外向为正  ·  夹持件未建。',16,blue,'start')
title(279,'B   /   单通道轴向剖面 · O 为 w = 0，外向 +a 向右 · 仅示轴系与阶梯腔')
z=lambda a:350+16*a
def body(a,b,r,R,color):
 for side in [-1,1]:
  rect(z(a),550+16*(r if side==1 else -R),16*(b-a),16*(R-r),color)
for a,b,r in [(-16,-10.22,0),(-10.22,-6.8,6.95),(-6.8,0,9.3)]:body(a,b,r,10.8,'#b5d4e3')
body(-10,-6.6,2.85,6.8,'#48778b');body(-6.6,6.86,2.85,4.55,'#48778b')
body(6.86,22.5,2.85,4.5,'#48778b');body(22.5,33.1,2.5,4.5,'#48778b')
body(-6.6,6.8,4.559,9,'#edc18f')
body(6.88,8.96,4.56,6.6,'#d89156')
for w in (9,27):body(w,w+6,4.53,7.4,'#80c4ae')
rect(z(27.1),510,96,80,'#e3a572');rect(z(33.1),452.4,27.2,195.2,'#d89156')
line(32,550,967,550,mode=1,dash=True);txt(958,533,'+w',16)
for w,y,t in [(0,371,'O'),(12,405,'A  +12'),(30,405,'B  +30')]:
 line(z(w),y+5,z(w),695,dash=True);txt(z(w),y,t,17,blue,'middle',1)
dim(z(-16),z(0),343,377,'16   圆壳');dim(z(12),z(30),359,385,'18   跨距')
txt(350,451,'轮毂 Ø18',18);txt(542,535,'Ø9',16,ink);txt(347,609,'双平面',16,'white')
txt(135,538,'壳底',16);txt(668,524,'轴颈',16,ink)
txt(819,538,'端盖',16);txt(614,703,'垫圈',16,orange);line(585,698,z(7.9),657,orange)
dim(z(-10),z(33.1),755,670,'43.10   裸轴');dim(z(-16),z(34.8),806,727,'50.80   壳后面至端盖')
txt(20,847,'后肩 Ø13.6  |  轮毂端面 −6.60 / +6.80  |  A、B 支承宽 6  |  +34.80 为防脱端面',18,ink,'start',1)
txt(20,878,'A 图为投影示意，B 图沿双平面法向剖切，省略叉臂、侧壁、螺钉及槽口。尺寸以表为准。',16,blue,'start')
txt(982,901,'PARAXIS     /     M4-G     /     V1.0     /     mm     /     不作加工图',14,green,'end')
pic=''.join(svg)+'</svg>';save('datum.svg',pic)
pages=[];page=''
def start(tag,title):
 global page
 page=f'<header>PARAXIS　 /　N16　 •　 M4-G<span>机械接口需求　 /　 V1.0</span></header><div class="tag">{tag}</div><h1>{title}</h1>'
def end(ref):
 global page
 pages.append('<section>'+page+f'<footer>{ref}<span>{len(pages)+1:02}　/　07</span></footer></section>')
def add(s):
 global page
 page+=s
def sub(s):add('<h2>'+s+'</h2>')
def p(s):add('<p>'+s+'</p>')
def box(s):add('<aside>'+s+'</aside>')
def table(head,body,widths=None):
 rr=[head.split('|')]+([x.split('|') for x in body.strip().splitlines()] if isinstance(body,str) else body)
 assert all(len(x)==len(rr[0]) for x in rr),rr
 add('<table>'+(''.join(f'<col style="width:{n}%">' for n in widths) if widths else '')+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in r)+'</tr>' for r in rr)+'</table>')
def batch(t):
 a=[l.split('|') for l in t.strip().splitlines()]
 return [[{'F':'已冻结','C':'计算得到','T':'设计目标','?':'待 JP 确认'}[r[0]],*r[1:]] for r in a]
dims=batch('''
F|01 轴系|CPE 原生坐标，C 为零点，+z 指向 E，右手系|H_datum、G0
F|02 F / O|F (0,0,229)，O (±60,24,229)，轴距 120|H_datum
F|03 U / E0|U (±60,7.029437,245.970563)，与 O 同 x|H_datum
F|04 机构|曲柄 24，初相 135°，眼距 315.706430880232，Pitch/Roll 有向偏置 14，相对 Yaw 锁定|G0、G2
C|05 夹持参考|CPE Ø12，确认段 z 218.2～234，受力斑 224～228、230～234，固定中心 w斑＋2δ≤10|旧 A
C|06 壳体|Ø21.60，w −16～0，后壁厚 5.78，圆壳至端盖 50.80|E_case
C|07 阶梯腔|Ø13.90，−10.22～−6.80，Ø18.60，−6.80～0|E_case
C|08 横桥|Ø6 / Ø4.4，长 88，原生 x −44～44，y 24，z 229|E_bridge_cross
C|09 轴 / 后肩|裸轴长 43.10，Ø13.60 × 3.40，−10～−6.60|E_shaft
C|10 双平面|母圆 Ø12，跨平 9.100，−6.60～+6.86，长 13.46|E_shaft
C|11 轮毂|外圆 Ø18，孔母圆 Ø12.024，跨平 9.118，−6.60～+6.80，有效重叠 13.40|fork
C|12 轴颈|Ø9，+6.86～+33.10，长 26.24，O 外伸 33.10|E_shaft
C|13 内孔|Ø5.70，−10～+22.50，转 Ø5.00 至 +33.10|E_shaft
C|14 垫圈|Ø13.20 / Ø9.12，+6.88～+8.96，厚 2.08|E_washer
C|15 端盖|杆 Ø5 × 6，+27.10～+33.10，头 Ø12.20 × 1.70，至 +34.80，槽 6 × 1.3 × 0.75|E_retain
C|16 近 / 远座|A +9～15，B +27～33，中心 +12 / +30，跨距 18。各 Ø14.80 / Ø9.06，宽 6|E_support
C|17 座底|xᵦ −9.65～−3，yᵦ ±9.60，双侧各余 0.015|E_support
C|18 腹板|xᵦ −15.65～−9.65，yᵦ ±5.50，w −14～+33|E_case
C|19 凸台 / 侧壁|两座各宽 6。凸台同腹板 xᵦ，yᵦ ±13.915。侧壁 xᵦ −13～−7.25，绝对 yᵦ 9.615～13.915|E_case
C|20 座孔|沿 xᵦ，yᵦ ±6.65，w +12 / +30，跨距 13.30 × 18。壳 Ø3.02，座 Ø3 包络，4 孔/驱|E_case / support
C|21 紧固|每座 2 件。杆 Ø3 × 11，xᵦ −15.65～−4.65，名义入座 5。头 Ø5.4 × 2.40，最外 xᵦ −18.05|E_bolt
C|22 叉端|O 至 U 24，U 孔 Ø4。耳厚 2.2，w 中心 ±5.7，外缘 ±6.8，R4.75|fork
C|23 静件框|单侧含座、座钉和壳，xᵦ −18.05～10.80，yᵦ ±13.915，w −16～33。排除横桥和运动件|06、16～21
?|24 新接口|允许最大外径与长度、定位止口、法兰孔系、公差、端面 H、真实螺纹及防松|待确认
''')
csvsave('dimensions.csv',['状态','部位','参数 mm 或标注量纲','依据'],dims)
start('01    /    工程输入定版前审查','N16 自研关节电机<br>机械接口需求规格书 V1.0')
p('2026-12-15　 •　 O7P7–N16–W0　 •　 提交 JP　 /　 分析 Agent 1')
box('<b>交付结论</b>　可据此确定输出端的轴线、双平面、支承站位与负载输入。保留 F3S 候选接口。整机可容纳的最大电机外形、连续额定矩和动态峰值仍待确认。')
table('状态|接口|供 JP 使用的数值与限制',batch('''
F|安装几何|每足两轴相距 120 mm，外向为正。原生坐标与装配零位见第 2 页。
C|本体占位|F3S 圆壳 Ø21.60 × 16 mm，带阶梯腔。部分体积由轴肩和轮毂占用。外侧还有支座、腹板及紧固件。
C|保持矩|F0 左 2 约 −9.86532 N·m。沿指定路径取两套 S 外包的幅值上界 9.881 N·m。各轴负载方向不同。
C|支承载荷|J 左 1 的 O 点径向 ≤759.163 N，轴向幅值 ≤93.266 N，倾覆 ≤2.239 N·m。近座径向 ≤1153.660 N。
T|驱动质量|每台含轴 220～230 g。每足预算 650 g。230 g 偏重情景下超出 0.2764 g，尚未含未归账净增量。
?|整机验证|需确定真实外形、供电边界、工作时间律、双向热额定、轴承及挠度、接线与工装、实称质量。
'''),[18,19,63])
sub('四类状态的使用方法')
p('<b>已冻结</b>　项目既定几何、建模口径或平台基准。<b>计算得到</b>　含归档数值、公式换算及 F3S 源码与 CAD 记录读数，保留各自适用条件。<b>设计目标</b>　质量等目标，尚待验证。<b>待 JP 确认</b>　缺项没有默认值。')
sub('适用边界')
p('本版只提取机械与性能接口。自研电机内部由 JP 负责。G2 证明指定路径几何，S 提供沿途准静态载荷，J 给出同姿和移动段的完整接续。F3S 是独立工程候选，尚无实物额定、耐久和整机装配放行。')
p('02 安装基准　 /　03 尺寸　 /　04 扭矩与运动　 /　05 载荷　 /　06 质量　 /　07 未决项。')
end('版本依据　 JP.md　 ·　 表格与复查脚本随包交付')
start('02    /    基准图     •     mm','安装位置与外向轴')
add(pic)
table('已冻结 · 轴号|O 的原生 x|外向 a（原生 / E 计算系）|E0 销眼 U 原生坐标', [['L1、R2','−60','−x / +Y','(−60, 7.029437, 245.970563)'],['L2、R1','+60','+x / −Y','(+60, 7.029437, 245.970563)']],[20,16,31,33])
p('原生 CPE 以 C 为原点，+z 指向 E。F 是夹持参考，距中间横桥轴线 24 mm。以 O 为零，w 沿 a 向外。H = O + d a 为待定法兰面，换到 H 标注须将全部 w 减 d。')
p('计算得到　F3S 壳固定基 xᵦ 在 E 系为 (0.999978293, 0, −0.006588949)，yᵦ = a × xᵦ。轴随动基 xₛ = (O−U)/24，双平面法向 yₛ = a × xₛ。B 图为 F3S 候选。')
end('图 G-01　 /　 H_datum.csv　 ·　 CAD_237.csv　 ·　 S/make.cs')

start('03    /    尺寸表     •     mm','机械接口与空间边界')
add('<div class="dense">')
table('状态|部位|尺寸与限定（未注明方向的轴向位置均为 w）|依据',dims,[14,17,52,17])
add('</div>')
sub('局部上限与未确定的全局上限')
p('<b>计算得到</b>　若沿用整周同轴圆壳并覆盖 w = −6.8～−4.6 的叉根重叠区，叉根从 U 向 O 伸到 12.4，含 yₛ = 0，最近半径为 24−12.4 = 11.6。因此该段须满足 D/2 + Δr ≤ 11.6，零余量接触径 Ø23.2。现壳此处名义径向差 0.8。其他截面、偏心和热变形仍会收紧限制。')
p('<b>计算得到</b>　旧 A 壳段、近远段的环境代理半径界约 38.128、53.345、66.160，仅覆盖历史样点。内伸共用径向带 ℓ₁+ℓ₂+g≤120，实心后端不让位横桥时各仅 16。')
p('<b>待 JP 确认</b>　异形壳、让位截面、外伸及完整最大外形。旧横桥起段代理曾有 −0.344 余量，F3S 横杆缺至 F 的完整夹持实体。壳座孔只固定外支座，不能当作电机法兰孔。')
end('来源　 dimensions.csv　 ·　 H_zone.csv　 ·　 F3S CAD_110239/source.cs')
start('04    /    输出端     •     N·m / ° / rpm','双向保持矩与运动需求')
p('<b>已冻结</b>　15 kg，9.81 m/s²。世界系足参考点 L = (0, −125, 50)，R = (16s, 125, 55−5s) mm，0≤s≤1。机身和足朝向固定，移动段左足 147.15 N、右足零载。各轴按外向右手定则，物理量不再镜像。')
sub('计算得到　同帧输出保持矩，端点显示约值')
jo=read('J_O_96')
axes=['L1','L2','R1','R2']
def at(c,a):return next(r for r in jo if r['case']==c and r['axis']==a)
table('工况|L1|L2|R1|R2',[[t]+['%+.6f'%((float(at(t,a)['J_Nm_lo'])+float(at(t,a)['J_Nm_hi']))/2) for a in axes] for t in ['F0','S0','S1','C-Z','C-P','D-Z','D-P']])
p('F0 → S0 同姿，S0 → S1 沿路径，S1 分别经 C-Z → C-P 或 D-Z → D-P 同姿接载。端点之间同姿格力为仿射线段。表中相同显示值不代表同一格力。')
table('计算得到|J 虚功矩全域外包|S 独核矩移动段外包|G2 角外包|历史采样与轮式并集',"""
L1|+7.3447 ～ +7.5631|+7.3548 ～ +7.5953|20.9380 ～ 20.9381|−60.130 ～ +21.228
L2|−9.8708 ～ −9.6031|−9.8807 ～ −9.5923|17.9438 ～ 17.9439|−21.228 ～ +60.130
R1|−0.0034 ～ +0.0316|+0.0221 ～ +0.0409|17.8593 ～ 18.1682|−21.228 ～ +60.130
R2|−0.0218 ～ +0.0014|−0.0374 ～ −0.0068|20.3417 ～ 21.1432|−60.130 ～ +21.228
""",[12,22,24,20,22])
p('首段 s∈[0, 1/8] 的 L2 控制。S 主算、J 虚功、J 支承投影和 S 独核幅值上界分别约 9.870776、9.870776、9.870822、9.880656。外包宽度不同。历史足式 064 左双轴为 +7.123128 / −8.440993，右镜像反号，正向已见 +8.440993。共用件可用 ±9.881 作对称筛查（设计目标建议），正向等值工况未获证。')
p('<b>已冻结</b>　±10 仅为单曲柄数学容量，N-A 未设独立角硬限。±49° / ±51° 约束原腿轴。<b>待 JP 确认</b>　持续保持时长、额定矩、动态峰值及持续时间、冲击和过行程。')
sub('计算得到　仅有条件速度，实际转速待 JP 确认')
p('以 E0 初相 135° 为零。历史各轴行程跨度各约 81.357°，含 450 mm 孤立姿态，未贯通切换。历史匀速进度下最大区间平均转速约 5.263331/T足式、12.458164/T收纳 rpm，T 以秒计。')
p('G2 指定路径左轴固定，右轴 |n₁|≤0.281|ds/dt|、|n₂|≤0.534|ds/dt| rpm。取归档预条件矩阵 Y、预测导数 d、q≥‖I−YHᵤ‖∞。由 Hᵤ(u′−d)=−(Hᵤd+Hₛ)，记 DF = Hᵤd+Hₛ，则 ‖u′−d‖∞ ≤ (maxᵢ Σₖ |Yᵢₖ| sup|DFₖ|)/(1−q)。用传动行对 r、p 两列的绝对界乘 (|dⱼ|+误差界) 求和，再乘 30/π。只作区间换算，未指定时间律。')
end('来源　 G2_S_68　 ·　 J_O_96　 ·　 H_angle_460　 ·　 H_speed')
start('05    /    作用端     •     N / N·m','输出载荷与内外支承')
p('<b>计算得到</b>　J 各轴在 O 处的支承外载，含曲柄重力。区间各分量取绝对端点上界后合成径向与倾覆范数，表值向外取整。A、B 列是支承对轴的径向反力幅值。')
table('轴|径向 Fr|轴向 Fa，外向正|倾覆 Mt|近 A 径向|远 B 径向',"""
L1|759.163|+90.572 ～ +93.266|2.23881|1153.660|396.699
L2|455.422|+31.744 ～ +32.627|0.78262|741.460|287.676
R1|1.428|−0.006 ～ +0.106|0.00210|2.371|0.944
R2|1.898|−0.263 ～ +0.013|0.00591|2.896|1.007
""")
box('<b>控制位置</b>　左 1 首段 leaf_00001，O 在原生 (−60,24,229) mm，A、B 在 (−72,24,229)、(−90,24,229)。各列为包络，不能把逐列最大值当成同一瞬时扳手。S 独核 765.80 N 为长杆轴压界，与输出轴向力不同。')
sub('计算得到　从曲柄到安装面')
p('O 处外力 f、外矩 M。Fa = a·f，fᵣ = f−Fa a，Mᵣ = M−(a·M)a，Fr = ‖fᵣ‖，Mt = ‖Mᵣ‖。输出保持矩 τ = −a·M。任意端面 H 的矩 Mᴴ = M+(O−H)×f，力臂用 m。')
p('J 以近座双向定位、远座浮动求解，Rᴮ = (a×Mᵣ + 0.012 fᵣ)/0.018，Rᴬ = −f−Rᴮ。壳体受力反向。F3S 向外由轴肩经垫圈顶近座，向内由端盖顶远座，轴向接触依间隙切换。J 的近座轴向分配不能直接用作实物双向止推认证。')
table('计算得到 · F 点分量幅值界|Fx|Fy|Fz|Mx|My|Mz',"""
左足|560.516|59.834|1072.365|18.029|11.707|8.805
右足|1.144|1.214|8.214|0.045|0.126|0.036
""")
p('J 的 F_on_CPE 使用 E 计算系，含驱动、支承桥、夹具的理想自重，勿再叠加 O 或轴座反力。历史 C 表用原生 CPE 系，足式最大径向约 686.570 N、轴向幅值 84.374 N、倾覆 2.025 N·m，保留各自质量与作用端。')
sub('支承及变形的设计边界')
p('<b>计算得到</b>　F3S 近远座在壳外延伸架上。Ø9.06 / Ø9 的居中径隙 0.030 mm。轮毂对壳台阶常温轴向差 0.20 mm，网格扣减后右 2 末段仅余 0.008314 mm。三个固定装配各 79 实例，历史干涉计数为零，另有 68 行非正筛查值。')
p('<b>待 JP 确认</b>　电机内部真实支承中心及跨距、轴向定位、支承刚度、预紧、允许挠度与倾角。若内部增加支点，须按刚度与游隙重分配反力。径隙、网格差和角空程均不能直接定为许用挠度。')
end('来源　 J/wrench.py　 ·　 J_O_96　 ·　 J_F_48　 ·　 F3S pairs.csv')

start('06    /    质量闭环     •     g','质量分配、供电与维护')
p('<b>已冻结</b>　原模型每足 N16 为 2 × (210 驱动 + 20 曲柄 + 40 长杆) + 80 支承桥 + 30 夹具 = 650。单驱质心设在 O−8a mm。保留件 220 和足板 173.6 另计。<b>设计目标</b>　每台 220～230，含输出轴，每足仍控制在 650。')
sub('计算得到　F3S 预算替换口径')
table('项目|每台或每套|计重约定',"""
自研驱动 m|220～230 目标|含轴、壳及随驱安装的内部件。编码器、出线、紧固和散热件逐件归属，未计入部分记入 Δm。
输出轴 / 壳代理|19.14625 / 21.00757|已包含在 m。按这两件留重，其余约 179.846～189.846。壳为占位，不能等同实重。
四耳杆 r|28.50971 / 29.10861|每足两套。偏重情景每套两轴承各增 0.08、同批管重增 5%，同向累计。
曲柄限位 c|11.02960|含垫圈与端盖，已扣归入杆件的上耳。
桥架 / 夹具|80 / 30 每足|已建桥杆、支座和螺钉 22.88082 在 80 内，不另加。实际夹具待补。
""",[22,26,52])
p('每足 m足 = 2(m+r+c)+110+Δm。下表仅列 Δm=0 的条件情景。左右机不同则用 m₁+m₂。额外净质量每足增加 1 g，等分单驱上限下降 0.5 g。')
m=read('mass')
table('含轴单驱|名义每足|名义余量|偏重每足|偏重余量',[[x['drive_incl_shaft_g']]+[f'{float(a[k]):.4f}' for a in (x,y) for k in ['total_g','free_g']] for x,y in zip(m[:3],m[3:])])
box('计算得到　等分单驱上限名义约 230.460695 g，偏重约 229.861790 g。若取 230 g，偏重每足需消减约 0.27642 g，另加任何正的 Δm。225 g 情景余 9.72358 g。以上未分配新增额度。')
sub('电气与维护空间')
p('<b>已冻结</b>　平台标称 24 V。<b>待 JP 确认</b>　供电范围、端口位置、回流与接地、线束外径及弯曲半径、插头拔出长度、编码器包络与零位标定、散热接触面和温升。横桥内孔 Ø4.4 和轴孔均未批准穿线，端盖已占用轴端。')
p('<b>计算得到</b>　按现有候选的装拆顺序，轴从外侧入壳，再装曲柄、垫圈、近远座和端盖。应保留 +w 端盖、−xᵦ 座钉、U 销两侧和线束拔插通道。旧 Ø16 工具只查距 U 17～29 mm 的短段，完整行程待核。')
p('铝 6061-T6、1045 冷拉钢为试算。双平面名义总隙 18 μm，圆弧直径差 24 μm。两材料各 −40/0/+40 K 与 ±3 μm 配对情景，居中换向空程名义约 0.264°、最不利约 0.499°。温差情景不构成热额定。')
end('来源　 F0F1_S_01/mass.py　 ·　 F3S verification.json　 ·　 mass.csv　 ·　 thermal.csv')
issues=batch('''
?|01 本体与定位|给定 H 相对 O 的 d、法兰孔圈、止口、端面及轴线公差、完整含附件外形。以叉臂、桥、邻件与工具联合校核。|空间与装配
?|02 输出与防脱|确认轴内端连接边界、圆角与退刀、配对公差、有效接触、螺纹及锁止冗余。确认轴向游隙与可接受回差。|双向可靠性
?|03 内部支承|提供真实站位、跨距、定位侧、载荷作用面、刚度、寿命、预紧、允许轴挠度与偏摆及侧向冲击。|反力与寿命
?|04 任务谱|确认保持时长、循环、s(t)、加速度、停启换向、轮式切换及动态载荷和双向过载时长。|额定矩与转速
?|05 测量与限位|指定零位、编码器位置/体积、分辨率、误差、线性区、止挡余量与可维护间隙。|可控行程
?|06 供电与热|明确 24 V 波动、峰值/持续电流、接插件、屏蔽、线缆路径、散热面、环境与允许温度。功率效率待实测。|出线与散热
?|07 宿主连接|补齐横桥到 F 的 24 mm 偏置连接、夹紧与抗转、紧固预载及反侧工具通道。|载荷传递
?|08 质量闭环|逐件确定质量上下限、同批相关性、质心和惯量、随动归属、净增量与两驱实称值。|真实质量承载
''')
csvsave('pending.csv',['状态','接口','所需输入','影响'],issues)
start('07    /    审核边界     •     JP','未决参数与原件索引')
table('状态|分组|下一版需要的真实输入|关联',issues,[14,18,50,18])
sub('复核范围和数据定位')
p('<b>计算得到</b>　对照 17 组 G2/S/J 闭区间、7 个 J 定姿记录及 S 独核。96 通道的径向、轴向、倾覆、近远反力与保持投影共 576 项对上 F3S drive.csv。3 套装配位姿与复开记录逐件匹配。两份 STEP 各核 8 个实体的圆柱面半径，另核壳、轴、曲柄关键顶点。未启动 CAD。')
table('文件组（data/）|字段与使用方法',"""
G2_S_68|按 case、axis 联表。s0/s1 为无量纲进度。S 与 A1 为主算和独核。rpm_per_abs_sdot 为条件系数。
J_O_96 / J_F_48|case + 轴或足。E 系位置 m、力 N、矩 N·m。lo/hi 为区间端点，固定姿态进度留空。J_Nm 为虚功，hold 为 O 点投影。
H_angle / wrench / bearing|以 post_id 与通道联表。460 条中足式 260、复合角 162、收纳 34、轮式 2、旧离地 2。无载荷的 196 条留空，旧离地单列。H 表略去 source 列。
CAD_237 / sources|位姿列依次是三根局部基向量及 E 系原点 m。来源表用工程相对路径，matched 指已有指纹核对，其他为本次定位。哈希不代表内容全审。
""",[34,66])
p('H 系列源自「第六轮_N16专用双驱动执行器设计需求反求」。F3S 读取 M4F3_20261215/S 的源码、BOM、事件和装配记录。主证据为 F0F1_G2_01、F0F1_S_01、F0F1_J_01 各 result。完整精度按 CSV 和归档原量，本文展示值有舍入。')
box('A1 审核意见　同意作为自研电机外部接口输入。暂缓锁定整体最大尺寸、实际额定与制造公差。冻结机构和历史证书维持原范围。')
end('PARAXIS　 /　 M4-G　 ·　 需求提取完成　 ·　 待 JP 确认')
css='''@page{size:A4;margin:0}*{box-sizing:border-box}body{margin:0;background:#e1eaf0;font:14px/1.56 "Microsoft YaHei",sans-serif;color:#142e40;font-variant-numeric:tabular-nums}section{width:210mm;height:297mm;position:relative;padding:13mm 15mm 14mm;margin:6mm auto;background:white;break-after:page}section:last-child{break-after:auto}header,footer{font-size:12px;font-weight:600;color:#296078;letter-spacing:.35px}header{border-bottom:2px solid #1d546c;padding-bottom:7px}footer{border-top:1px solid #8aa3b4;position:absolute;left:15mm;right:15mm;bottom:9mm;padding-top:7px;font-size:11px}span{float:right}.tag{margin-top:17px;font-size:12px;letter-spacing:1px;font-weight:bold;color:#007665}h1{font-size:29px;margin:3px 0 12px;line-height:1.32}section:first-child h1{font-size:36px;margin:22px 0}h2{font-size:17px;color:#006959;margin:17px 0 6px}table{border-collapse:collapse;width:100%;font-size:13px;line-height:1.47;margin:11px 0}td{padding:6px 7px;border-bottom:1px solid #d8e3e9}tr:nth-child(odd){background:#f1f6f7}tr:first-child{background:#163e54;color:white;font-weight:600}td:first-child{font-weight:bold;white-space:nowrap}p{margin:9px 0}aside{margin:15px 0;padding:12px 16px;border-left:4px solid #b46025;background:#fdf3e8;color:#693718}.dense table{font-size:12.1px;line-height:1.39}.dense td{padding:1.5px 4px}.dense table{font-size:12px;line-height:1.3}section:nth-child(3) p{font-size:13px;line-height:1.46}section:nth-child(7) td{padding:2.8px 6px}section:nth-child(7) aside{margin:10px 0;padding:8px 12px}section:nth-child(4) td{padding:5px 7px}svg{width:100%;height:auto;display:block}b{color:#006959}aside b{color:inherit}@media print{section{margin:0}body{background:white}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}'''
save('N16_V1.0.html','<!DOCTYPE html><html lang="zh-CN"><meta charset="utf-8"><title>N16 自研关节电机机械接口需求规格书 V1.0</title><style>'+css+'</style><body>'+''.join(pages)+'</body></html>')

