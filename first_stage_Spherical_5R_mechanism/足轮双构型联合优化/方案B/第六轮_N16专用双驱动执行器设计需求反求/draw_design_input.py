
"""Draw interface views and one-page design card from saved readback tables."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.patches import Rectangle,Circle,Arc
import matplotlib.pyplot as plt

P=Path(__file__).resolve().parent
font_path=Path(r"C:\Windows\Fonts\msyh.ttc")
font_manager.fontManager.addfont(font_path)
name=font_manager.FontProperties(fname=font_path).get_name()
matplotlib.rcParams.update({"font.family":name,"axes.unicode_minus":False,"pdf.fonttype":42,"axes.spines.top":False,
                           "axes.spines.right":False})
TEXT="#17324b"; BLUE="#246891"; GREEN="#23795d"; ORANGE="#b5753b"; GRID="#e8eef5"

def j(f):return json.loads((P/f).read_text(encoding="utf8"))
def read(f):
    with (P/f).open(encoding="utf-8-sig",newline="") as i:return list(csv.DictReader(i))

def build_views():
    geom=j("A_右手坐标与尺寸链.json")["feet"]
    fig,ax=plt.subplots(2,2,figsize=(13.8,9),gridspec_kw={"width_ratios":[1,1.42]})
    fig.patch.set_facecolor("white")
    fig.suptitle("N16  双侧执行器接口基准 | 原生 CPE 右手系",x=.055,y=.971,ha="left",fontsize=19,color=TEXT,weight="bold")
    fig.text(.055,.923,"AA2_CPE-1  ·  E0 装配基准  ·  点位 mm  ·  H1/H2 法兰待定  ·  研究占位按图示区段注明",color=BLUE,fontsize=10)
    for ri,side in enumerate("LR"):
        q=geom[side]
        os=np.array(q["O_native_mm"])
        us=np.array(q["U_E0_native_mm"])
        f=np.array(q["F_native_mm"])
        axes=np.array(q["physical_axis_native"])
        l,r=ax[ri]
        for v in (l,r):
            v.set_axisbelow(True)
            v.grid(color=GRID)
            v.tick_params(labelsize=8,colors=TEXT)
            v.set_aspect("equal",adjustable="box")
        l.set_title(f"{'左' if side=='L' else '右'}足｜沿原生 x 看 (z–y)",loc="left",fontsize=12,color=TEXT)
        l.plot((210,254),(0,0),ls="--",lw=1,color=TEXT)
        l.add_patch(Rectangle((218.2,-6),15.8,12,facecolor="#deefe5",edgecolor=GREEN,linewidth=.9))
        for a,b in ((224,228),(230,234)):
            l.add_patch(Rectangle((a,3.5),b-a,2.5,facecolor=GREEN,edgecolor=GREEN,alpha=.82))
        l.axvline(236.2640402,linestyle=":",color=ORANGE,linewidth=1)
        l.plot([f[2],os[0,2]],[f[1],os[0,1]],color=BLUE,linewidth=1.4)
        l.plot([os[0,2],us[0,2]],[os[0,1],us[0,1]],color=BLUE,linewidth=2.6)
        l.scatter([f[2],os[0,2],us[0,2]],[f[1],os[0,1],us[0,1]],color=TEXT,s=26,zorder=3)
        l.annotate("F",(229,0),(226,-10),arrowprops={"arrowstyle":"-", "color":TEXT},color=TEXT,fontsize=9)
        l.text(223.8,25,"O1/O2",fontsize=9,color=TEXT)
        l.text(244,9.7,"U1/U2",fontsize=9,color=TEXT)
        l.text(230.2,13.4,"24",fontsize=9,color=BLUE)
        l.text(213,-15,"224–228  /  230–234",fontsize=8.2,color=GREEN)
        l.text(237.2,-6.1,"分叉首出",fontsize=8,color=ORANGE)
        l.set(xlim=(210,257),ylim=(-17,34),xlabel="原生 z → E",ylabel="原生 y")
        r.set_title(f"{'左' if side=='L' else '右'}足｜F 站横截面 (x–y)",loc="left",fontsize=12,color=TEXT)
        r.add_patch(Circle((0,0),6,facecolor="#deefe5",edgecolor=GREEN,lw=1.1))
        r.scatter([0],[0],color=GREEN,s=17,zorder=5)
        r.text(-2,-4.0,"F",fontsize=8.5,color=GREEN)
        r.plot([-100,100],[24,24],lw=1,color=BLUE,linestyle="--")
        for ci,(O,A) in enumerate(zip(os,axes),1):
            x=O[0]; sign=np.sign(A[0])
            inner=x-sign*16
            r.add_patch(Rectangle((min(x,inner),14),16,20,facecolor="#cce3f0",edgecolor=BLUE,lw=.8))
            r.scatter([x],[24],color=TEXT,s=27,zorder=5)
            r.text(x-4,36.1,f"O{ci}",color=TEXT,fontsize=9)
            for d,tt in ((12,"A"),(30,"B")):
                v=x+sign*d
                r.plot((v,v),(19.5,28.5),color=ORANGE,lw=2)
                r.text(v-2,14.7,tt,fontsize=8,color=ORANGE)
            r.annotate("",xy=(x+sign*36,32),xytext=(x+sign*6,32),
                       arrowprops={"arrowstyle":"->","color":BLUE,"lw":1.2})
            r.text(sign*80-3,34.0,f"+a{ci}",fontsize=8,color=BLUE)
        r.annotate("",xy=(os[0,0],47),xytext=(os[1,0],47),arrowprops={"arrowstyle":"<->","color":TEXT,"lw":.9})
        r.text(0,48.5,"120 mm",ha="center",color=TEXT,fontsize=9)
        r.text(0,17.2,"同轴共用段",ha="center",color=BLUE,fontsize=9)
        r.text(0,10.9,"全长及线束外廓待核",ha="center",fontsize=8,color="#607889")
        r.set(xlim=(-104,104),ylim=(-9,54),xlabel="原生 x",ylabel="原生 y")
    fig.text(.055,.035,"O 为输出扳手参考。H = O + d·a，d 待设计。A/B 为外侧 12/30 mm 支承试算。每轴正转按 +a 右手定则。",
             color=TEXT,fontsize=9)
    fig.subplots_adjust(left=.10,right=.96,bottom=.11,top=.848,hspace=.33,wspace=.29)
    fig.savefig(P/"A_N16双侧接口基准图.png",dpi=170)
    fig.savefig(P/"A_N16双侧接口基准图.pdf")
    plt.close(fig)

def card():
    a=j("N16需求反求控制值机读.json")
    c=a["control064"]
    br=a["control064_support"][0]
    f=a["control064_clamp"]
    def f2(z):return f"{z:.3f}"
    fig=plt.figure(figsize=(8.27,11.69),facecolor="white")
    def text(x,y,s,size=10,color=TEXT,weight="normal"):
        return fig.text(x,y,s,fontsize=size,color=color,ha="left",va="top",weight=weight)
    def hr(y,title):
        fig.add_artist(Rectangle((.075,y-.035),.85,.035,transform=fig.transFigure,facecolor="#eaf3f8",edgecolor="none"))
        text(.087,y-.008,title,11.2,BLUE,"bold")
    def line(x,y,s,col=TEXT): text(x,y,s,9.5,col)
    text(.073,.953,"N16  专用双驱动执行器",23,TEXT,"bold")
    text(.075,.907,"设计输入卡  /  01        Paraxis · 2026-12-04 · v1.0",10.5,BLUE)
    hr(.870,"接口 | 归档可直接用")
    line(.088,.820,"O1／O2 中心距 120 mm。相对 F 法向 +24 mm，同纵向站。")
    line(.088,.794,"F = (0, 0, 229.0) mm，CPE Ø12 mm，z 由 C 指向 E。")
    line(.088,.768,"脚斑 224–228、230–234 mm。靠分叉端余量 0。固定 F 时 w + 2δ ≤ 10 mm。")
    line(.088,.742,"E0 各输出 θ=0，曲柄半径 24 mm，初相 135°。Hi = Oi + diai，外伸待定。")
    hr(.703,"双轴需求 | 同帧、同作用端")
    line(.088,.653,f"064 左强足 · B-explicit-0230    τ1 = {c['tau1_Nm']:+.6f}、τ2 = {c['tau2_Nm']:+.6f} N·m")
    line(.088,.627,"064 右严格镜像 · B-explicit-0233    −7.123128／+8.440993 N·m")
    line(.088,.601,"左轴 1 角域 −60.130°～+21.227°，左轴 2 −21.227°～+60.130°。右侧对应换号。")
    line(.088,.575,"均匀进度条件下，足式最大区间平均 5.263/Tfoot rpm，踝内收纳 12.458/Tstow rpm。")
    line(.088,.549,"T 用秒。未给真实时间律。保持时长、占空、重复周期和散热边界待定。")
    hr(.509,"支承与装拆 | 条件反求")
    line(.088,.459,f"064 左通道 1 · 近/远站外向 12/30 mm：{f2(br['near_combined_N'])}／{f2(br['far_radial_N'])} N。")
    line(.088,.433,f"F 纯摩擦必要下界 µN ≥ {f2(f['pure_friction_muN_lower_N'])} N。须另核夹压、防转和机械限位。")
    line(.088,.407,"两台内向占位满足 ℓ1+ℓ2+g≤120 mm。目前只核到每轴内侧 16 mm 区段。")
    line(.088,.381,"Ø16 短规具代理最小余量 3.060 mm。完整退销、反侧止转及线束拔插待图。")
    hr(.341,"每足质量与需确认输入")
    line(.088,.291,"移除旧驱动 650 g，既有共用件约 220 g。共用件原样保留时，等质量要求")
    line(.088,.265,"两驱动合计 ≤650−Δm外围 g。壳、桥、支承、曲柄、线束按实际边界各记一次。")
    line(.088,.239,"请确定：输出面外伸、两站和留置方式、真实夹持/热边界、动作及保持时标、质量增量。")
    line(.088,.213,"扳手与质心惯量均随参考点、实际结构和质量变化。先用交付表对齐坐标。")
    fig.add_artist(Rectangle((.075,.091),.85,.077,transform=fig.transFigure,facecolor="#f0f5fa",edgecolor="none"))
    text(.088,.151,"读表顺序",9.8,BLUE,"bold")
    line(.088,.126,"A 双侧接口图  →  B 双通道逐行  →  C O1/O2/F 六维扳手  →  D 每轴/足质量分配")
    text(.075,.069,"证据范围  15 kg 冻结准静态载荷、几何代理及独立算术复核。实物持续、强度和热资格待证。",8.1,"#567188")
    fig.savefig(P/"D_N16一页设计输入卡.pdf")
    plt.close(fig)
    import pymupdf
    for src,dest in (("D_N16一页设计输入卡.pdf","D_N16一页设计输入卡.png"),):
        with pymupdf.open(P/src) as doc:
            assert len(doc)==1 and "专用双驱动执行器" in doc[0].get_text()
            doc[0].get_pixmap(matrix=pymupdf.Matrix(1.45,1.45)).save(P/dest)

if __name__=="__main__":
    build_views()
    card()


