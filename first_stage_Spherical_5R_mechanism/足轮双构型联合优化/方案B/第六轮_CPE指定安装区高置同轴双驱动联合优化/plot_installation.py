
"""Plot A package from saved coordinates; no transmission evaluation."""
import csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Wedge

P=Path(__file__).resolve().parent
FRAME=json.loads((P/'A_安装模型.json').read_text(encoding='utf8'))
MAP=FRAME["maps"]["L"]
with (P/'B_冻结种子杆长与分支.csv').open(encoding='utf-8-sig',newline='') as f:
    seed={(r["seed"],r["side"]):r for r in csv.DictReader(f)}
with (P/'A_原生坐标核对.csv').open(encoding='utf-8-sig',newline='') as f:
    coords={r["side"]:r for r in csv.DictReader(f)}

def obj(r,k):return np.array(json.loads(r[k]))
CE=float(coords["L"]["CE_mm"])
zw=float(coords["L"]["W_z_native_mm"])
palette=('#568850','#277fb7','#d07435')
fig, ax=plt.subplots(1,2,figsize=(13,5.1),gridspec_kw={'width_ratios':[1.3,1]})
for x in ax:
    x.grid(color='#d4dfeb',linewidth=.6,alpha=.55)
    x.set_axisbelow(True)
ax[0].plot([0,CE],[0,0],color="#455974",lw=1.5,label="CPE centerline")
ax[0].add_patch(Rectangle((218.2,-6),15.8,12,facecolor='#7fbe85',edgecolor='none',label="12 mm contact zone"))
ax[0].set_aspect('equal',adjustable='box')
ax[0].set_xlim(155,445);ax[0].set_ylim(-100,100)
ax[0].add_patch(Circle((zw,0),83.50718781016766,fill=False,color='#506079',lw=1.5,label='Main tire projection'))
ax[0].axvline(236.2640402,color='#8d687c',linestyle='--',label='Fork first break-out')
for name,col in zip(('N01','N02','N03'),palette):
    g=seed[name,'L']
    o=obj(g,'drive_station_midpoints_m')[0];e=obj(g,'output_crank_eye_E0_m')[0]; p=obj(g,'plate_eyes_comp_m')[0]
    u=np.array(MAP["u"]); n=np.array(MAP["nw"])
    pts=np.stack([o,e,p])
    z=CE-1000*(pts@u); y=1000*(pts@n)
    ax[0].plot(z,y,'o-',color=col,markersize=3,label=f"{name} | z F = {g['z_F_mm']} mm")
ax[0].set(title="Side projection at native E0",xlabel="Native part z (mm) | C → E",ylabel="Normal offset (mm)")
ax[0].legend(loc='lower left',fontsize=7,ncol=2)
S=seed['N02','L']
# Look along the common CPE centerline. The plotted axis signs are from the
# model-positive wheel axis; local native +x is the opposite at E0.
ax[1].set_aspect('equal')
ax[1].set_title("Along CPE | neutral installation, N02")
ax[1].add_patch(Circle((0,0),6,color='#5e9f68',label="12 mm CPE"))
ax[1].add_patch(Wedge((0,0),8,30,150,width=2,color='#c56937',alpha=.6,label="Named clamp envelope"))
ax[1].add_patch(Wedge((0,0),8,210,330,width=2,color='#c56937',alpha=.6))
ax[1].plot([-63,63],[12,12],color='#426d9b',ls='--',lw=1)
for sig in (-1,1):
    ax[1].add_patch(Rectangle((min(sig*60,sig*44),2),16,20,facecolor='#76a8cc',alpha=.65,label="Housing proxy" if sig==1 else None))
    ax[1].plot([0,0,sig*44],[8,12,12],color='#a0643d',lw=2,label="Bridge centerline proxy" if sig==1 else None)
    ax[1].annotate('',xy=(sig*75,12),xytext=(sig*58,12),arrowprops=dict(arrowstyle='->',color='#355573'))
ax[1].set(xlim=(-81,81),ylim=(-32,46),xlabel="Signed wheel-axis coordinate (mm)",ylabel="CPE normal (mm)")
ax[1].legend(loc='lower left',ncol=2,fontsize=7)
fig.tight_layout()
fig.savefig(P/"01_原生E0安装两视叠图.png",dpi=174)
plt.close(fig)

