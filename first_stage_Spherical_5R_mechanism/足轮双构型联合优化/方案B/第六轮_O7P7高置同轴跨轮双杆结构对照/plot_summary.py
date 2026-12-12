"""Plot matched archivally evaluated spatial and transmission trade-offs."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

o=Path(__file__).resolve().parent
b=json.loads((o/"B_晋选及完整回放汇总.json").read_text(encoding="utf8"))
p=json.loads((o/"C_组合及候选决策.json").read_text(encoding="utf8"))
f,ax=plt.subplots(1,2,figsize=(10.5,4.2),layout="constrained")
a=[z for z in p["compare_indices"] if z["node"]==64 and z["seed"] in ("B01","B02","B03")]
x=np.arange(3)
epsilon=0
ax[0].bar(x,[z["wheel_B_minus_ref_mm"] for z in a],color="#326C75",label="Wheel clearance change (mm)")
ax[0].bar(x+.27,[z["EI_delta_Nm2"][0] for z in a],width=.25,color="#A45332",label="Rod 1 EI change (N·m²)")
ax[0].axhline(0,color="#435057",lw=.8)
ax[0].set(xticks=x,xticklabels=[z["seed"] for z in a],title="Relocation only · left 064 · relative to G08")
ax[0].legend(frameon=False,fontsize=8)
rows=b["complete"]
for n,color in (("A","#474c51"),("B04","#b16b32"),("B05","#256a76")):
 r=rows[n]
 u=r["min_wheel_3D_mm"]["value"]
 v=r["EI_max"]["value"]
 ax[1].scatter(u,v,s=90,color=color,zorder=3)
 ax[1].annotate(n if n!="A" else "G08",xy=(u,v),xytext=(6,7),textcoords="offset points",color=color)
ax[1].set(title="456 conditions per geometry",xlabel="Minimum certified wheel-proxy clearance at samples (mm)",
          ylabel="Peak required EI (N·m²) · SF = Ke = 1")
ax[1].set_ylim(0,12.7);ax[1].set_xlim(13,23);ax[1].grid(alpha=.22)
f.suptitle("O7P7 · high-mounted differential ankle",fontsize=13)
f.savefig(o/"C_空间与屈曲代价对照.png",dpi=165)

