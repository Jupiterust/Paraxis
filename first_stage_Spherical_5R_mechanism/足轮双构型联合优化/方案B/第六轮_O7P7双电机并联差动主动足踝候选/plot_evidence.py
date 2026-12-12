"""Render the frozen point and interval comparison from delivered CSVs."""
from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out=Path(__file__).resolve().parent
def read(name):
    with (out/name).open(encoding="utf-8-sig",newline="") as file:
        return list(csv.DictReader(file))
grid=read("B_复合足式角域9x9.csv")
line=read("B_450mm_17点内部角连通.csv")
proof={p["seed"]:p for p in json.loads((out/"C_常数区间复核.json").read_text(encoding="utf-8"))}
fig,ax=plt.subplots(2,2,figsize=(10,7),layout="constrained")
for k,name in enumerate(("G08","G13")):
    f=[d for d in grid if d["seed"]==name and d["side"]=="L"]
    pos=np.rad2deg(np.array([json.loads(d["q_rad"]) for d in f]))
    vals=[1000*json.loads(d["A_singular_m_rad"])[-1] for d in f]
    b=np.rad2deg(np.asarray(proof[name]["box_p_qR_rad"]))
    alpha=ax[0,k]
    alpha.add_patch(plt.Rectangle((b[0,0],b[1,0]),b[0,1]-b[0,0],b[1,1]-b[1,0],
                                 ec="#145A5D",fc="#E1F2F1",lw=1.4))
    dots=alpha.scatter(pos[:,0],pos[:,1],c=vals,vmin=8,vmax=28,cmap="viridis",s=34)
    alpha.set(xlabel="Pitch (deg)",ylabel="Mirrored Roll (deg)",
              title=f"{name} | 81 sampled points and certified box")
    fig.colorbar(dots,ax=alpha,label="Minimum singular value of A (mm/rad)")
    f=sorted([d for d in line if d["seed"]==name and d["side"]=="L"],key=lambda p:float(p["progress"]))
    x=[float(d["progress"]) for d in f]
    a=[1000*json.loads(d["A_singular_m_rad"])[-1] for d in f]
    b=[1000*min(map(abs,json.loads(d["B_m_rad"]))) for d in f]
    w=ax[1,k]
    w.plot(x,a,"o-",label="Minimum singular value of A",color="#145A5D",markersize=3)
    w.plot(x,b,"s-",label="Minimum abs(B)",color="#B3542A",markersize=3)
    w.set(xlabel="Internal ankle path fraction",ylabel="mm/rad",title=f"{name} | E0 to 450 mm ankle-only diagnostic")
    w.grid(alpha=.25);w.legend(loc="best",fontsize=8)
fig.suptitle("Paraxis O7P7 active differential ankle | left shown, right mirrored",fontsize=13)
fig.savefig(out/"B_角域与同支覆盖图.png",dpi=170)

