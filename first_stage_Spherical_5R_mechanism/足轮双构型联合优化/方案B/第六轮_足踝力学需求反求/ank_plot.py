"""Plot numerical bounds and load witnesses, with unsupported intervals omitted."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ank_common import *


def main():
    d=readl(HERE/"独立加密逐帧.jsonl")
    u=readl(HERE/"卸载逐帧联合可行集.jsonl")
    fig, ax=plt.subplots(2,2,figsize=(12,7),layout="constrained")
    for q in dict.fromkeys((x["case"],x["topology"]) for x in d):
        rows=[x for x in d if (x["case"],x["topology"])==q and x["status"]==0]
        text=q[0].split("_")[0]+(" offset" if q[1]==TOPO[1] else " common")
        ax[0,0].plot([x["t"] for x in rows],[x["forces_N"][0][0][2] for x in rows],label=text)
        ax[0,1].plot([x["t"] for x in rows],[x["peak_Nm"] for x in rows],label=text)
    ax[0,0].set_ylabel("Left-foot normal load (N)")
    ax[0,0].legend(fontsize=8)
    ax[0,1].set_ylabel("Peak of eight motor torques (N m)")
    ax[0,1].axhline(11.16,color=".3",linestyle="--",linewidth=1)
    for k,axis in enumerate(("L_Pitch","R_Pitch")):
        a=ax[1,k]
        g=sorted([x for x in u if x["case"]==PRIMARY and x["topology"]==TOPO[1]],key=lambda x:x["frame"])
        y=[]
        for x in g:
            data={y["direction"]:y.get("projection_Nm",np.nan) for y in x["refs"]["C2_remote"].get("support",())}
            y.append([-data.get(axis+"_min",np.nan),data.get(axis+"_max",np.nan)])
        y=np.array(y)
        t=[x["time_s"] for x in g]
        a.fill_between(t,y[:,0],y[:,1],color="tab:blue",alpha=.22,label="Axis projection of inverse contact set")
        a.plot(t,[x["C2_transfer_Nm"][1+2*k] for x in g],color="tab:blue",marker=".",label="Existing C2")
        a.set_ylabel(f"{axis.replace('_',' ')} Q (N m)")
        a.legend(fontsize=8)
    for a in ax.ravel():
        a.grid(alpha=.2)
        a.set_xlabel("Numerical path time (s)")
    fig.suptitle("Paraxis · Ankle demand and independently replayed unloading paths")
    fig.savefig(HERE/"足踝包络与卸载复核.png",dpi=170)


if __name__=="__main__":
    main()