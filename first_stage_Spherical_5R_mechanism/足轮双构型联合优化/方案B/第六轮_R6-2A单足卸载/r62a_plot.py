"""Plot only joined, strictly verified 17-node and dense certificates."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from r62a_common import *


def main():
    coarse=csv_rows(HERE/"R62A_最佳17节点逐帧.csv")
    dense=csv_rows(HERE/"R62A_加密逐节点.csv")
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout="constrained")
    for k,(name,_control,_feet,wide) in enumerate(SPECS):
        rows=[r for r in coarse if r["case_id"]==name and r.get("joined_metrics")]
        if not rows:
            continue
        x=[float(r["time_s"]) for r in rows]
        y=[float(r["joined_left_N"]) for r in rows]
        moments=[json.loads(r["joined_metrics"])["peak_Nm"] for r in rows]
        label=name.replace("_"," ") + (" (diagnostic)" if wide else "")
        style="--" if wide else "-"
        c=f"C{k}"
        axs[0].plot(x,y,style,marker=".",label=label,color=c)
        axs[1].plot(x,moments,style,marker=".",label=label,color=c)
        dense_rows=[r for r in dense if r["case_id"]==name and r.get("joined_metrics")]
        if dense_rows:
            axs[0].scatter([float(r["time_s"]) for r in dense_rows],
                           [float(r["joined_left_N"]) for r in dense_rows],s=10,facecolors="none",edgecolors=c)
    for ax in axs:
        ax.set_xlabel("Declared numerical time (s)")
        ax.grid(alpha=.22)
    axs[0].axhline(0,color=".45",linestyle=":",linewidth=1)
    axs[0].set_ylabel("Left foot normal load (N)")
    axs[0].legend(fontsize=7)
    axs[1].axhline(11.16,color=".45",linestyle=":",linewidth=1,label="11.16 N m continuous")
    axs[1].set_ylabel("Maximum of eight actuator torques (N m)")
    axs[1].legend(fontsize=7)
    fig.suptitle("Paraxis R6-2A · Verified node values\nOpen circles indicate the independent dense pressure check.")
    fig.savefig(HERE/"R62A_左足卸载与八轴力矩.png",dpi=165)


if __name__=="__main__":
    main()