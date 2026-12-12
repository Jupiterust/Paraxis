"""Plot only verified samples of bounded R6-2 path prefixes."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from r62_detailed import read_jsonl

HERE=Path(__file__).resolve().parent


def main():
    records=read_jsonl(HERE/"R6-2_详细实时摘要.jsonl")
    traces=read_jsonl(HERE/"R6-2_详细实时逐帧.jsonl")
    with (HERE/"R6-2_卸载局部补偿逐帧.csv").open(encoding="utf-8-sig",newline="") as stream:
        refined=list(csv.DictReader(stream))
    for row in refined:
        row["step"]=int(row["step"])
        for field in ("torques_Nm","forces_N","coupled_torques_Nm","coupled_forces_N"):
            if row.get(field):
                row[field]=json.loads(row[field])
            else:
                row.pop(field,None)
    fig,axes=plt.subplots(2,3,figsize=(13,6.7),sharex="col",layout="constrained")
    for zone,name in enumerate(("N0372","H4008-control","H2624-control")):
        rows=[r for r in records if r["id"]==name]
        best=max(rows,key=lambda r:(r.get("n_pointwise",0),r.get("E1_search_diagnostic") is not None))
        data=[r for r in traces if r["id"]==name and r["attempt"]==best["attempt"] and r["pair_case"]==best["pair_case"]]
        good=[r for r in data if r["status"]=="pointwise_pass" and "torques_Nm" in r]
        alternative=[r for r in refined if r["id"]==name and r["pair_case"]==best["pair_case"]]
        alternate_pass=[r for r in alternative if r["status"]=="pointwise_pass" and "torques_Nm" in r]
        if len(alternate_pass)>len(good):
            data,good=alternative,alternate_pass
        fail=next((r["step"] for r in data if r["status"]!="pointwise_pass"),None)
        good.sort(key=lambda r:r["step"])
        x=[r["step"] for r in good]
        t=np.asarray([r.get("coupled_torques_Nm",r["torques_Nm"]) for r in good])
        f=np.asarray([r.get("coupled_forces_N",r["forces_N"]) for r in good])
        axs=axes[:,zone]
        for ax in axs:
            ax.grid(alpha=.18)
            if fail is not None:
                ax.axvline(fail,color="tab:red",alpha=.5,linestyle="--")
            ax.set_xticks(range(max(1,fail if fail is not None else max(x,default=0))+1))
        if len(x):
            for j in range(8):
                axs[0].plot(x,t[:,j],marker=".",label=f"M{j+1}")
            axs[1].plot(x,f[:,0,0,2],color="tab:purple",marker="o",label="Left foot")
            axs[1].plot(x,f[:,1,0,2],color="tab:orange",marker="o",label="Right foot")
        for bound in (-11.16,11.16):
            axs[0].axhline(bound,color=".55",linestyle=":",linewidth=1)
        axs[0].set_ylim(-13,13)
        axs[1].set_ylim(-5,155)
        axs[0].set_title(f"{name} · {len(good)} verified samples")
        axs[1].set_xlabel("Zero-based sample")
    axes[0,0].set_ylabel("Actuator torque (N m)")
    axes[1,0].set_ylabel("Foot normal load (N)")
    axes[0,0].legend(ncols=4,fontsize=7,loc="upper center")
    axes[1,0].legend(fontsize=8,loc="upper center")
    fig.suptitle("Paraxis R6-2 · Best replayed prefixes of the fixed controls\nDashed red marks the first failed sample; data extend only through the verified prefix.",fontsize=12)
    fig.savefig(HERE/"R6-2_固定对照_八轴与足载.png",dpi=165)


if __name__=="__main__":
    main()