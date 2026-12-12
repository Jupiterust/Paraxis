"""Decompose cached rod vectors into tilt and free spin about the fixed pin."""
from study import O, table, csvs, np, json

def main():
    data=csvs(O/"B_456条同口径完整对比.csv")
    bank={}
    axes=json.loads((O/"A_全精度种子和坐标字典.json").read_text(encoding="utf8"))
    for g in ("G08","B04","B05"):
        for s in "LR":
            r=next(r for r in data if r["seed"]==g and r["side"]==s and r["direction"]=="L" and r["node"]=="0")
            bank[g,s]=json.loads(r["rod_directions_host"])
    rows=[]
    for r in data:
        g,s=r["seed"],r["side"]
        x=bank[g,s]
        d=json.loads(r["rod_directions_host"])
        geo=axes[("A" if g=="G08" else g)+"/"+s]
        for end in ("sole","crank"):
            for i,(ref,v) in enumerate(zip(x[end],d[end])):
                a=np.array([0.,1.,0.]) if end=="sole" else np.asarray(geo["a"][i])
                p=ref-(ref@a)*a
                q=v-(v@a)*a
                ang=np.degrees(np.arctan2(a@np.cross(p,q),p@q))
                tilt=np.degrees(np.arcsin(np.clip(v@a,-1.,1.)))
                rows.append(dict(seed=g,physical_side=s,frame=r["frame"],direction=r["direction"],version=r["version"],
                                 old_eval=r["local_eval"],end=end,rod=i+1,free_pin_rotation_from_E0_deg=ang,
                                 limited_tilt_signed_deg=tilt,fixed_pin_local=a,direction_local=v,neutral_direction_E0=ref,
                                 source="已计调用的存档方向向量；同一销轴分解"))
    table("C_四端绕销自由转动与受限偏摆.csv",rows)
if __name__=="__main__":main()

