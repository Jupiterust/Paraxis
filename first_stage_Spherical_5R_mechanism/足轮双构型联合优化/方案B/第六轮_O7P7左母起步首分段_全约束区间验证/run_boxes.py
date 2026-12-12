"""Run the independently budgeted certification tree without calling any optimizer."""
import argparse
from collections import Counter
from pathlib import Path

import cert_data as d
import packages as p


def cover(leaves):
    z=sorted(leaves,key=lambda x:x["t"])
    return bool(z) and z[0]["t"][0]==0. and z[-1]["t"][1]==.5 and all(
         a["t"][1]==b["t"][0] for a,b in zip(z,z[1:]))


def phase(dd,pack,fn):
    queue=[(0.,.5,0,None)]
    leaves=[]
    unresolved=[]
    while queue:
        l,r,k,parent=queue.pop(0)
        if sum(x["pack"]==pack for x in d.journal())>=d.CAP[pack]:
            unresolved.append(dict(t=[l,r],depth=k,reason="分包上限"))
            unresolved.extend(dict(t=[a,b],depth=z,reason="分包上限") for a,b,z,_ in queue)
            break
        row=d.logging(pack,"严格向外区间批量验证",(l,r),k,128,lambda:fn(dd,l,r),parent)
        if row["passed"]:
            leaves.append(row)
        elif k<16:
            mid=(l+r)/2
            queue.extend([(l,mid,k+1,row["id"]),(mid,r,k+1,row["id"])])
        else:
            unresolved.append(dict(t=[l,r],depth=k,reason="深度上限或区间未通过",id=row["id"]))
    result=dict(package=pack,full=cover(leaves) and not unresolved,closed_leaves=[k["id"] for k in leaves],
                    intervals=[k["t"] for k in sorted(leaves,key=lambda z:z["t"])],unresolved=unresolved)
    d.save(f"{pack}_覆盖结论.json",result)
    return result


def main():
    d.pins()
    model=d.prepare()
    if not d.journal():
        def pilot():
            x=d.jmodel(model["c"],0.,.5)
            return dict(formal=False,passed=None,H_dd=[d.enclosure(d.J.lift(z).dd) for z in x["H"]])
        d.logging("A","H 二阶包络试算",(0.,.5),0,128,pilot)
    for pack,fn in (("A",p.balance),("B",p.contact),("C",p.transfer)):
        assert not any(v["pack"]==pack and v.get("formal")!=False for v in d.journal())
        z=phase(model,pack,fn)
        if not z["full"]:
            break


if __name__=="__main__":
    main()
