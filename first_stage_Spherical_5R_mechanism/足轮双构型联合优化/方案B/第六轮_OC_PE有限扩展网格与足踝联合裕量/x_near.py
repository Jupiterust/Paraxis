"""Alternate LP and virtual work at the decisive joint-margin postures."""
from x_diag import *


class ReferenceIPM(Ledger):
    def lp(self,key,mat,obj=None,method="highs-ipm"):
        return super().lp(key,mat,obj,"highs-ipm")


def build():
    modes()
    ledger=ReferenceIPM("verify","代表点临界档异解法复核")
    ids=[a for a in read("450代表点及选择理由.json")["ids"] if a!=REF_ID]
    cs=configs();r=collect_current();checked=[]
    additions=[]
    diag=Ledger("diag","代表点21档同分支补查")
    if len(ids)>1:
        lead=ids[1];cfg=cs[lead]
        with n.free_roll_model(),diag.at(lead):
            setup=c.case_setup(cfg)
            for e in EV:
                q=best(x for x in proof_group(r,lead,e,16) if x["side"]=="R")
                if not q or diag.count+3>diag.cap:continue
                x,h=gd.optimize_endpoint(diag,f"{lead}/{e}/paired_21_optim",setup,cfg,"opt21","R",q["pose"],lift(e),calls_max=38)
                for side in SIDES:
                    p=flip(x,side)
                    f=gd.check(diag,f"{lead}/{e}/{side}/paired_21",setup,cfg,"coupled21",e,side,p,lift(e))
                    additions.append(point_event(lead,e,side,"same_branch_21_reselect",21,p,f,h,source=q["pose"]))
    dump("联合21档代表点配对重选.json",additions)
    r+=additions
    plan=[(id,e,side,tier) for tier in (16,21) for id in ids for e in EV for side in SIDES]
    dump("代表点临界复核登记.json",dict(plan=plan,rule="16 N·m before 21 N·m; independently reassemble at exactly the saved pose"))
    with n.free_roll_model():
        for id,event,side,tier in plan:
            if ledger.count>=ledger.cap:break
            cfg=cs[id];setup=c.case_setup(cfg)
            hit=best(x for x in proof_group(r,id,event,tier) if x["side"]==side)
            if hit is None:
                checked.append(dict(id=id,event=event,side=side,tier=tier,status="no_saved_witness"))
                continue
            p=hit["pose"]
            with ledger.at(id):
                q=gd.check(ledger,f"{id}/{event}/{side}/{tier}",setup,cfg,f"coupled{tier}",event,side,p,lift(event))
            if q["accepted"]:
                st=c.pose_at(cfg,*setup,p,side,lift(event))
                fd=c.compare_power(st,q)
                d=peak(q)-peak(hit["fit"])
            else:fd=None;d=None
            checked.append(dict(id=id,event=event,side=side,tier=tier,status=q["status"],pose=p,stage=hit["stage"],
                    fit=q,net_virtual_work=fd,peak_diff_Nm=d,
                    matched=bool(fd and abs(d)<1e-6 and fd["combined_peak_error_Nm"]<1e-6)))
    dump("代表点临界档独立压力及虚功复核.json",checked)
    print("cross solver",ledger.count,sum(q.get("matched",False) for q in checked),flush=True)


if __name__=="__main__":build()

