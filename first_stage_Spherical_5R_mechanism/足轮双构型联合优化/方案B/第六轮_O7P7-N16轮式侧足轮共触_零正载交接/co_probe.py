"""Compare the authorized coarse references against explicit four-/three-wheel geometry."""
from co_load import *

COARSE=(0.,17/1024,1/16,1/8,1/4)
GE={1:"WA-L"}
def quick(ctx,tr,stat):
    q,meta=release_angle(ctx,tr)
    rr=[]
    for s in COARSE:
        for left,roll,dx,dz in [(None,0.,0.,0.),(None,np.deg2rad(6.),0.,0.),
                       (q,0.,0.,-.020),(.55*q,0.,.010,-.020),
                       (q,np.deg2rad(12),.010,-.018)]:
            mo=np.array([dx/.003,0,dz/.003,0.,stat*edge.parameters(tr,"C1",s)[0][3]/np.deg2rad(.25),0.])
            ans,d=spatial(ctx,tr,s,mo,(roll,0.,left),detail=False)
            def shot(z):return np.around(z,4) if z is not None else None
            print("s",s,"config",left,roll,dx,dz,d.get("issues",d.get("issue")),"f",shot(d.get("foot_offset_mm")),"gg",
                 shot(d.get("g_foot")),"wd",shot([w["contact_gap_m"] for w in d.get("wheels",[])]),"peak",
                 maxabs_val(d.get("geom",{}).get("angles")),flush=True)
def maxabs_val(v):
    return mx(v) if v is not None else None
if __name__=="__main__":
    c,t,*_=frozen()
    quick(c,t,0.)
