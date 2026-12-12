"""Read-only solver embargo, source access trace, and nominal geometry checks."""
import sys, json, hashlib, os, platform
from pathlib import Path
import numpy as np
import scipy
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
read=set()
active=set()
def opened(e,a):
    if e=="open" and isinstance(a[0], (str,bytes)):
        text=os.fsdecode(a[0])
        if text.lower().startswith("e:\\paraxis") and os.path.isfile(text):
            if not isinstance(a[1],str) or not any(c in a[1] for c in "wax+"):
                read.add(str(Path(text).resolve()))
sys.addaudithook(opened)
def blocked(*a,**k):
    raise RuntimeError("A0 forbids solver calls")
for name in ("linprog","root","root_scalar","least_squares","minimize","milp","fsolve"):
    setattr(scipy.optimize,name,blocked)
import n16_model as m

approved=m.read(HERE/"A0_签批附录34项指纹.json")
files={int(v["id"]):Path(v["path"]) for v in approved["appendix"]}
if len(sys.argv)>1 and sys.argv[1]=="--model":
    import n16_baseline
def invoked(frame,event,_):
    if event=="call":
        code=frame.f_code
        if code.co_filename.lower().startswith("e:\\paraxis"):
            active.add((code.co_filename,code.co_name))
sys.setprofile(invoked)
try:
    ctx=m.configuration(files)
    specs=[]
    for side in "LR":
        for i in (0,1,16,32,48,63,64,65,66,68,72,76,80):
            st,h,_=m.state(ctx,side,i)
            geom=m.foot_geometry(st,ctx[-1])
            specs.append(dict(side=side,frame=i,lift_m=h,leg_deg=st["motor_deg"],theta_deg=st["theta_deg"],
                sole_gaps_m=st["pressure_lowest_m"],wheel_gaps_m=st["wheel_gaps"],issue=m.hp.u.geom(st,side,h),
                N16={key:dict(q_rad=f["q"], angle_deg=f.get("angle_deg"), resolution=f.get("resolution"),
                                stop=f["k"]["stop"], space=f.get("space")) for key,f in zip("LR",geom)}))
    m.save("A0_签批角窗口径及代理预检.json",dict(records=specs,stop_angles="未知；逐条物理外向轴、E0 装配参考",
           leg_order=m.NAMES[:8],ankle_order=m.NAMES[8:],limits="腿轴 ±49°，腿 θ 80–100°；N16 不继承腿轴角窗"))
    if len(sys.argv)>1 and sys.argv[1]=="--model":
        n16_baseline.run(files,ctx)
finally:
    sys.setprofile(None)
    for obj in sys.modules.values():
        f=getattr(obj,"__file__","")
        if f and str(f).lower().startswith("e:\\paraxis") and Path(f).exists():
            read.add(str(Path(f).resolve()))
    m.save("A0_原件实际读取路径与执行函数.json",dict(paths=sorted(read),functions=sorted(active),
           environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,os=platform.platform())))
