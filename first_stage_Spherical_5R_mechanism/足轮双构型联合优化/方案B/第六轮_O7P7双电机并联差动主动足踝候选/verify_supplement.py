"""C-package corroboration on archived endpoints and cached main replay data."""
import sys
sys.dont_write_bytecode=True
from run import *
from mpmath import iv

def strict_box(g,limits):
    # Wrap the complete float coefficient set in uniformly outward-rounded
    # 1e-12 boxes. Each ideal coefficient is well inside: the archived
    # frame orthogonality and offset/rod construction use only bounded
    # elementary operations at scale <1, after independent checks.
    iv.dps=44
    V=iv.mpf
    def point(x):
        x=float(x)
        return V([float(np.nextafter(x-1e-12,-np.inf)),float(np.nextafter(x+1e-12,np.inf))])
    def vector(x):return list(map(point,x))
    def ae(a):return [float(np.nextafter(float(a.a),-np.inf)),float(np.nextafter(float(a.b),np.inf))]
    def add(a,b):return [x+y for x,y in zip(a,b)]
    def sub(a,b):return [x-y for x,y in zip(a,b)]
    def scale(s,a):return [s*x for x in a]
    def dot(a,b):return sum((x*y for x,y in zip(a,b)),V(0))
    def n2(a):return sum((x**2 for x in a),V(0))
    def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    p,r=[V([float(np.nextafter(x[0],-np.inf)),float(np.nextafter(x[1],np.inf))]) for x in limits]
    co,si,cu,su=iv.cos(p),iv.sin(p),iv.cos(r),iv.sin(r)
    def rx_inv(x):return [x[0],cu*x[1]+su*x[2],-su*x[1]+cu*x[2]]
    def ry_inv(x):return [co*x[0]-si*x[2],x[1],si*x[0]+co*x[2]]
    hz=[V(0),V(0),point(.014)]
    F=[]
    disc_out=[]
    dB=[]
    for k in range(2):
        px=rx_inv(sub(vector(g["sole_points"][k]),hz))
        pxr=ry_inv(px)
        P=ry_inv(add(px,hz))
        d=sub(P,vector(g["o"][k]))
        ez,vz,pz=vector(g["e"][k]),vector(g["v"][k]),point(g["rho_m"])
        U,T=dot(d,ez),dot(d,vz)
        L=point(g["L"][k])
        K=(n2(d)+pz**2-L**2)/2
        amp=U**2+T**2
        disc=amp-K**2
        disc_out.append(ae(disc))
        if min(ae(disc)[0],ae(amp)[0])<=0:
            return dict(rigorous_regular=False,discs_m4=disc_out,uncertainty_of_float_constants=1e-12)
        Rt=iv.sqrt(disc)
        dB.append(ae(Rt/L))
        s=int(g["branch"][k])
        cos=ae((U*K+s*T*Rt)/amp)
        sin=ae((T*K-s*U*Rt)/amp)
        ss=V([max(-1,sin[0]),min(1,sin[1])])
        cc=V([max(-1,cos[0]),min(1,cos[1])])
        n=scale(1/L,sub(d,add(scale(cc,ez),scale(ss,vz))))
        F.append([dot(n,cross([V(0),V(-1),V(0)],P)),dot(n,cross(ry_inv([V(-1),V(0),V(0)]),pxr))])
    det=F[0][0]*F[1][1]-F[0][1]*F[1][0]
    xa=ae(det)
    ans=dict(det_A_interval_m2=xa,absB_intervals_m_rad=dB,discs_m4=disc_out,uncertainty_of_float_constants=1e-12,
             rigorous_regular=xa[0]*xa[1]>0.)
    if ans["rigorous_regular"]:
        frob=iv.sqrt(n2(F[0])+n2(F[1]))
        ans.update(sigma_minA_lower_m_rad=ae(abs(det)/frob)[0],lower_B_m_rad=min(x[0] for x in dB))
    return ans

def point_box_sdf(x,center,half):
    diff=abs(x-center)-half
    return np.linalg.norm(np.maximum(diff,0),axis=-1)+np.minimum(np.max(diff,axis=-1),0)

def cached_attachment(g,q,p,c,opposite_E_R=None):
    # Explicit envelope check on existing p/c coordinates. I boxes are
    # conditional on the old carrier frame; neither new mounts nor a selected
    # motor body are assigned a fictional outline.
    U,_,_=coordinates(q,g["side"])
    segments=[(f"杆{i+1}",c[i],p[i]) for i in range(2)]+[(f"曲柄{i+1}",g["o"][i],c[i]) for i in range(2)]
    results=[]
    for label,a,b in segments:
        samples=a+np.linspace(0.,1.,129)[:,None]*(b-a)
        local=samples@U
        err=np.linalg.norm(b-a)/256
        for i,v in enumerate(g["stock"]["carrier"]):
            assert v[:2]==["+","box"]
            xx,yy,z=v[2:5]
            dx,dy,dz=v[-3:]
            origin=np.array([xx,yy,z+dz/2])*.001
            dist=point_box_sdf(local,origin,np.array([dx,dy,dz])*.0005)
            results.append(dict(pair=f"{label}/I研究包络{i+1}",minimum_sample_mm=min(dist)*1000,
                                interval_lower_mm=(min(dist)-err)*1000,positive_proxy_hit=bool(min(dist)<-1e-7)))
    # This is a point-envelope for centered round components only. A usable
    # casing/tool further needs shaft direction, length and axial connector.
    envelopes=None
    if opposite_E_R is not None:
        E,R,other_E,other_R,other=opposite_E_R
        my=E+g["o"]@R.T
        their=other_E+other["o"]@other_R.T
        frame=np.array([g["P0"]@g["v0"],g["P0"]@g["w0"],g["P0"]@g["u0"]]).T
        mapped=[]
        for n in ("CPE","CPE_other"):
            for op,kind,*vals in other["stock"][n]:
                frame2=np.array([other["P0"]@other["v0"],other["P0"]@other["w0"],other["P0"]@other["u0"]]).T
                point=other_E+other_R@frame2@np.array(vals[:3])*.001
                h=other_R@frame2@np.asarray(vals[3:6])
                val0=cylinder_sdf(my,point,h,0.,vals[7]*.001,vals[6]*.001)
                mapped.append(val0)
        envelopes=dict(motor_centers_distance_to_opposite_motor_centers_mm=np.linalg.norm(my[:,None]-their[None,:],axis=-1)*1000.,
                       motor_axis_center_distance_to_opposite_CPE_stock_mm=np.min(mapped,axis=0)*1000.,
                       grade="仅轴心／棒料几何；机壳、接头、出线和工具净空仍待证")
    return dict(carrier_rod_proxy=results,axis_center_opposite= envelopes,
                minimum_I_clearance_lower_mm=min(r["interval_lower_mm"] for r in results),
                interference_proxy=any(x["positive_proxy_hit"] for x in results))

def analyze_cached():
    raw=rows(O/"B_260足侧驱动和承力完整回放.csv")
    data=[]
    reflected=[]
    for r in raw:
        d=lambda k:np.asarray(json.loads(r[k]),dtype=float)
        J=d("J")
        # Capacity τ1,τ2 in [-1,+1] in crank output axes. Directional
        # intersection is distinct from support projection.
        uv=np.array([[1.,0.],[0.,1.],[1.,1.],[1.,-1.],[0.,0.]])
        uv[-1]=d("Q_Nm")
        uv/=np.linalg.norm(uv,axis=1)[:,None]
        inv=np.linalg.solve(J.T,uv.T)
        radial=1./np.max(abs(inv),axis=0)
        support=np.sum(abs(uv@J.T),axis=1)
        data.append(dict(seed=r["seed"],direction=r["direction"],side=r["side"],frame=r["frame"],eval_id=r["call"],
             direction_order=["Pitch","Roll","复合+45°","复合−45°","归档净矩"],
             Q_radial_limit_per_1Nm=radial,Q_support_function_per_1Nm=support,
             actual_combined_min_motor_output_Nm=float(r["common_drive_hold_Nm"])))
        reflected.append(dict(seed=r["seed"],direction=r["direction"],side=r["side"],frame=r["frame"],eval_id=r["call"],
            shaft_equal_inertia_to_ankle=J.T@J,axis1_unit_inertia_coefficient=np.outer(J[0],J[0]),
            axis2_unit_inertia_coefficient=np.outer(J[1],J[1]),units="乘电机转子惯量与 N²；这里系数无量纲",
            rod_inertia="另加 m_i (dG_i/dq)^T(dG_i/dq)+(domega_i/dq)^T I_i(domega_i/dq)；各杆实际移动，不并入 CPE"))
    table("B_单位曲柄容量二维边界.csv",data)
    table("B_电机转子反射惯量系数.csv",reflected)

def main():
    assert not (O/"C_补充关口证据.json").exists()
    total=j(O/"三本调用总账与停点.json")
    for k,n in FN.items():
        for line in (O/n).read_text(encoding="utf8").splitlines():
            r=json.loads(line)
            COUNT[k,r["package"]]+=1
        assert dict((i,COUNT[k,i]) for i in "ABC")==total["actual"][k]
    old=j(O/"BC_完整回放执行指纹.json")
    assert all(sha(Path(f))==hash for f,hash in old["inputs"].items())
    F,ALT,lift,wheel,g,boxes,mass,hashes=archive_inputs(True,True)
    # Same sources, independent wrapper has its own identity.
    hashes[str(Path(__file__))]=sha(Path(__file__))
    save("C_补充读取源码指纹.json",hashes)
    prior=rows(O/"B_优先端点与淘汰见证.csv")
    full=rows(O/"B_260足侧驱动和承力完整回放.csv")
    paths=rows(O/"B_450mm_17点内部角连通.csv")
    f_by_key={(x["group"],x["label"],x["side"]):x for x in F}
    supplement=[]
    interval=[]
    for n in total["admitted_B"]:
        G=g[n,"L"]
        call,box=log("C","interval",dict(seed=n,side="L",rad_box=boxes["L"],precision_digits=44,mode="完整足式域常数扰动复核"),
                     strict_box,G,boxes["L"])
        interval.append(dict(seed=n,id=call,box_p_qR_rad=boxes["L"],**box))
        for side in "LR":
            gs=g[n,side]
            source=[r for r in full if r["seed"]==n and r["side"]==side and int(r["node"]) in (0,63,64)]
            source += [r for r in paths if r["seed"]==n and r["side"]==side]
            source += [r for r in prior if r["seed"]==n and r["side"]==side and r["frame"].endswith("wheel/0")]
            for r in source:
                v=[np.asarray(json.loads(r[k])) for k in ("q_rad","p_m","c_m")]
                z=f_by_key.get((r.get("direction"),r["frame"],side))
                peer=f_by_key.get((r.get("direction"),r["frame"],"R" if side=="L" else "L"))
                pair=(z["Ep"],z["R"],peer["Ep"],peer["R"],g[n,peer["side"]]) if z and peer else None
                id0=r.get("call") or r.get("evaluation")
                call,aux=log("C","explicit",dict(seed=n,side=side,frame=r["frame"],version=r["version"],
                            q_rad=v[0],mode="已回放点I包络与可用安装信息",reuses_geometry_call=id0),
                            cached_attachment,gs,*v,pair)
                supplement.append(dict(seed=n,side=side,frame=r["frame"],call=call,source=id0,**aux))
    table("C_I研究包络与安装反查.csv",supplement)
    save("C_常数区间复核.json",interval)
    analyze_cached()
    reco=total["recommendation"]
    if not all(r["rigorous_regular"] for r in interval if r["seed"]==reco):
        reco=None
    # The old carrier placements do not claim a final entity or assembled
    # retaining arrangement. Report its screening separately.
    if any(r["interference_proxy"] for r in supplement if r["seed"]==reco):
        reco=None
    save("C_补充关口证据.json",dict(recommendation=reco,
        sampled={n:sum(r["seed"]==n for r in supplement) for n in total["admitted_B"]},
        conditional_I_proxy_interference={n:sum(r["seed"]==n and r["interference_proxy"] for r in supplement) for n in total["admitted_B"]},
        I_clearance_lower_by_seed_mm={n:min(r["minimum_I_clearance_lower_mm"] for r in supplement if r["seed"]==n) for n in total["admitted_B"]},
        rotor_tables_have_no_new_pose_or_root=True))
    assert all(sha(Path(f))==v for f,v in hashes.items())
    use={kind:{stage:COUNT[kind,stage] for stage in "ABC"} for kind in FN}
    assert all(use[k][a]<=BUDGET[k][a] for k in use for a in "ABC")
    total.update(actual=use,recommendation=reco)
    save("三本调用总账与停点.json",total)
if __name__=="__main__":
    main()

