"""The reviewed entry ties the reduction compiler and certificate to no-solve modes."""
import ctypes
from ctypes import wintypes
from pathlib import Path
import os,subprocess,sys
from time import sleep

import numpy as np
from scipy import sparse

from meter_lp import ARCH,HERE,OLD,AUTH,authorize,hashbytes,locked,log,read,ready,reserve,rows,sha,write
import static_lp_candidate as candidate
from normal_cz import finite_problem, embedded_contact, INDEPENDENT, TAUTOLOGICAL

PRIOR="3379EA306EDB77ABF1065B4ED908B56E3053519DEF706EA14E081FAC244E2434"
REVIEW="B141E7FFDBDFCD67D2F30E8BCC2CC0052A632DE4AC992F8AAF31C980BB881D9F"
MATRIX="E2A722EB7F6584DAC5E85E5AFB9C5FFAAD46F32FF16AB92F57B5199F4032E2E7"
SOURCE_RETURN="58E738B605436D387E32DF8ED97ED0B7205DE676565302816AB55388859605C3"
FILES=("supervise_reduction.py","reduction_entry.py","meter_lp.py","normal_cz.py",
       "mechanics.py","static_lp_candidate.py","synthetic_checks.py")


def versions():
    return {n:sha(HERE/n) for n in FILES}


def raises(fn,match):
    try:
        fn()
    except (PermissionError,ValueError) as exc:
        if match not in str(exc):raise
        return str(exc)
    raise AssertionError("fail-closed check did not reject")


def empty(mode):
    if mode=="timeout":
        with reserve("empty_only","normal reduction timeout dummy"):
            p=subprocess.Popen([sys.executable,"-B","-c","import time; time.sleep(90)"],creationflags=0x08000000)
            log("CZ_normal_dummy_descendant",child_pid=p.pid,versions=versions())
            sleep(90)
        return
    denials=[]
    with reserve("empty_only","normal reduction gate dummy") as ident:
        assert rows()[-1]["id"]==ident
        for slot in ("C-Z","D-Z","C-P","D-P","D-F1"):
            denials.append(raises(lambda key=slot:authorize(key),"approval closes"))
        for kind in ("LP","root","D_explicit"):
            def forbid(kind=kind):
                with reserve(kind,"must not reserve physical slot"):
                    raise AssertionError("unexpected physical reservation")
            denials.append(raises(forbid,"reserves no physical"))
    d=write("法向化简空数据验收.json",dict(versions=versions(),in_memory_data_only=True,denials=denials))
    log("CZ_normal_empty_pass",evidence=d,versions=versions())


def exited(pid):
    k=ctypes.WinDLL("kernel32",use_last_error=True)
    k.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD]
    k.OpenProcess.restype=wintypes.HANDLE
    k.WaitForSingleObject.argtypes=[wintypes.HANDLE,wintypes.DWORD]
    k.WaitForSingleObject.restype=wintypes.DWORD
    k.CloseHandle.argtypes=[wintypes.HANDLE]
    h=k.OpenProcess(0x00100000,False,pid)
    if not h:return ctypes.get_last_error()==87
    try:return k.WaitForSingleObject(h,0)==0
    finally:k.CloseHandle(h)


def archive_matrix():
    h=rows()
    normal,=[r for r in h if r["event"]=="CZ_normal_empty_pass" and r["versions"]==versions()]
    timed,=[r for r in h if r["event"]=="CZ_normal_dummy_descendant" and r["versions"]==versions()]
    exitrow,=[r for r in h if r["event"]=="exit" and r["run"]==timed["run"]]
    assert exitrow["termination"]["code"]==0 and all(exited(q) for q in (exitrow["pid"],timed["child_pid"]))
    with reserve("read_only","signed original matrix and active column audit"):
        expected={OLD/"51组C-Z法向变量化简_推导与空数据合成验收_JP原始授权登记.md":AUTH,
                  OLD/"分析Agent1_51组C-Z迭代停点与法向化简_独立审核意见_v1.0.md":REVIEW,
                  ARCH/"交付指纹.json":PRIOR,ARCH/"C-Z_求解原量.json":SOURCE_RETURN,
                  ARCH/"C-Z_LP矩阵与格序.npz":MATRIX,
                  ARCH/"51组静力停点与调用账.json":"F662145C9A523D15CA4B203EAA763E3EED634367BAA399FE579E20FC6471240A"}
        fingerprints={}
        for p,want in expected.items():
            b=p.read_bytes()
            assert hashbytes(b)==want
            fingerprints[str(p)]=dict(bytes=len(b),sha256=want)
        mf=read(ARCH/"交付指纹.json")
        for n,v in mf.items():
            b=(ARCH/n).read_bytes()
            assert v==dict(bytes=len(b),sha256=hashbytes(b)),n
        cp=ARCH/"C_同姿冻结力学矩阵.npz"
        with np.load(cp,allow_pickle=False) as c:
            m={n:c[n] for n in c.files}
        lp=candidate.setup(m,"Z")
        with np.load(ARCH/"C-Z_LP矩阵与格序.npz",allow_pickle=False) as a:
            Aub=sparse.csr_matrix((a["ub_values"],a["ub_columns"],a["ub_rows"]),shape=tuple(a["ub_shape"]))
            for l,n in (("c","c"),("Aeq","eq"),("b","b"),("bub","u")):
                assert np.array_equal(lp[l],a[n]),l
            reconstructed=lp["Aub"].tocsr()
            delta=reconstructed-Aub
            assert delta.nnz==0
            lows=np.array([-np.inf if lo is None else lo for lo,hi in lp["bounds"]])
            highs=np.array([np.inf if hi is None else hi for lo,hi in lp["bounds"]])
            assert np.array_equal(lows,a["lower"]) and np.array_equal(highs,a["upper"])
        z=finite_problem(lp)
        left=np.flatnonzero(lp["active"])
        allcols=(3*left[:,None]+np.arange(3)).ravel()
        H=lp["Aeq"][:,allcols]
        T=m["motor_map"][:,allcols]
        # Fixed arithmetic of a whole-wrench factorization, not a contact
        # vector or a new equilibrium/optimization call.
        uh,sv,vh=np.linalg.svd(H,full_matrices=False)
        assert len(sv)==6 and min(sv)>1e-6
        K=(T@vh.T/sv)@uh.T
        map_error=np.max(abs(T-K@H),axis=1)
        assert np.max(map_error)<1e-12
        # All original mixed equalities under removing horizontal entries:
        # Fz/Mx/My see only normal except Mx/My constant lever times net Fy/Fx.
        assert np.array_equal(lp["b"][TAUTOLOGICAL],np.zeros(3))
        assert np.isfinite(K).all()
        # Further verify the per-column cross-product structure and coplanarity
        # from the registered points rather than infer it only from a rank test.
        xyz=m["points"][left]-m["origin"]
        H_expected=np.zeros((6,len(left),3))
        H_expected[:3]=np.broadcast_to(np.eye(3)[:,None,:],(3,len(left),3))
        x,y,b=xyz.T
        H_expected[3, :, 1]=-b; H_expected[3, :, 2]=y
        H_expected[4, :, 0]=b; H_expected[4, :, 2]=-x
        H_expected[5, :, 0]=-y; H_expected[5, :, 1]=x
        assert np.array_equal(H,H_expected.reshape(6,-1))
        assert np.ptp(b)==0.
        # Any two admissible grid distributions in the original 147.15 N
        # force budget have a finite coordinate envelope. The norm below
        # specifically covers dropping tangential entries once.
        max_removed=float(np.sqrt(2)*.45*lp["b"][2])
        archival=dict(matrix_original_sha256=MATRIX,versions=versions(),fingerprints=fingerprints,
              original_manifest_verified=len(mf),empty_run=normal["run"],empty_watchdog_run=timed["run"],
              empty_watchdog_pids=[exitrow["pid"],timed["child_pid"]],matrix=z.diagnostics,
              columns=z.columns,retained_rows=z.retained_ub,eliminated_rows=z.eliminated_ub,
              unmodified_c=z.c,normal_equilibrium_rows=z.equality_rows,
              structurally_zero_equilibrium_rows=TAUTOLOGICAL,
              exact_zero_rhs=lp["b"][TAUTOLOGICAL],comparison_about_common_origin_z_m=b[0],
              wrench_factor=K,full_wrench_singular=sv,coefficient_residual_by_axis=map_error,
              max_tangent_l1_if_original_feasible_N=max_removed,
              projected_floating_torque_row_residual_upper_Nm=max_removed*map_error,
              no_F1_candidate_vector_created=True)
        d=write("原C-Z矩阵化简与系数核验.json",archival)
        log("CZ_normal_archive_pass",evidence=d,versions=versions())
        print("Archived dimensions",z.diagnostics,"max torque coeff factorization residual",float(max(map_error)))


def main():
    ready()
    mode,=sys.argv[1:]
    if mode in ("empty","timeout"):return empty(mode)
    if mode=="archive":return archive_matrix()
    if mode=="synthetic":
        from synthetic_checks import run
        return run(versions,raises)
    authorize(mode)

if __name__=="__main__":
    main()
