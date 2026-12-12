"""Recover the archived two-sided static ankle reference without evaluating poses."""
from contextlib import contextmanager
import csv
import io
import json
import os
import pickle
from uuid import uuid4

import numpy as np
from scipy.spatial.transform import Rotation

from inventory import HERE, OLD, read, records, sha, event

HISTORY = "B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
POSE_SHA = "D8548BB769E0F252657091E9F7A032EACDF96017D3CDA105704491446D79B7C7"
POINTS_SHA = "1D82E516CFEC2F96245E8BF785F133CCE6BF53F4EDE84BA4A2E5FBA417E95F25"

class ArchivedDesignFields:
    pass


class ArrayOnly(pickle.Unpickler):
    def find_class(self, module, name):
        approved = {
            ("paraxis_contact_model", "Design"): ArchivedDesignFields,
            ("numpy", "ndarray"): np.ndarray,
            ("numpy", "dtype"): np.dtype,
            ("numpy.core.multiarray", "_reconstruct"): np._core.multiarray._reconstruct,
            ("numpy._core.multiarray", "_reconstruct"): np._core.multiarray._reconstruct,
            ("numpy.core.multiarray", "scalar"): np._core.multiarray.scalar,
            ("numpy._core.multiarray", "scalar"): np._core.multiarray.scalar,
            ("numpy.core.numeric", "_frombuffer"): np._core.numeric._frombuffer,
            ("numpy._core.numeric", "_frombuffer"): np._core.numeric._frombuffer,
        }
        key = (module, name)
        if key not in approved:
            raise ValueError(f"unexpected archived pickle type {key}")
        return approved[key]


def normal(v):
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if not np.all(norm > 1e-12):
        raise ValueError("degenerate archived basis")
    return v / norm


def basis(C, E, n):
    x = normal(E - C)
    y = -n
    return np.stack((x, y, np.cross(x, y)), axis=-1)


def canon_bytes(m):
    x = np.asarray(np.round(m,12), dtype="<f8")
    x[x == 0.] = 0.
    return x.tobytes(order="C")


def main():
    token = uuid4().hex
    assert os.environ["P"] == "B"
    event("reserve",kind="read_recovery",key="two-sided frozen REST source",id=token)
    status = "success"
    try:
        manifest=read(OLD/"交付指纹.json",HISTORY)
        index=read(OLD/"A_允许依赖预期索引.json",manifest["A_允许依赖预期索引.json"]["sha256"])
        root=OLD.parent
        src=root/"第五轮_实体与载荷联合"/"数值研究"
        a_src=src/"第五轮_CAD数学姿态交换.json"
        b_src=src/"第五轮_CAD铰心坐标.csv"
        pose=read(a_src,POSE_SHA)
        if pose["legs_order"] != ["L","R"]:
            raise ValueError("historical reference leg order")
        hit,=[r for r in pose["poses"] if r["label"]=="800_parallel"]
        if hit["body_center_mm"] != [38.,0.,800.] or not np.array_equal(hit["body_rotation"],np.eye(3)):
            raise ValueError("historical reference body pose identity")
        points=np.asarray(hit["points_C_D_P_E_W_A_mm"])*.001
        rest=basis(points[:,0],points[:,3],np.asarray(hit["leg_plane_normal"]))
        csv_rows=list(csv.DictReader(io.StringIO(read(b_src,POINTS_SHA).decode("utf-8-sig"))))
        by={(r["leg"],r["point"]):[float(r[f"{a}_mm"]) for a in "XYZ"]
            for r in csv_rows if r["pose"]=="800_parallel"}
        csv_pts=np.asarray([[by[leg,k] for k in "OCDE"] for leg in "LR"])*1e-3
        O,C,D,E=np.moveaxis(csv_pts,1,0)
        n2=normal(np.cross(C-O,D-O))
        n2*=np.where(n2[:,1] > 0.,-1.,1.)[:,None]
        independent=basis(C,E,n2)
        expected=sha(canon_bytes(independent))
        if sha(canon_bytes(rest)) != expected:
            raise ValueError("independent REST canonical SHA-256 disagreement")
        witnesses={}
        for k in ("F0","F1"):
            tag=f"B_{k}_同姿几何缓存.pkl"
            ar=ArrayOnly(io.BytesIO(read(OLD/tag,manifest[tag]["sha256"]))).load()["st"]
            g=ar["st"]["gg"]
            xyz=g["points"][0]
            frame=basis(xyz[:,0],xyz[:,3],g["norm"][0])
            j=f"B_{k}_主几何.json"
            output=read(OLD/j,manifest[j]["sha256"])
            sole=np.asarray(output["original_info"]["sole_R"])
            ankle=Rotation.from_euler("XYZ",output["original_info"]["st_ankle_deg"],degrees=True).as_matrix()
            independent_pose=ankle.transpose(0,2,1) @ sole.transpose(0,2,1) @ frame
            error=float(np.max(abs(independent_pose-rest)))
            if sha(canon_bytes(independent_pose)) != expected or error > 3e-13:
                raise ValueError(f"archived pose {k} cannot recover the same REST ({error})")
            witnesses[k]=dict(max_entry_difference=error,canonical_sha256=sha(canon_bytes(independent_pose)))
        deps={}
        for x in index.values():
            p=type(HERE)(x["path"])
            if p.name in ("paraxis_stage_b_ankle.py","paraxis_round5_loads.py","paraxis_staged_paths.py",
                          "paraxis_wheel_compliance.py","P0_姿态与敏感性.json","P0_单足最小电机与提前支持.json",
                          "脚掌需求数值结果.json","脚掌模型_偏置与被动件复核.json"):
                deps[p.name]=[p,read(p,x["sha256"])]
        source=deps["paraxis_stage_b_ankle.py"][1].decode("utf8")
        assert "SPRING=old.paths.config(397)[0]" in source and "STANCE=old.poses()[0]" in source
        stance=deps["paraxis_round5_loads.py"][1].decode("utf8")
        assert "return np.array([.038,0.,0.,0.,0.,0.,0.]),reference,optimum" in stance
        sensitivity=deps["P0_姿态与敏感性.json"][1][0]["pose"]
        single=deps["P0_单足最小电机与提前支持.json"][1]["singles"][0]["result"]["x"]
        coeff=deps["脚掌模型_偏置与被动件复核.json"][1]["spring_397"]["coefficients"]
        assert len(sensitivity)==len(single)==7 and len(coeff)==2
        profile=deps["脚掌需求数值结果.json"][1]["N0372"]["profile"]
        certify=dict(frame="math_world_x_forward_y_lateral_z_up", order=["L","R"],
             columns=["normalize(E-C)","-signed_leg_plane_normal","cross(column0,column1)"],
             source_key="N0372/800_parallel", pose_source=str(a_src), independent_joint_csv=str(b_src),
             rest=rest.tolist(), exact_payload_bytes=rest.size*8,
             exact_payload_sha256=sha(np.asarray(rest,dtype="<f8").tobytes(order="C")),
             canonical_decimals=12, independently_expected_canonical_sha256=expected,
             independent_max_entry_difference=float(np.max(abs(rest-independent))),
             archived_pose_checks=witnesses, spring_397_coefficients=coeff, spring_bias_div_stiffness=coeff[1]/coeff[0],
             spring_first_profile_present=bool(profile), legacy_pose_files=[str(deps[n][0]) for n in
                 ("P0_姿态与敏感性.json","P0_单足最小电机与提前支持.json")], seed=[.038,0,0,0,0,0,0],
             source_fingerprints=records, physical_calls=0)
        path=HERE/"REST双侧冻结基准.json"
        path.write_text(json.dumps(certify,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
        print(json.dumps({k:v for k,v in certify.items() if k not in ("source_fingerprints",)},ensure_ascii=True))
    except BaseException as e:
        status=f"{type(e).__name__}: {e}"
        raise
    finally:
        event("return",id=token,kind="read_recovery",status=status)
if __name__=="__main__":
    main()
