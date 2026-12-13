"""Read archived D-Z evidence without applying corrections or checking statics."""
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re
import struct

from archive_patch import write_json

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
OLD=ARCH/"D-Z关闭回交单次替代实案"
DIAG=ARCH/"D-Z回交硬限只读诊断"
INDEPENDENT=ROOT/"分析Agent1_D-Z关闭回交替代槽归档停点_独立审核意见_v1.0.md"
KEY="A/F1/+16mm/W0/51"
TMP="替代D-Z_求解原量.json.writing"
RECOVERED="替代D-Z_求解原量_恢复前缀.json"
CONSOLE="替代D-Z_原生控制台.txt"
SOURCE_URLS={
    "final_nonzero_counts":"https://github.com/ERGO-Code/HiGHS/blob/222cce7/src/lp_data/Highs.cpp#L4292-L4337",
    "ipx_nonvertex_return":"https://github.com/ERGO-Code/HiGHS/blob/222cce7/src/ipm/IpxWrapper.cpp#L304-L370",
    "simplex_fallback_branch":"https://github.com/ERGO-Code/HiGHS/blob/222cce7/src/lp_data/HighsSolve.cpp#L90-L138",
    "with_basis_postsolve":"https://github.com/ERGO-Code/HiGHS/blob/222cce7/src/lp_data/Highs.cpp#L1382-L1452",
    "ipx_starting_basis":"https://github.com/ERGO-Code/HiGHS/blob/222cce7/src/ipm/ipx/lp_solver.cc#L468-L497"}
PINNED={
    OLD/"交付指纹.json":"1CF74B491726A56DE7456D78E897AAD19CF41E7DA233BF6B0F70826EFAF1926B",
    OLD/TMP:"64E11E7A0F969D900DE59047C75FC5B62359FCC1BFDD7C7D7C92BFEAA278886E",
    OLD/RECOVERED:"17A671A0F0F97517B465759FA1E9A2F676DA345CF1AE65E7F1CBF3D78031F151",
    OLD/CONSOLE:"46A96186D2D6FA8327DA4D47C3B19000CAEB54C9C626B259E6133E912AAC1BBD",
    OLD/"worker.py":"46A76DE42FF74591B8A2BC30D627AAD34681FEF11CDD015829F0E58C751AFE1D",
    INDEPENDENT:"9A440C843028EB9583DB3CAC766F7740A130FAAC22913A6966690CDEF3DEB290",
    DIAG/"交付指纹.json":"5423213318B3F6BA9A3D462839A2B8EB504896890A33096BBFA124EDC0CC79E0"}


def load(p):
    return json.loads(p.read_bytes())


def fp(p):
    data=p.read_bytes()
    return dict(bytes=len(data),sha256=sha256(data).hexdigest().upper())


def track_sources():
    fingerprints={str(p):fp(p) for p in PINNED}
    for p,h in PINNED.items():
        assert fingerprints[str(p)]["sha256"]==h,p
    for d in (OLD,DIAG):
        manifest=load(d/"交付指纹.json")
        for name,value in (manifest.items() if d==OLD else [("原生HiGHS合成结果.json",manifest["原生HiGHS合成结果.json"])]):
            p=d/name
            assert fp(p)==value,p
            fingerprints[str(p)]=value
    local_runtime=load(DIAG/"原生HiGHS合成结果.json")["runtime"]
    run_binding=load(OLD/"替代D-Z_入口核验.json")["runtime"]
    assert local_runtime["scipy"]==run_binding["scipy"]=="1.16.3"
    assert local_runtime["highs"]==run_binding["highs"]=="1.8.0"
    for name in ("scipy_linprog_ipm_source","scipy_highs_wrapper","native_core"):
        p=Path(local_runtime[name]["path"])
        actual=fp(p)
        assert actual==run_binding[name]=={k:local_runtime[name][k] for k in actual}
        fingerprints[str(p)]=actual
    mapping=Path(local_runtime["scipy_linprog_ipm_source"]["path"]).read_text(encoding="utf8")
    assert "'nit': res.get('simplex_nit', 0) or res.get('ipm_nit', 0)" in mapping
    assert "'crossover_nit': res.get('crossover_nit')" in mapping
    return fingerprints


def log_evidence(console):
    log,python=console.split("Traceback (most recent call last):",1)
    entries=log.splitlines()
    def pick(pattern):
        return [dict(line=i+1,text=line.strip()) for i,line in enumerate(entries) if re.search(pattern,line,re.I)]
    evidence=dict(
        binary=pick(r"^Running HiGHS 1\.8\.0 \(git hash: 222cce7\)"),
        ipx_model=pick(r"^IPX model has "),
        basis_setup=pick(r"Constructing starting basis"),
        ipm_status=pick(r"^\s*Status interior point solve:\s+optimal\s*$"),
        crossover_not_run=pick(r"^\s*Status crossover:\s+not run\s*$"),
        ipx_chain=pick(r"^Ipx:\s+IPM\s+optimal\s*$"),
        final_status=pick(r"^Model status\s*:\s+Optimal\s*$"),
        final_ipm=pick(r"^IPM\s+iterations:\s+14\s*$"),
        final_objective=pick(r"^Objective value\s*:\s+-2\.3158125210e-02\s*$"),
        final_gap=pick(r"^Relative P-D gap\s*:"),
        final_run_time=pick(r"^HiGHS run time\s*:"),
        conflicts=pick(r"running crossover|^\s*crossover iterations\s*:|^\s*simplex\s+iterations\s*:|"
                       r"clean up with simplex|Solving the original LP from the solution after postsolve|"
                       r"using (?:dual |primal )?simplex|unwelcome ipx status|"
                       r"^\s*PDLP\s+iterations\s*:|^\s*QP ASM\s+iterations\s*:"))
    required=("binary","ipx_model","basis_setup","ipm_status","crossover_not_run",
              "ipx_chain","final_status","final_ipm","final_objective","final_gap","final_run_time")
    assert not evidence["conflicts"] and all(len(evidence[k])==1 for k in required)
    assert [evidence[k][0]["line"] for k in required]==sorted(evidence[k][0]["line"] for k in required)
    assert len(pick(r"^Running HiGHS"))==len(pick(r"^\s*Status crossover:"))==len(pick(r"^Model status\s*:"))==1
    assert "ObjSense" in python and "has no attribute 'tolist'" in python
    return evidence


def main():
    files=track_sources()
    old_card=load(OLD/RECOVERED)
    old_prefix=old_card["SciPy_return_prefix"]
    written=(OLD/TMP).read_text(encoding="utf8")
    edge=',\n  "native_options_and_counters": '
    pre,suffix=written.split(edge)
    assert re.fullmatch(r'\{\s*"options": \{\s*"presolve": true,\s*"sense":\s*',suffix)
    base=json.loads(pre+"\n}")
    assert base==old_prefix and len(base["x"])==4321
    bits=lambda x:struct.pack("<4321d",*x)
    assert bits(base["x"])==bits(old_prefix["x"]) and all(map(isfinite,base["x"]))
    assert old_card["partial_raw_fingerprint"]==fp(OLD/TMP)
    assert base["status"]==0 and base["success"] and base["iterations"]==14
    assert base["crossover_iterations"]==0
    for label,n in (("eqlin",6),("ineqlin",11552),("lower",4321),("upper",4321)):
        assert len(base[label]["residual"])==len(base[label]["marginals"])==n
    assert "front_end_crossover_field" not in base and "native_options_and_counters" not in base
    tape=[json.loads(row) for row in (OLD/"替代D-Z_调用流水.jsonl").read_bytes().splitlines()]
    r,done=tape
    assert (r["event"],done["event"])==("reserve","return") and done["status"]=="returned"
    assert r["id"]==done["id"]==base["call_id"] and r["physical_key"]==base["physical_key"]==KEY
    assert r["matrix_sha256"]==base["D_matrix_sha256"]
    assert r["run_crossover"]=="off" and r["method"]=="highs-ipm" and r["max_ipm_iterations"]==500
    c=load(OLD/"替代D-Z_外层监督回执.json")
    assert c["run"]==r["run"] and c["passed_deadline"] and c["worker_exit_code"]==1 and c["math_total"]==12527
    assert r["monotonic_ns"]<done["monotonic_ns"]<c["whole_tree_confirmation_ns"]
    assert c["whole_tree_confirmation_ns"]<=r["deadline_ns"] and c["job_after"]["active"]==0
    assert not old_card["original_constraints_certificate_started"]
    l=log_evidence((OLD/CONSOLE).read_text(encoding="utf8"))
    for name,v in files.items():
        assert fp(Path(name))==v,name
    result=dict(physical_key=KEY,call_id=r["id"],matrix_sha256=r["matrix_sha256"],immutable_files=files,
         original_vector_size=4321,recovered_vector_bitwise_match=True,solver_summary_from_console=l,
         log_build="HiGHS 1.8.0 / 222cce7",verified_source_links=SOURCE_URLS,
         archived_raw_fields=dict(native_ipm_nit=None,native_simplex_nit=None,native_crossover_nit=None,
                                  explicit_front_end_crossover_nit=None),
         legacy_card_values=dict(iterations=14,crossover_iterations=0,crossover_uses_missing_to_zero_default=True),
         provenance_assessment=dict(
             zero_crossover=dict(equivalent_run_evidence=True,original_counter_gate_completed=False,
                                 basis="native IPX status not run, on the same archived optimal return"),
             pure_ipm=dict(equivalent_run_evidence=True,original_counter_gate_completed=False,
                           observed_ipm_summary_count=14,
                           basis="complete exact-build final stats, IPX optimal, no positive simplex count or fallback/postsolve simplex branch"),
             reviewer_acceptance_pending=True),
         LP=0,arithmetic_correction=0,static_check=0,round_total=12527,remaining=11473,
         sealed=["C-P","D-P"],D_Z_independent_witness=False)
    write_json(HERE/"原档证据及计数字段裁定.json",result)
    print("Actual archive read-only: 4321 values intact; native fields null; two log-based equivalence findings")


if __name__=="__main__":
    main()