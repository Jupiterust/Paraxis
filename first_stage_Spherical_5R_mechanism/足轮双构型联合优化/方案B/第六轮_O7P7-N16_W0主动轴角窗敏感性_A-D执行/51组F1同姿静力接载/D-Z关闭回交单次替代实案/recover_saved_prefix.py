"""Preserve the complete saved SciPy response prefix. Do not run a certificate or LP."""
import math
import re
from worker import HERE,KEY,OLD_MATRIX_SHA,WORK_LOG,fp,rows,save,obj

PARTIAL="替代D-Z_求解原量.json.writing"
OUTPUT="替代D-Z_求解原量_恢复前缀.json"


def main():
    tmp=HERE/PARTIAL
    before=fp(tmp)
    segment=tmp.read_text(encoding="utf8")
    marker=',\n  "native_options_and_counters": '
    assert segment.count(marker)==1
    saved,partial_metadata=segment.split(marker)
    assert re.fullmatch(r'\{\s*"options": \{\s*"presolve": true,\s*"sense":\s*',partial_metadata)
    original=__import__("json").loads(saved+"\n}")
    starts=[r for r in rows(WORK_LOG) if r["event"]=="reserve"]
    returned=[r for r in rows(WORK_LOG) if r["event"]=="return"]
    assert len(starts)==len(returned)==1 and starts[0]["id"]==returned[0]["id"]==original["call_id"]
    assert not any(r["event"] in ("raw_return","verdict") for r in rows(WORK_LOG))
    assert original["physical_key"]==KEY and original["D_matrix_sha256"]==OLD_MATRIX_SHA
    assert original["success"] and original["status"]==0 and original["iterations"]==14 and original["crossover_iterations"]==0
    assert len(original["x"])==4321 and all(map(math.isfinite,original["x"]))
    for key,n in (("eqlin",6),("ineqlin",11552),("lower",4321),("upper",4321)):
        assert len(original[key]["residual"])==len(original[key]["marginals"])==n
    logpath=HERE/"替代D-Z_原生控制台.txt"
    log=logpath.read_text(encoding="utf8")
    assert re.search(r"Status crossover:\s+not run",log) and re.search(r"IPM\s+iterations:\s+14",log)
    assert "Running crossover" not in log
    assert "ObjSense" in log and "has no attribute 'tolist'" in log
    c=obj(HERE/"替代D-Z_外层监督回执.json")
    assert c["passed_deadline"] and c["tree_confirmed"] and c["worker_exit_code"]==1
    assert fp(tmp)==before
    digest=save(OUTPUT,dict(SciPy_return_prefix=original,partial_raw_file=PARTIAL,partial_raw_fingerprint=before,
        recovered_vector_count=len(original["x"]),native_console_fingerprint=fp(logpath),
        native_console_crossover_not_run=True,native_console_ipm_iterations=14,
        native_counter_dictionary_persisted=False,dedicated_zero_crossover_gate_was_reached=False,
        original_constraints_certificate_started=False,arithmetic_corrections=0,additional_LP=0,
        recovery_scope="recover complete saved solver response prefix without fabricating native metadata"))
    print("Recovered",len(original["x"]),"raw variables; original temporary preserved, certificate sealed",digest)


if __name__=="__main__":
    main()