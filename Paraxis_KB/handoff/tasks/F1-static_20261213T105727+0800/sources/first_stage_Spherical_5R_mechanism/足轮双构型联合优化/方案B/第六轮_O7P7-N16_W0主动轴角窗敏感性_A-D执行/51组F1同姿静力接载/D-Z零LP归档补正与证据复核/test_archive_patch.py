"""Synthetic return data and installed enum only; no optimizer invocation."""
from hashlib import sha256
from pathlib import Path
import json

from scipy.optimize._highspy._core import ObjSense
from archive_patch import archive_return,write_json

HERE=Path(__file__).resolve().parent
DATA=HERE/"合成归档验收"
RAW={"status":0,"success":True,"x":[.125,.875],"crossover_iterations":0}
BASE={"ipm_nit":14,"crossover_nit":0,"simplex_nit":0}
FRONT={"crossover_nit":0}


def load(p):
    return json.loads(p.read_bytes())


def case(name,front,native,expected,raw=None):
    directory=DATA/name
    directory.mkdir()
    sample=RAW if raw is None else raw
    gate=archive_return(directory,sample,front,native,
                        {"sense":ObjSense.kMinimize,"fixture_only":True})
    assert gate["passed"]==expected and load(directory/"raw_and_counters.json")=={"raw_return":sample,"strict_gate":gate}
    sense=load(directory/"auxiliary_options.json")["options"]["sense"]
    assert sense=={"enum_type":"ObjSense","name":"kMinimize","value":1}
    return gate


def main():
    DATA.mkdir()
    results={
        "normal":case("normal",FRONT,BASE,True),
        "limit_500":case("limit_500",FRONT,dict(BASE,ipm_nit=500),True),
        "limit_501":case("limit_501",FRONT,dict(BASE,ipm_nit=501),False),
        "native_crossover_nonzero":case("native_crossover_nonzero",FRONT,dict(BASE,crossover_nit=1),False),
        "native_simplex_nonzero":case("native_simplex_nonzero",FRONT,dict(BASE,simplex_nit=1),False),
        "frontend_crossover_nonzero":case("frontend_crossover_nonzero",dict(crossover_nit=1),BASE,False),
        "missing_frontend_legacy_card_zero":case("missing_frontend_legacy_card_zero",{},BASE,False),
        "frontend_null":case("frontend_null",{"crossover_nit":None},BASE,False),
        "invalid_bool":case("invalid_bool",{"crossover_nit":False},BASE,False),
        "nonoptimal":case("nonoptimal",FRONT,BASE,False,dict(RAW,success=False,status=1)),
        "no_vector":case("no_vector",FRONT,BASE,False,dict(RAW,x=None))}
    for key in BASE:
        missing={k:v for k,v in BASE.items() if k!=key}
        name=f"missing_{key}"
        results[name]=case(name,FRONT,missing,False)
        assert results[name]["raw_native_counters"][key] is None
    assert results["missing_frontend_legacy_card_zero"]["front_end_crossover_counter"] is None

    stage=DATA/"broken_auxiliary"
    stage.mkdir()
    try:
        archive_return(stage,RAW,FRONT,BASE,{"sense":ObjSense.kMinimize,"bad":object()})
    except TypeError as error:
        assert str(error)=="unsupported auxiliary type object"
    else:
        raise AssertionError("unexpected auxiliary encoding success")
    preserved=stage/"raw_and_counters.json"
    assert load(preserved)["raw_return"]==RAW and load(preserved)["strict_gate"]["passed"]
    assert not (stage/"auxiliary_options.json").exists() and not (stage/"auxiliary_options.json.writing").exists()
    write_json(DATA/"ObjSense双向测试.json",dict(minimize=ObjSense.kMinimize,maximize=ObjSense.kMaximize),
               auxiliary=True)
    both=load(DATA/"ObjSense双向测试.json")
    assert both["minimize"]["value"]==1 and both["maximize"]["value"]==-1
    assert [both[key]["name"] for key in ("minimize","maximize")]==["kMinimize","kMaximize"]
    write_json(HERE/"序列化及关口合成结果.json",dict(cases=results,num_gate_cases=len(results),
         enum_roundtrip=both,unsupported_metadata_preserved_essential_return=True,
         independent_raw_sha256=sha256(preserved.read_bytes()).hexdigest().upper(),
         optimizer_calls=0,actual_input_vectors_read=0,patch_deployed_to_original_entry=False))
    print("Synthetic gate cases",len(results),"optimizer calls 0; ObjSense and auxiliary-failure isolation passed")


if __name__=="__main__":
    main()