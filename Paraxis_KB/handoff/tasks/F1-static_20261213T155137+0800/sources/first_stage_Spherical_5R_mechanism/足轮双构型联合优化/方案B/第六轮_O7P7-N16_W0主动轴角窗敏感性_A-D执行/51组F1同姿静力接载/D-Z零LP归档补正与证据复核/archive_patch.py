"""Proposed archival helpers validated without executing any LP."""
from numbers import Integral
from pathlib import Path
import json
import os

NATIVE_FIELDS=("ipm_nit","simplex_nit","crossover_nit")


def encode_aux(value):
    # pybind enums are not regular Python Enum instances and have no tolist().
    from scipy.optimize._highspy._core import ObjSense
    if type(value) is ObjSense:
        return {"enum_type":"ObjSense","name":value.name,"value":int(value.value)}
    raise TypeError(f"unsupported auxiliary type {type(value).__name__}")


def write_json(path,payload,*,auxiliary=False):
    path=Path(path)
    temporary=path.with_suffix(path.suffix+".writing")
    if path.exists() or temporary.exists():
        raise FileExistsError(path)
    # Serialize before opening a file. Failure to encode metadata cannot strand
    # an incomplete JSON prefix or affect an earlier essential return.
    data=json.dumps(payload,ensure_ascii=False,indent=2,allow_nan=False,
                    default=encode_aux if auxiliary else None)+"\n"
    with temporary.open("x",encoding="utf8",newline="\n") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(path)


def read_counter(val):
    if isinstance(val,Integral) and not isinstance(val,bool):
        return int(val)
    return None


def assess_counts(raw_card,front_end,native):
    """Strict live gate. No input or output field is defaulted to numeric zero."""
    exact_front=read_counter(front_end.get("crossover_nit"))
    exact_native={key:read_counter(native.get(key)) for key in NATIVE_FIELDS}
    failures=[]
    if exact_front is None:
        failures.append("front_end.crossover_nit:missing_or_invalid")
    elif exact_front!=0:
        failures.append("front_end.crossover_nit:nonzero")
    for key,value in exact_native.items():
        if value is None:
            failures.append(f"native.{key}:missing_or_invalid")
        elif key=="ipm_nit" and not 0<=value<=500:
            failures.append(f"native.{key}:out_of_window")
        elif key!="ipm_nit" and value!=0:
            failures.append(f"native.{key}:nonzero")
    if raw_card.get("success") is not True or raw_card.get("status")!=0 or raw_card.get("x") is None:
        failures.append("original_return:nonoptimal_or_no_vector")
    return dict(front_end_crossover_counter=exact_front,raw_native_counters=exact_native,
                passed=not failures,failures=failures)


def archive_return(folder,raw_card,front_end,native,options):
    folder=Path(folder)
    gate=assess_counts(raw_card,front_end,native)
    # Essential raw data and counters are persisted before auxiliary options.
    write_json(folder/"raw_and_counters.json",dict(raw_return=raw_card,strict_gate=gate))
    write_json(folder/"auxiliary_options.json",dict(options=options),auxiliary=True)
    return gate