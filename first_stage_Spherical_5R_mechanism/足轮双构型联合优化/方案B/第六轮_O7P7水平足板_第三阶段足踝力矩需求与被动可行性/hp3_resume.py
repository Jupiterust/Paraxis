"""Use the registered v1.0 model and preserve completed numerical calls on resume."""
import csv
import json
import numpy as np
import hp3 as h

def normalize(value):
    if isinstance(value,np.ndarray):
        return value.tolist()
    if isinstance(value,np.generic):
        return value.item()
    if isinstance(value,list):
        return [normalize(x) for x in value]
    if isinstance(value,dict):
        return {k:normalize(x) for k,x in value.items()}
    return value

def tab(name,data):
    if not data:
        return
    with (h.OUT/name).open("w",encoding="utf-8-sig",newline="") as file:
        writer=csv.DictWriter(file,fieldnames=list(data[0]))
        writer.writeheader()
        for element in data:
            normalized=normalize(element)
            writer.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v
                             for k,v in normalized.items()})

registered_function=h.registration

def registered_runtime(src):
    original=registered_function(src)
    core=h.OUT/"hp3.py"
    archive=h.OUT/"hp3_首轮源快照.py"
    pins=dict(original["source_hashes"])
    before=archive.read_text(encoding="utf-8-sig")
    after=core.read_text(encoding="utf-8-sig")
    from_row='raw=-s["st"]["axes"][j,:2]@np.cross(arm,[0.,0.,15*hp.G])'
    to_row='raw=-np.einsum("ij,ij->i",s["st"]["axes"][j,:2],np.cross(arm,[0.,0.,15*hp.G]))'
    assert before.count(from_row)==1 and before.replace(from_row,to_row)==after
    assert h.sha(archive)==pins[str(core)]
    pins[str(core)]=h.sha(core)
    return dict(original,source_hashes=pins)

if __name__=="__main__":
    amendment=h.OUT/"跨轴点积修复与续跑留痕.json"
    if not amendment.exists():
        assert len(h.journal())==240 and len(list((h.OUT/"B_边界接触力见证").glob("*.npz")))==10
        h.save(amendment.name,dict(time=h.clock(),prior_calls=240,archive=h.sha(h.OUT/"hp3_首轮源快照.py"),
            current=h.sha(h.OUT/"hp3.py"),wrapper=h.sha(h.OUT/"hp3_resume.py"),
            fix="point-by-point corresponding axis projection for analytic single-support moment certificate",
            calculation_scope="C algebra before first solver call; stage B completed and untouched"))
    h.tab=tab
    h.registration=registered_runtime
    with h.n.free_roll_model():
        h.main()

