"""Correct displayed pressure using archived contact-cell areas, without new solves."""
from grid_core import *


def fix_one(row):
    q=row.get("result",{})
    cells=q.get("pressure_and_traction_certificate")
    if cells is None:return
    cap=row["limits"][0]
    pressure=[0.,0.]
    area=[0.,0.]
    for x in cells:
        leg=x["side"]
        x["pressure_kPa"]=x["force_N"][2]*100./x["normal_cap_N"]
        x["diagnostic_normal_cap_N"]=x["normal_cap_N"]*cap/100.
        pressure[leg]=max(pressure[leg],x["pressure_kPa"])
        if x["force_N"][2]>1e-7:
            area[leg]+=x["normal_cap_N"]/100000.*1e6
    q["peak_pressure_kPa"]=pressure
    q["active_pressure_area_mm2"]=area
    q["margins"]["pressure_kPa"]=cap-max(pressure)
    q["nearest_pressure_limit_kPa"]=cap-max(pressure)
    q["pressure_reporting_basis"]="original area, normalized from stored cell forces"


def main():
    names=[("代表点诊断逐案.jsonl",True),("联合姿态的单因素复配.json",False)]
    for name,as_lines in names:
        file=HERE/name
        old=file.with_name(file.stem+"_压力表头修正前"+file.suffix)
        if old.exists():
            continue
        initial=file.read_bytes()
        content=n.readl(file) if as_lines else n.read_json(file)
        for item in content:fix_one(item)
        old.write_bytes(initial)
        formatted=("".join(json.dumps(a,ensure_ascii=False,allow_nan=False)+"\n" for a in content) if as_lines
                   else json.dumps(content,ensure_ascii=False,allow_nan=False,indent=2)+"\n")
        file.write_text(formatted,encoding="utf-8")
    store("压力展示口径复核.json",dict(correction="The 80-kPa ceiling was enforced in the LP. Early displayed values applied the 0.8 scale twice. Rebuilt pressure and loaded area from certified force and original geometric cell area.",
          additional_solver_calls=0,old_records_preserved=True))


if __name__=="__main__":main()
