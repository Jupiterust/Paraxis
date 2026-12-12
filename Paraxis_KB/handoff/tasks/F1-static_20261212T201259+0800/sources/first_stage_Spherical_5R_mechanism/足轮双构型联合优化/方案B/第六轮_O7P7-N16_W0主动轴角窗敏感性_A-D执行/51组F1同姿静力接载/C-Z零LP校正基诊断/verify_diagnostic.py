"""Independent exact-dyadic check of rank, nominal signs and nonbasis bookkeeping."""
import csv
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
matrix = here.parent / "C-Z_LP矩阵与格序.npz"
with np.load(matrix, allow_pickle=False) as pack:
    eq, rhs, lower, upper = (pack[k] for k in ("eq","b","lower","upper"))
assessment = json.loads((here / "校正基只读诊断.json").read_bytes())
columns = assessment["basis_diagnostic_only"]["columns"]
raw = json.loads((here.parent / "C-Z法向化简单次替代LP" / "C-Z替代_原格序未校正向量.json").read_bytes())
x = raw["full_4321"]
m = [[Q(float(eq[i,j])) for j in columns] for i in (2,3,4)]
det = sum(m[0][j] * (m[1][(j+1)%3]*m[2][(j+2)%3] - m[1][(j+2)%3]*m[2][(j+1)%3]) for j in range(3))
assert det != 0
nonzero = [(k, Q(z)) for k,z in enumerate(x) if z!=0.]
residual = [Q(float(b)) - sum(Q(float(row[k]))*value for k,value in nonzero) for row,b in zip(eq,rhs)]
assert all(residual[k]==0 for k in (0,1,5))
assert all(lower[k]<=v<=upper[k] for k,v in enumerate(x))
assert all(all(Q(float(eq[k,j]))==0 for j in columns) for k in (0,1,5))
with (here / "原格序工作边界逐列账.csv").open(encoding="utf-8-sig", newline="") as stream:
    rows = list(csv.DictReader(stream))
assert [int(row["column"]) for row in rows]==list(range(4321))
assert [int(r["column"]) for r in rows if float(r["hypothetical_movement_bound"])>0]==columns
assert sum(r["classification"]=="strict archived zero" for r in rows)==2232
assert all(r["within_original_tolerance"]=="True" for r in rows)
assert all(float(r["conservative_low_margin"])>0. and float(r["conservative_high_margin"])>0.
           for r in rows if int(r["column"]) in columns)
data = dict(exact_binary_determinant=str(det), determinant_as_float=float(det), structural_rows_exact_zero=True,
            nominal_original_vector_violations=0, column_rows=len(rows),
            exact_archived_binary_equilibrium_residual=list(map(str,residual)),
            nominal_signed_correction_calculated=False, actual_correction=0, research_LP=0)
with (here / "独立算术复核.json").open("x",encoding="utf-8",newline="\n") as f:
    json.dump(data,f,ensure_ascii=False,indent=2)
    f.write("\n")
print("Exact stored-matrix determinant:",float(det), "structural rows:",[str(residual[k]) for k in (0,1,5)])
