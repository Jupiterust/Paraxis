import json
from collections import Counter
from inputs import OUT,LEDGER,CAP,START,rows,save,digest
counts=Counter(x["gate"] for x in rows(LEDGER))
save("专项验收与总账.json",dict(new_contact_solves=0,cumulative_solver=START,global_solver_limit=24000,
     gate_counts={str(k):counts[k] for k in CAP},interval_limits={str(k):v for k,v in CAP.items()},
     summed_interval_evaluations=sum(counts.values()),total_interval_budget=sum(CAP.values()),
     depth_max_actual=max(x["depth"] for x in rows(LEDGER)),precision_modes=[53,128,256],
     gates={"1":"覆盖 [0,1/2]，闭环根与原装配分支通过","2":"严格闭环根与冻结目标在 1/2 不相等，端点连续性不通过","3":"未开启，E0格975与关口一独立反证"},
     certified_geometry_parameter_intervals=[[0.,0.5]],characterized_full_force_intervals=[],
     claims_hold_for="000_L 段 0，原姿态内插、原硬件、原端点和原始力函数系数",
     robot_promoted=0,stop="交三方联合审核",
     sources={x.name:digest(x) for x in OUT.glob("*.py")}))
