"""读取冻结交付，在标准输出写出只修订八行上界的完整 CSV。Python 3。"""
import csv
import json
import sys
from decimal import Decimal, ROUND_CEILING, getcontext
from pathlib import Path

getcontext().prec = 70
root = Path(__file__).resolve().parent.parent
def load(name):
    return json.loads((root / name).read_text(encoding="utf-8-sig"), parse_float=Decimal)

model = load("A_Q1仿射映射与误差.json")
# 原路线的物理角速度按其自身原进度归一化。原方向的 z 输入为 1 mm/λ。
pitch = model["old_tangent"]["old_physical_24"][15] * model["normalized_baseline"][1]
epsilon = Decimal("0.0000001")
pitch_bounds = [pitch - epsilon, pitch + epsilon]
features = {item["row"]: item for item in load("C_重点件对与同源导数.json")}
expected = {0, 1, 2, 5, 66, 67, 71, 72}
seen = set()
with (root / "C_四项对照新旧逐窗.csv").open(encoding="utf-8-sig", newline="") as source:
    reader = csv.DictReader(source)
    updated = []
    for row in reader:
        feature = features.get(row["row"])
        if (row["direction"] == "原路线延续" and feature and feature["side"] == "L"
                and feature["source_index"] in expected):
            key = feature["source_index"]
            if key in seen or feature["exact_zero"]:
                raise ValueError(row["row"])
            intervals = feature["source"]["derivative_per_pitch_rad_m"]
            derivative_bounds = [min(v[0] for v in intervals), max(v[1] for v in intervals)]
            upper = max(-1000 * dp * rate for dp in derivative_bounds for rate in pitch_bounds)
            upper = min(Decimal(row["consumption_upper"]), upper)
            published = upper.quantize(Decimal("0.00000001"), rounding=ROUND_CEILING)
            if not (Decimal(row["new_consumption_upper"]) < published < 0
                    and row["new_quarter_limit_mm"] == ""):
                raise ValueError(f"原表或符号发生变化: {key}")
            row["new_consumption_upper"] = str(published)
            seen.add(key)
        updated.append(row)
    if seen != expected:
        raise ValueError(f"原行键未齐备: {seen}")
    sys.stdout.reconfigure(encoding="utf-8", newline="")
    output = csv.DictWriter(sys.stdout, fieldnames=reader.fieldnames, lineterminator="\n")
    output.writeheader()
    output.writerows(updated)

