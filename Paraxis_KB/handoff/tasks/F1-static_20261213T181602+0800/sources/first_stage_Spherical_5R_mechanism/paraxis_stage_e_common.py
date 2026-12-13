"""Shared Phase E inputs and isolated result writers."""

import csv
import json

from paraxis_stage_d_common import CAP, DESIGN
from paraxis_stage_c_review import STAGE_B, OUT as STAGE_C, read_json, read_table, signature
from paraxis_stage_d_common import OUT as STAGE_D


OUT = STAGE_B.parent / '第五轮_阶段E整机工作空间'


def write_table(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_json(name, data):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False,
                                      default=lambda v: v.tolist()), 'utf-8')
