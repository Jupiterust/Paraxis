"""Phase D files and shared read-only reconstruction of the N0372 path."""

import csv
import json

import numpy as np

import paraxis_round4_joint as joint
import paraxis_stage_b_regression as replay
import paraxis_stage_c_review as phase_c


OUT = phase_c.STAGE_B.parent / '第五轮_阶段D工程边界'
DESIGN = replay.geom.BASE
CAP = 11.16
MU = .45
EDGE = .005
C2 = 'C2_quintic_width_1.25'


def table(name, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def dump(name, record):
    (OUT / name).write_text(json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False,
                                       default=lambda x: x.tolist()), 'utf-8')


def baseline():
    OUT.mkdir(parents=True, exist_ok=True)
    raw = phase_c.read_table(phase_c.STAGE_B / f'B4_394_{C2}_有限宽平面逐帧.csv')
    originals, sole, cx = joint.records()
    records = replay.line_394(originals, sole, cx, C2)
    assert len(records) == len(raw) == 1090
    for num, (record, data) in enumerate(zip(records, raw)):
        assert int(data['step']) == num
        assert abs(record['h'] - float(data['height_mm'])/1000) < 1e-10
    return raw, records, sole, cx


def chain_angles(st):
    hip = st['hip']
    c, d, p, e, *_ = np.moveaxis(st['xyz'], 1, 0)
    out = []
    for a, b, z in ((hip, d, p), (hip, c, p), (c, p, d), (e, p, d)):
        u, v = a-b, z-b
        out.append(np.rad2deg(np.arctan2(np.linalg.norm(np.cross(u, v), axis=-1),
                                       np.sum(u*v, axis=-1))))
    return np.stack(out, axis=-1)
