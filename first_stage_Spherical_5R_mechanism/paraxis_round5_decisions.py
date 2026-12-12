"""One-at-a-time measured contrasts for redesign, preserving prior candidates."""

from dataclasses import replace
import json

import numpy as np

import paraxis_round5_loads as m


def main():
    _,a,b=m.poses()
    records=[]
    for label,x in (('24Nm',a),('22Nm',b)):
        for mass in (12.,15.,18.,20.):
            for offset in (-.055,0.,.055):
                c=replace(m.SC,mass=mass,balance_y=offset)
                st=m.support.static_state(m.lateral.geometry(x,c),c)
                r=m.support.support(st,c,level='B',normal=(0.,None),mu=.50,want=None)
                # At fixed posture, paired support may or may not be enough
                # to meet the continuous cap, even with ideal ankle moments.
                live=m.support.support(st,c,level='C',mu=.50,want=(0,0,-1))
                row=dict(pose=label,mass_kg=mass,body_y_offset_mm=1000*offset,
                         COM_Y_mm=1000*st['cg'][1],single_support_allowed=r is not None,
                         single_support_peak_Nm=None if r is None else max(abs(r['torque'])),
                         dual_at_11p16_possible=live is not None,
                         lower_bound_other_support_normal_N=None if live is None else live['loads'][0,0,2])
                records.append(row)
    m.write_csv('固定姿态_质量质心与分担敏感性.csv',records)
    print([r for r in records if r['mass_kg']==15.],flush=True)


if __name__=='__main__':
    main()
