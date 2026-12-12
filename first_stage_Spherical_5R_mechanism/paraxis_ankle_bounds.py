"""Quantify finite plantar holding moments on the previously screened planted-foot paths."""

import json
from dataclasses import replace

import numpy as np

import paraxis_contact_model as m
import paraxis_contact_paths as p


def main():
    d=p.read_designs()
    pre=json.loads((m.r2.OUT/'小轮候选_双脚接地靠近路径.json').read_text('utf-8'))
    base=json.loads((m.r2.OUT/'连续支撑与辅助轮布局.json').read_text('utf-8'))
    refs={'N0372':pre['N0372'],'B2':base['B2']['planted']['central']}
    rows=[]
    for name,path in refs.items():
        states=np.array(path['data'])
        sample=np.unique(np.r_[np.arange(0,len(states),6),len(states)-1])
        for mass in (12,15,18,20):
            for heel in (0.,2.,5.,10.,15.,20.):
                design=replace(d[name],ankle_limit=heel,foot_half=.130 if name=='B2' else .09)
                load=[]; peak_duration_n=0; final=None; step=12/max(1,len(sample)-1)
                without_equil=0; beyond_angle=0; envelope=0
                for i in sample:
                    state=states[i]
                    q=m.orientations(np.deg2rad(state[5:9].reshape(2,2)))
                    e=m.contact_model(design,q,np.deg2rad(state[1]),0.,mass)
                    if e is None or not e['success']:
                        without_equil+=1
                    elif not e['angle_ok']:
                        beyond_angle+=1
                    elif e['clearance']<0:
                        envelope+=1
                    if e is None or not e['success'] or not e['angle_ok'] or e['clearance']<0:
                        continue
                    peak=float(abs(e['torque']).max())
                    load.append(peak)
                    peak_duration_n+=peak>m.RATED
                    if i==sample[-1]:
                        final=peak
                rows.append(dict(候选=name,整机kg=mass,脚掌各轴力矩上限_Nm=heel,样本=len(sample),
                                 力平衡且角度有效帧=len(load),首轮触地力矩_Nm=final,
                                 有解帧最高关节力矩_Nm=max(load,default=None),
                                 力平衡失败=without_equil,角窗失败=beyond_angle,包络失败=envelope,
                                 按12秒时标采样的超持续时间_s=peak_duration_n*step))
    m.r2.csv_rows(m.OUT/'第三轮_有限脚掌承载对照.csv',rows)


if __name__=='__main__':
    main()
