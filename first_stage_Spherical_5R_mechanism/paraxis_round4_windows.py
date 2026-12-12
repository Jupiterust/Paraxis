"""Resolve the motor-window sensitivity separately from the spherical theta window."""

from dataclasses import replace
import json

import numpy as np
from scipy.stats import qmc

import paraxis_round4_lateral as l
import paraxis_round4_preparation as p


def main():
    bas = l.Scenario()
    z = qmc.Sobol(7, scramble=True, seed=821).random_base2(12)
    cloud = np.vstack(([.04,0,0,0,0,0,0],np.zeros(7),qmc.scale(z,l.LIMITS[:,0],l.LIMITS[:,1])))
    original = json.loads((l.OUT/'P0_单足最小电机与提前支持.json').read_text('utf-8'))
    root = np.array(original['singles'][0]['result']['x'])
    cloud = np.vstack((root,cloud))
    cases = []
    for window in (20.,25.,30.,35.,40.):
        for sc in (bas,replace(bas,track=.20,foot_track=.20,width=.18)):
            sc = replace(sc,drive_window=window)
            (gap,x,method),g,good,loss = l.nudge(sc,cloud,6)
            if x is None:
                cases.append(dict(track_mm=sc.track*1000,drive_window_deg=window,solution=False))
                continue
            indices=np.flatnonzero(good)
            near=indices[np.argsort(loss[indices])[:3]]
            fallback=np.array(original['singles'][2]['result']['x'])
            best=p.minimum_motor(sc,[x,root,fallback,*cloud[near]],maxiter=100)
            cases.append(dict(track_mm=sc.track*1000,drive_window_deg=window,solution=True,mode=method,
                              pose=x.tolist(),geometric_signed_gap_mm=1000*gap,
                              sample_valid=int(good.sum()),refined=best))
            print(sc.track,window,1000*gap,best.get('motor_min_Nm'),flush=True)
    (l.OUT/'P0_数学电机角窗对照.json').write_text(json.dumps(cases,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
