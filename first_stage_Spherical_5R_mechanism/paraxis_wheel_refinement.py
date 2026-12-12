"""Re-synthesize 450 mm endpoints for the 165–250 mm DM-J6006 wheel family."""

import json
from dataclasses import replace

import numpy as np
from scipy.stats import qmc

import paraxis_contact_model as m
import paraxis_contact_paths as paths
import search_footwheel_b as b


def main():
    data=paths.read_designs()
    bounds=m.r2.BOUNDS.copy()
    bounds[5]=[82.5,125.]
    names=('N0524','N0372')
    noise=2*qmc.Sobol(12,scramble=True,seed=649).random_base2(14)-1
    spread=np.array([42,35,8,9,.07,35,.08,0,7,7,34,12])
    records=[]
    catalogue=[]
    for name in names:
        seeds=np.clip(data[name].row[:12]+noise*spread,bounds[:,0],bounds[:,1])
        seeds[:,7]=450.
        for label in ('165–250','200'):
            if label=='200':
                seeds[:,5]=100.
            candidate,counts=b.screen(seeds)
            records.append(dict(seed=name,diameter=label,samples=len(seeds),counts=counts.tolist()))
            if not len(candidate):
                continue
            shortlist=m.r2.candidate_seeds(candidate)
            rank=[]
            for row in shortlist:
                d=m.Design(name,row)
                if row[15]>40:
                    continue
                try:
                    q0,x=paths.standing(d,15.)
                except ValueError:
                    continue
                a=m.contact_model(d,q0,0.,0.,15.)
                qf=m.orientations(np.deg2rad(np.tile(row[13:15],(2,1))))
                z=m.contact_model(d,qf,np.deg2rad(row[9]),0.,15.)
                if not (a and z and a['success'] and z['success'] and a['angle_ok'] and z['angle_ok']):
                    continue
                wheel=abs(z['torque']).max(); standing=abs(a['torque']).max()
                share=np.nansum(z['force'][:,1,2])/(15*m.G)
                angle=max(np.max(abs(a['dq'])),np.max(abs(z['dq'])),row[15])
                s=dict(source=name,diameter_mm=2*row[5],OC_mm=row[0],OD_mm=row[1],standing_E_x_mm=x,
                       standing_Nm=standing,wheel_Nm=wheel,first_drive_share=share,endpoint_margin_mm=1000*z['margin'],
                       pitch_deg=row[9],delta_angle_deg=angle,min_endpoint_walk_clearance_mm=float(row[19]),
                       radius_case=label,row=row.tolist())
                score=max(standing,wheel)+.08*angle-.025*row[19]
                rank.append((score,s))
            rank.sort(key=lambda x:x[0])
            catalogue.extend(x[1] for x in rank[:10])
            records[-1]['endpoint_3D_checked']=len(rank)
            print(name,label,len(candidate),len(rank),flush=True)
    (m.OUT/'第三轮_轮径局部复筛.json').write_text(json.dumps(dict(searches=records,top=catalogue),
                                            ensure_ascii=False,indent=2),'utf-8')
    if catalogue:
        m.r2.csv_rows(m.OUT/'第三轮_轮径局部候选.csv',
                      [{k:v for k,v in x.items() if k!='row'} for x in catalogue])


if __name__=='__main__':
    main()
