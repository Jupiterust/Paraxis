"""Index prior native CAD readings and establish the coordinate registration."""

import csv
import json
from pathlib import Path

import numpy as np

import paraxis_round5_loads as m


PROJECT=Path(__file__).resolve().parent
FIRST=Path('E:/solidwork_project/11_26_2026_motify/B_Theta90_Phi20_行程验证')
NATIVE=PROJECT/'800mm站立筛选'/'E离地50mm'/'双球面5R_下部共面版'
TARGET=m.OUT.parent/'SolidWorks'


def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as src:
        return list(csv.DictReader(src))


def main():
    local=NATIVE/'共面_铰心参数.json'
    geom=json.loads(local.read_text('utf-8-sig'))
    axes=geom['cad_frame']
    up=-np.array(axes['down'])
    tr=np.column_stack((axes['forward'],-np.array(axes['axis_X']),up))
    assert abs(np.linalg.det(tr)-1.)<1.e-10
    ca,da=[tr.T@geom['standing'][key] for key in ('C_ray','D_ray')]
    p0=np.rad2deg(np.arctan2([ca[0],da[0]],[-ca[2],-da[2]]))
    assert np.max(abs(p0-[-70.,65.]))<2e-6
    path=FIRST/'B_θ90_全过程_1度.csv'
    g1=rows(path)
    theta=[float(x['CAD_θ_deg']) for x in g1]
    center=g1[len(g1)//2]
    formatted=[]
    for x in g1:
        formatted.append(dict(theta_deg=float(x['CAD_θ_deg']),phi_in_math_frame_deg=p0[0]+float(x['Δϕ_deg']),
                          native_phi_deg=float(x['CAD_ϕ_deg']),J1_CAD_reference_deg=float(x['CAD_q1_deg']),
                          J5_CAD_reference_deg=float(x['CAD_q5_deg']),collision_pairs=x['干涉零件对_体积_mm3'],
                          native_axis_convention='+X CAD, +Y turns toward +Z',source_or_inference=x['间隙来源']))
    snapshot=json.loads((m.OUT/'第五轮_CAD数学姿态交换.json').read_text('utf-8'))
    for x in snapshot['poses']:
        q=np.array(x['active_relative_deg'])
        f=np.array(x['phi_theta_deg'])
        x['group_1_estimated_CAD_reference_deg']=q[:,0,:]+[float(center['CAD_q1_deg']),float(center['CAD_q5_deg'])]
        x['pose_inside_G1_existing_theta_90_phi20_by_leg']=(abs(f[:,0,1]-90.)<2e-6)&(abs(f[:,0,0]-p0[0])<=20.000002)
        x['estimated_group1_angles_require_new_native_confirmation']=True
    existing_dual=rows(NATIVE/'共面_原生干涉.csv')
    integration=dict(source_class='existing native readback products, new coordinate registration',
        registration=dict(CAD_from_math_body_rotation=tr,original_CAD_ball_center_mm=axes['O'],
                          meaning='Local directions only. For a world pose undo body R before applying this transform.',
                          CAD_common_X_corresponds_to='minus mathematical y',nominal_math_phi_1_2_deg=p0,
                          calibration_reference_file=str(local)),
        G1_T90_native=dict(samples=len(g1),raw=str(path),theta_range_deg=[min(theta),max(theta)],
               nominal_CAD_active_ref_deg=[float(center['CAD_q1_deg']),float(center['CAD_q5_deg'])],
               J1_range_deg=[formatted[0]['J1_CAD_reference_deg'],formatted[-1]['J1_CAD_reference_deg']],
               J5_range_deg=[formatted[0]['J5_CAD_reference_deg'],formatted[-1]['J5_CAD_reference_deg']],
               interaction='historical two axial overlaps',hard_and_software_limit=None,native_encoded_zero=None,
               continuous_expanded_G1_G2_window_validated=None),
        G2_zero_by_encoder=None,real_hardware_hard_stops=None,raw_G2_and_lower_joint_rows=rows(NATIVE/'整腿_站立关节基准.csv'),
        raw_G1_native_axis_rows=rows(FIRST/'轴向配合与优化约束'/'B_统一坐标_轴线肩面安装面.csv'),
        dual_master_existing_interference=existing_dual,updated_part_masses=None,
        shots=snapshot['poses'])
    TARGET.mkdir(exist_ok=True,parents=True)
    (TARGET/'P0_既有原生证据与坐标对齐.json').write_text(json.dumps(integration,ensure_ascii=False,indent=2,
                                                                 default=lambda x:x.tolist()),'utf-8')
    m.foot.m.r2.csv_rows(TARGET/'P0_G1_历史实体θ90方位与主动角.csv',formatted)
    print(np.round(tr,8),p0)


if __name__=='__main__':
    main()
