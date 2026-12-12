"""Reuse native E0 material frames and the archived full-precision pose. Lengths here are mm."""
from pathlib import Path
import json, csv
import numpy as np
from scipy.spatial.transform import Rotation
P=Path(__file__).resolve().parent
B=next(P.parent.glob("B_*"))
H=next(P.parent.parent.glob("*整机SolidWorks数学数据交接_待联合审核"))
def J(p): return json.loads(p.read_text(encoding="utf-8-sig"))
def save(name,x): (P/name).write_text(json.dumps(x,ensure_ascii=False,indent=1,allow_nan=False),encoding="utf8")
A=np.asarray
def norm(v): return v/np.linalg.norm(v)
def turn(axis,rad): return Rotation.from_rotvec(A(axis)*rad).as_matrix()
def triad(z,y):
    z=norm(z); y=norm(y-z*(y@z))
    return np.column_stack([y,np.cross(z,y),z])
def frame(R,p):
    T=np.eye(4);T[:3,:3]=R;T[:3,3]=p
    return T
def inv(T): return frame(T[:3,:3].T,-T[:3,:3].T@T[:3,3])
def read_tf(a):return frame(A(a[:9]).reshape(3,3).T,1000*A(a[9:12]))
def sw(T):return [*T[:3,:3].T.ravel().tolist(),*(T[:3,3]/1000).tolist(),1,0,0,0]
def transform(T,x):return A(x)@T[:3,:3].T+T[:3,3]
def rel(R,p,refR,refp):return frame(R,p)@inv(frame(refR,refp))
def anchored_spin(Q,x,p):return frame(Q,p-Q@x)
def vlist(d):return {k:A(v,dtype=float) for k,v in d.items()}
def plain(obj):
    if isinstance(obj,dict):return {k:plain(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [plain(x) for x in obj]
    if isinstance(obj,np.ndarray):return obj.tolist()
    return obj
math=J(next(P.parent.glob("A_数学Agent_11*.json")))
src=J(next(H.glob("03_*.json")))["configurations"]
tab2=J(next(H.glob("02_*.json")))
reg=J(next(P.parent.glob("A_E0*.json")))["E0"]
E0={k:read_tf(v["transform"]) for k,v in J(next(B.glob("*最终原生显示及质量索引.json")))["components"].items()}
names=["E0","I_L_064","I_R_064","I_L_080","I_R_080","II_L_064","II_L_080","II_R_064","II_R_080","Wheel_450","Q1_K012"]
upperpath=P/"C_上部与姿态锚点.json"
up=J(upperpath)["configs"] if upperpath.is_file() else {}
EX=np.array([1.,0,0]); EY=np.array([0.,1,0]); EZ=np.array([0.,0,1])
targets={};tfs={}; max_rod_delta=0
for i, (name,conf) in enumerate(zip(names,src)):
    archive=math['registration_sources'][i]['registration']
    Q1=name=='Q1_K012'
    provenance=math['records'][i]
    r=targets[name]=dict(source_key=conf['id'],source=conf['source'],angles_deg=conf['angles_deg'],contact=provenance['contact'],two_feet_gap_mm=provenance['foot_gap_mm'],sides={},body_matrix_math=conf['T_world_from_body_m'],heading_left_main_rad=provenance['Q1_detail']['heading_rad'] if Q1 else None)
    ts=tfs[name]={}
    bmat=A(conf['T_world_from_body_m']); bmat[:3,3]*=1000
    ts['Body.hip_reference']=rel(bmat[:3,:3],bmat[:3,3],np.eye(3),np.array([0.,0.,800.]))@E0['Body.hip_reference']
    for n,side in enumerate('LR'):
        s=reg[side];g0=vlist(s['geometry']);k0=math['registration_sources'][0]['registration']['supports'][n]
        e0=g0['E'];R0=A(k0['R_comp_to_world'])
        if Q1:
            pts=vlist({k:v for k,v in conf['world_points_LR'][n].items() if k in ('O','C','D','P','E','W','A')})
            E=1000*pts['E'];ankle=np.deg2rad(conf['local_ankle_deg'][n]);sole=turn(EZ,conf['sole_world_yaw_rad_LR'][n]); mid=sole@turn(EX,ankle[0]);R=mid@turn(EY,ankle[1]); sole_origin=1000*A(conf['sole_reference_world_m'][n])
        else:
            support=archive['supports'][n];E=1000*A(support['E_world_m']);R=A(support['R_comp_to_world'])
            sole=A(archive['sole_R_world_LR'][n]); p,rr=archive['ankle_chart_q_raw'][n];mid=R@turn(EY,-p)
            sole_origin=E+14*(mid@EZ-sole@EZ)
            assert np.max(abs(sole-mid@turn(EX,-(1-2*n)*rr)))<2e-12
        cpe=rel(R,E,R0,e0); mid_delta=rel(mid,E,np.eye(3),e0);sole_delta=rel(sole,sole_origin,np.eye(3),e0)
        O=transform(cpe,g0['O']); V=transform(sole_delta,g0['V']); AX=A(s['output_axes_world'])@cpe[:3,:3].T;U=[]
        for h in range(2):
            a=np.deg2rad(conf['angles_deg'][side+'_N16_'+str(h+1)]-src[0]['angles_deg'][side+'_N16_'+str(h+1)])
            uk=O[h]+turn(AX[h],a)@(cpe[:3,:3]@(g0['U'][h]-g0['O'][h]));U.append(uk)
        U=A(U); lengths=np.linalg.norm(V-U,axis=1); max_rod_delta=max(max_rod_delta,max(abs(lengths-315.70643088023195)))
        if not Q1:
            for actual,sk in [(U,'U'),(V,'V'),(O,'O_comp_m')]:
                expected=E+1000*A(support[sk])@R.T; assert np.max(abs(expected-actual))<5e-7,(side,name,sk,expected,actual)
        else:
            ports={x['port']:1000*A(x['point_world_m']) for x in archive['ports'] if x['side']==side}
            assert np.max(abs(A([ports['O1'],ports['O2']])-O))<1e-6
        F=transform(cpe,g0['F']); C=transform(cpe,g0['C']); PP=transform(cpe,g0['P'])
        h0=A(s['hip_origin_world_mm']); Hnow=transform(rel(bmat[:3,:3],bmat[:3,3],np.eye(3),[0,0,800]),h0)
        # Reconstruct D from its archived 5R intermediate rays and closed-branch result when available.
        dn=None
        if Q1:dn=1000*pts['D']
        if name=='E0':dn=g0['D']
        if name in up:dn=A(up[name]['sides'][side]['D_world_mm'])
        wy=cpe[:3,:3]@np.array([0.,-1.,0.])
        sources={key:next(z for z in tab2['wheel_rows'] if z['wheel']==prefix+'-'+side) for key,prefix in [('wheel','WM'),('aux_wheel','WA')]}
        wheels={}
        for role,w in sources.items():
            initial=w['E0'];center=transform(cpe,1000*A(initial['center']));axis=cpe[:3,:3]@A(initial['axis']); radius=1000*w['radius_m']; phase=None
            if Q1:phase=conf['wheel_phases_rad'][w['wheel']]
            if Q1 or name=='Wheel_450':
                ref=next(z for z in conf['wheel_geometry'] if z['wheel']==w['wheel']) if Q1 else w['wheel450']
                assert np.linalg.norm(center-1000*A(ref['center']))<1e-6 and np.linalg.norm(axis-A(ref['axis']))<1e-10
            offsets=[(A(t)-A(initial['center']))@A(initial['axis'])*1000 for t in initial['contact_xyz_m']]
            if role=='wheel':offsets=[-14.0*np.sign(axis[2])] if abs(axis[2])>1e-10 else [0.0]
            radial=norm(EZ-axis*(axis@EZ));contacts=A([center+axis*off-radius*radial for off in offsets]); wheels[role]=dict(wheel=w['wheel'],center_mm=center,axis=axis,radius_mm=radius,nominal_phase_rad=phase,contact_points_mm=contacts,min_gap_mm=min(contacts[:,2]))
            if Q1 or name=='Wheel_450':
                assert abs(min(contacts[:,2])-1000*ref['contact_gap_m'])<1e-6
        anchors=dict(O_h_mm=Hnow,C_mm=C,D_mm=dn,P_mm=PP,E_mm=E,O12_mm=O,U12_mm=U,V12_mm=V,F_mm=F,output_axes=AX,crank_outward_angles_deg=[conf['angles_deg'][side+'_N16_'+str(h+1)] for h in range(2)],sole_R=sole,sole_reference_mm=sole_origin,foot_gap_mm=provenance['foot_gap_mm'][n],roll_axis=mid@EX,pitch_axis=cpe[:3,:3]@EY,roll_center_mm=E+14*(mid@EZ),pitch_center_mm=E,wheels=wheels)
        r['sides'][side]=anchors
        for role,tm in E0.items():
            if not role.startswith(side+'.'):continue
            k=role.split('.')[1]; delta=None
            if k in ['M1','M2','M3','M4','L1','L2','L3','L4'] or k.startswith('G2_'):continue
            if k in ('footplate','sole_pedestal','yaw_key'):delta=sole_delta
            elif k in ('carrier','Roll_axis','Roll_bearing_positive','Pitch_axis','Pitch_bearing_positive'):delta=mid_delta
            elif k in ('OC','OD','DP'):
                if k in ('OD','DP') and dn is None:continue
                a,b={'OC':(Hnow,C),'OD':(Hnow,dn),'DP':(dn,PP)}[k]; a0,b0={'OC':(h0,g0['C']),'OD':(h0,g0['D']),'DP':(g0['D'],g0['P'])}[k]
                delta=rel(triad(b-a,wy),a,triad(b0-a0,np.array([0.,-1.,0.])),a0)
            elif k.startswith('N'):
                h=int(k[1])-1;namepart=k[3:];crankspin=turn(AX[h],np.deg2rad(anchors['crank_outward_angles_deg'][h]-src[0]['angles_deg'][side+'_N16_'+str(h+1)]));crank=anchored_spin(crankspin,O[h],O[h])@cpe
                if namepart=='crank':delta=crank
                elif namepart=='rod':
                    delta=rel(triad(V[h]-U[h],AX[h]),U[h],triad(g0['V'][h]-g0['U'][h],A(s['output_axes_world'][h])),g0['U'][h])
                elif namepart in ('Ueye','Upin'):delta=crank
                elif namepart in ('Veye','Vpin'):delta=sole_delta
                elif namepart in ('case','shaft','near','far'):delta=cpe
                else:raise KeyError(role)
            elif k in wheels:
                wh=wheels[k]; ph=wh['nominal_phase_rad'];delta=cpe if ph is None else anchored_spin(turn(wh['axis'],ph),wh['center_mm'],wh['center_mm'])@cpe
            elif k in ('CPE','CPE_other','C','P','CPE_seat','aux_axle','hub','clamp1','clamp2','bridge','bridge_cross'):delta=cpe
            else:raise KeyError(role)
            ts[role]=delta@tm
    if name in up:
        for k,v in up[name]['tf'].items():ts[k]=read_tf(v)
    if name=='E0':
        for k,v in ts.items():assert np.max(abs(v-E0[k]))<2e-10,(k,np.max(abs(v-E0[k])))
assert max_rod_delta<1e-6,max_rod_delta
save('C_逐配置数学回测目标.json',plain(targets))
if len(up)==10:
    for key in names[1:]: assert tfs[key].keys()==E0.keys(),(key,E0.keys()-tfs[key].keys(),tfs[key].keys()-E0.keys())
    dst=P/'C_构造位姿.tsv'
    with dst.with_suffix('.tmp').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        for key in names[1:]:
            for role in E0:w.writerow([key,role,*sw(tfs[key][role])])
    dst.with_suffix('.tmp').replace(dst)
print("ten pose targets and transform counts",[(k,len(v)) for k,v in tfs.items()],"max rod metric delta",max_rod_delta)
