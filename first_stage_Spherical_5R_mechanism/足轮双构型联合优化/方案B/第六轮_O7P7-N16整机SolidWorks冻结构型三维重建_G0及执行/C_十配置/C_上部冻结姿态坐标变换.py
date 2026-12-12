from pathlib import Path
import json, numpy as np
from scipy.spatial.transform import Rotation as Rot
import time,hashlib
P=Path(__file__).resolve().parent; G=P.parent; root=G.parent; B=G/'B_共同E0'; log=P/'C_上部计量.jsonl'
def event(k,**args):
 with log.open('a',encoding='utf8') as f:f.write(json.dumps(dict(event=k,monotonic_ns=time.perf_counter_ns(),**args),ensure_ascii=False)+'\n');f.flush()
def read(p):
 event('read',path=str(p));return json.loads(Path(p).read_text('utf-8-sig'))
def unit(x):return x/np.linalg.norm(x)
def basis(x,y):
 x=unit(x);y=unit(y-x*(x@y));return np.column_stack([x,y,np.cross(x,y)])
def rigid_tf(ref,M,a,b):
 t=np.array(ref);return np.r_[(M@t[:9].reshape(3,3).T).T.ravel(),(b+M@(t[9:12]*1e3-a))*.001,1,0,0,0]
def plain(v):
 if isinstance(v,np.ndarray):return v.tolist()
 if isinstance(v,np.generic):return v.item()
 raise TypeError(type(v))
a=read(next(G.glob('A_数学*.json'))); reg=read(next(G.glob('A_E0*.json')))
h=read(reg['hip_source']);Q=np.array(h['math_to_cad'])
et=read(B/'B_最终原生显示及质量索引.json')['components']
cfg=read(next(root.glob('*SolidWorks数学*/03*.json')))['configurations']
names='E0 I_L_064 I_R_064 I_L_080 I_R_080 II_L_064 II_L_080 II_R_064 II_R_080 Wheel_450 Q1_K012'.split()
out={'schema':'configs[name].tf[instance] = SW Transform2 in metres; sides.*_world_mm, rotation matrices act on column vectors. E0 references fixed, 5R J2/J3 and J4/J3 paired per physical side.', 'configs':{}}
for j,(name,c) in enumerate(zip(names,cfg)):
 T=np.array(c['T_world_from_body_m']);rb=T[:3,:3];org=T[:3,3]*1e3;cb={};data=dict(source_key=c['id'],source=c['source'],body=dict(T_world_from_body_m=T,origin_world_mm=org,R_world_from_body=rb),tf=cb,sides={},angles_deg=c['angles_deg'])
 cb['Body.hip_reference']=rigid_tf(et['Body.hip_reference']['transform'],rb,np.array([0.,0.,800.]),org)
 for i,s in enumerate('LR'):
  side=reg['E0'][s]; base=side['geometry']; L0=np.array(side['hip_origin_world_mm']); O=org+rb@(L0-[0,0,800]); C0,D0,P0,E0=[np.array(base[k]) for k in ('C','D','P','E')]
  reg0=a['registration_sources'][0]['registration']['supports'][i]; R0=np.array(reg0['R_comp_to_world'])
  if j==10:
   pts=c['world_points_LR'][i];C,D,Pw,E=[np.array(pts[k])*1000 for k in ('C','D','P','E')]
   bsole=Rot.from_euler('z',c['sole_world_yaw_rad_LR'][i]).as_matrix()
   ang=c['local_ankle_deg'][i];R=bsole@Rot.from_euler('x',ang[0],degrees=True).as_matrix()@Rot.from_euler('y',ang[1],degrees=True).as_matrix()
   if np.linalg.norm(O-np.array(pts['O'])*1e3)>1e-8:raise ValueError('Q1 hip')
  else:
   support=a['registration_sources'][j]['registration']['supports'][i];R=np.array(support['R_comp_to_world']);E=np.array(support['E_world_m'])*1000; C=E+R@R0.T@(C0-E0);Pw=E+R@R0.T@(P0-E0);bsole=np.array(c['sole_world_rotation_LR'][i])
  sd=data['sides'][s]=dict(O_world_mm=O,C_world_mm=C,P_world_mm=Pw,E_world_mm=E,R_CPE_comp_to_world=R,R_sole_to_world=bsole,groups={})
  for nw,w in enumerate(side['W0']):
   p0=np.array(w['E0']['center'])*1000;cc=E+R@R0.T@(p0-E0)
   if j==10: assert np.linalg.norm(cc-np.array(pts['WA'[nw]])*1000)<1e-6
   sd[['WM_world_mm','WA_world_mm'][nw]]=cc
  for gi in (1,2):
   rel= lambda k:next(x for x in h['joints'] if x['id']==f'{s}.G{gi}.J{k}')
   jj=[np.array(rel(k)['unit_axis']) for k in (2,3,4)]
   rx=lambda q:Rot.from_euler('x',q,degrees=True).as_matrix()
   qs=[c['angles_deg'][f'{s}_M{(gi-1)*2+k}'] for k in (1,2)];q0=[cfg[0]['angles_deg'][f'{s}_M{(gi-1)*2+k}'] for k in (1,2)]
   th=np.deg2rad(c['geometry_theta_LR_deg'][i][gi-1]);xx=-np.cos(th);rr=np.sin(th);v=rx(qs[0])@jj[0]
   phase=np.arctan2(v[2],v[1])+np.sign(np.cross(jj[0],jj[1])[0])*np.arccos(np.clip((jj[0]@jj[1]-xx*v[0])/(rr*np.linalg.norm(v[1:])), -1,1))
   recovered=O+np.linalg.norm((C0 if gi==1 else D0)-L0)*rb@Q.T@np.array([xx,rr*np.cos(phase),rr*np.sin(phase)])
   if gi==1: tgt=C
   elif j==10:tgt=D
   else:tgt=recovered
   if gi==2:
    sd['D_world_mm']=tgt;D=tgt
    sd['DP_length_E0_difference_mm']=np.linalg.norm(D-Pw)-np.linalg.norm(D0-P0)
    assert abs(sd['DP_length_E0_difference_mm'])<2e-5
   target=Q@rb.T@unit(tgt-O);orig=Q@unit((C0 if gi==1 else D0)-L0)
   vv=[rx(qs[0])@jj[0],target,rx(qs[1])@jj[2]]
   vv0=[rx(q0[0])@jj[0],orig,rx(q0[1])@jj[2]]
   frames=[rx(qs[0]-q0[0]),basis(vv[0],target)@basis(vv0[0],orig).T,basis(vv[2],target)@basis(vv0[2],orig).T,rx(qs[1]-q0[1])]
   delta=[rb@Q.T@dm@Q for dm in frames]
   ur=[]
   for k,m in enumerate(delta):
    key=s+'.'+('G2_' if gi==2 else '')+'L'+str(k+1);cb[key]=rigid_tf(et[key]['transform'],m,L0,O)
   e_recovery=float(np.linalg.norm(recovered-tgt))
   for idx,field in enumerate(('J2','J4')):
    est=delta[1 if idx==0 else 2]@(Q.T@orig)
    ur.append(np.rad2deg(np.linalg.norm(np.cross(unit(est),unit(tgt-O)))))
   assert e_recovery<2.0e-5 and max(ur)<1e-5,(name,s,gi,e_recovery,ur)
   sd['groups']['G'+str(gi)]=dict(J2_J3_J4_world=[rb@Q.T@v for v in vv],theta_deg=np.rad2deg(th),M_deg=qs,J3_from_both_link_residual_deg=ur,output_chart_to_anchor_residual_mm=e_recovery)
  for k in ('M1','M2','M3','M4'):
   cb[s+'.'+k]=rigid_tf(et[s+'.'+k]['transform'],rb,L0,O)
  n=(R@R0.T)@np.array([0.,-1,0]);m0=np.array([0.,-1,0]); dp=basis(Pw-D,n)@basis(P0-D0,m0).T
  sd['R_W_from_DP_native']=dp@np.array(et[s+'.DP']['transform'][:9]).reshape(3,3).T
  sd['R_W_from_CPE_native']=R@R0.T@np.array(et[s+'.CPE']['transform'][:9]).reshape(3,3).T
  for k,aa,bb in [('OC',C0-L0,C-O),('OD',D0-L0,D-O)]:
   cb[s+'.'+k]=rigid_tf(et[s+'.'+k]['transform'],basis(bb,n)@basis(aa,m0).T,L0,O)
 if j:out['configs'][name]=data
 else:
  assert max(np.max(np.abs(v-np.array(et[k]['transform']))) for k,v in cb.items())<1e-12
 event('configuration',id=name,transforms=len(cb))
path=P/'C_上部与姿态锚点.json';path.write_text(json.dumps(out,ensure_ascii=False,indent=1,default=plain,allow_nan=False),encoding='utf8')
data=read(path);assert len(data['configs'])==10 and all(len(x['tf'])==29 for x in data['configs'].values())
event('validated',configs=10,transforms=290,kernel=0,new_poses=0,solves=0)
print(path, len(path.read_bytes()))
