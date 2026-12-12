from meter import *
import numpy as np
m={k:Path(v) for k,v in j('B',P/'sources.json').items()};w=j('B',m['六输入、秩、配载与物理速度']);q=j('B',m['Q₁几何与滚动']);a=j('B',P/'01_W0基线与接口源键.json');b11=j('B',m['B11 符号证书']);full=j('B',m['同任务阈值证书']);f0=next(z for z in full if z['domain']=='D2' and z['case']['id']=='B02');base=np.array(w['rank']['physical_constraint']);rho=w['b_fixed'];fr=w['rank'];r={q['key']:np.array(q['row']) for q in w['row_keys']};sc=np.array(fr['row_scale']);cols=np.array(fr['column_scale']);M=np.array(w['forward_basis_with_air_free_rotor']);E=np.array(w['inverse_map']);global_proof={}
def start(kk,j0):
 reserve('B',f'R({kk},{j0})','R',1,24)
def op(kk,j0,k,cap):
 reserve('B',f'R({kk},{j0})/{k}',k,1,cap)
def end(kk,j0,**notes):
 emit('B','success',label=f'R({kk},{j0})',**notes)
order=[z for z in w['row_keys'] if z['kind']=='等式'];assert len(order)==len(base);base2=np.array([z['row'] for z in order]);good=np.max(abs(base-base2))<1e-8
for i,tag in [(1,'K0'),(2,'KI')]:
 reserve('B',tag,'model_branch',1,8);start(i,1)
 idx=[k for k,z in enumerate(order) if tag=='K0' or ('WA-R/' not in z['key'] or not z['key'].endswith('横向'))]
 H=base[idx];scaled=(H/sc[idx,None])*cols
 op(i,1,'factor',24);s=np.linalg.svd(scaled,compute_uv=False)
 op(i,1,'row_pass',48);res=np.max(abs(H@M)); op(i,1,'verification',24)
 singular_guard=fr['scaled_rank_lower_guard'];rec=dict(rows=[order[k]['key'] for k in idx],nrows=len(idx),rank_nominal=int(sum(s>singular_guard)),sigma17=float(s[16]),sigma18=float(s[17]),source_guard=singular_guard,regression_K0_singular_values_max_delta=float(np.max(abs(s-np.array(fr['scaled_singular_values'])))) if tag=='K0' else None,raw_max_null_residual=float(res),row_key_identity_residual=float(abs(base2-base).max()),row_coordinate_scale=sc[idx].tolist(),column_coordinate_scale=cols.tolist())
 if tag=='KI':
  lat=r['WA-R/0/横向']-r['WM-R/0/横向'];diff=r['WA-R/1/纵向']-r['WA-R/3/纵向']
  ix=int(np.argmax(abs(diff)));assert abs(diff[ix])>0
  coef=float(lat[ix]/diff[ix]);rec.update(long_difference_norm=float(np.max(abs(diff))),signed_lateral_factor=coef,recovered_lateral_all_max=float(max(np.max(abs(r[f'WA-R/{h}/横向']-r['WM-R/0/横向']-coef*diff)) for h in range(4))),right_offset_world_m=(np.array(q['contacts'][3]['tread_positions_m'][1])-q['contacts'][2]['center']).tolist(),material_y_separation_m=q['contacts'][3]['tread_positions_m'][1][1]-q['contacts'][3]['tread_positions_m'][3][1]);print('KI',rec['signed_lateral_factor'],rec['recovered_lateral_all_max'])
 global_proof[tag]=rec;end(i,1,rank=rec['rank_nominal'])
 start(i,2);op(i,2,'row_pass',48);v=E@M-np.eye(7);rec.update(roundtrip_absmax=float(np.max(abs(v))),input_order=['B_X mm','B_Z mm','gamma rad','wx rad','wy rad','wz rad','WA-L free rad'],six_input_cap=w['input_caps'],lift_24_by_7=M.tolist(),inverse_7_by_24=E.tolist(),actuator_rates_12_by_6=w['actuator_coeff_rad'],null_nonshape={'count':1,'axis':'WA-L phase','role':'zero foot/shape readout and no contact force'},archived_active_inequalities=[z['key'] for z in w['row_keys'] if z['kind']!='等式']);end(i,2,roundtrip=rec['roundtrip_absmax'])
 start(i,3);op(i,3,'row_pass',48);v=np.array(f0['nominal_witness_u']);actual=M[:,:6]@v;err=np.max(abs(actual-f0['physical_rates24']));rec.update(witness_physical_maxdiff=float(err),material=w['material'],window_metric_coefficients=w['metric_coeff_enclosure'],B02_witness=f0['nominal_witness_u'],B02_witness_rates12=f0['all_axis_rates_rad_per_mm'],witness_k_bound=f0['range'],B11=b11,dual='J_c^T f applied to floating base/links; no WA-R lateral multiplier in KI; freedom in K0 contact multipliers does not transfer as a force witness.')
 end(i,3,witness_physical_maxdiff=float(err))
 print(tag,rec['rank_nominal'],rec['sigma17'],rec['regression_K0_singular_values_max_delta'],res,err)
save('B',P/'B_K0_KI矩阵回代.json',global_proof)
