from meter import *
from roller_geometry import *
from w3_matrix import *
r=read(O/'A_授权及冻结源原件.json')['index']
g=read(O/'A_接触关口.json');d=read(O/'A_同帧源数据.json')
gsha=digest(O/'A_接触关口.json')
def rd(k):
 p=Path(r[k]['path']); assert digest(p)==r[k]['sha256']; return read(p)
def write0(k,x):write(k,json.loads(json.dumps(x,default=lambda y:y.tolist())))
with op('explicit','D1',gsha):
 j=rd('B_W0_物理矩阵.json');alt=rd('D_W0_独立任务与速度核验.json')['physical_rows']
 old=rd('A_Q1速度和三域.json')
 rr=d['mechanics']['model_points'][1];Oa=1000*a(rr['A']);delt=g['g']['delta'];rh=g['g']['R']
 ps=[];floor=[]
 # Independent local plane support problem: minimizing Z across the disk
 # of radius r yields radial factor sqrt(e_x^2+e_y^2).
 for k in range(8):
    b=k*pi/4;v=sin(delt);r1=rh/8
    e=a([-v*cos(b),-cos(delt),v*sin(b)])
    c=np.r_[Oa[:2],rh]+(rh-r1)*a([-sin(b),0,-cos(b)])
    mid=c-r1*(n-e*e[2])/sqrt(e[0]**2+e[1]**2)
    x=mid+a([-10.,10.])[:,None]*e
    ps.append(x);floor.append(min(x[:,2]))
 assert mx(ps[0]-a(g['ends_mm']))<1e-10 and min(floor[1:])>7.46
 h_received=d['archive']['E_seed']['h']
 assert abs(h_received-(rh-Oa[2]))<1e-12
 # Use original independently traced rows, with new endpoint screws
 # formed from one center and the independent rigid-line derivative.
 z=build(j,alt,g,True)
 K,rank,s,row=sv_kernel(z['E'],z['scale'],lambda:op('decomposition','D1',gsha))
 data={k:v for k,v in z.items() if k!='V'}
 data.update(K=K,rank=rank,singular=s,row_scale=row)
 write0('D1_独立矩阵.json',data)
 B=read(O/'B1_纠正W3物理矩阵.json')
 dif={k:mx(data[k]-a(B[k])) for k in ('E','U','H','obs','task','rim')}
 assert max(dif.values())<1e-10
 # Algebraic dual of the original affine b proof, independently via four
 # products per interval; re-evaluate yaw log cross coupling separately.
 b=d['B11']['thresholds'][-1]
 def scale_pair(f,g):
    x=[i*j for i in f for j in g]; return [min(x),max(x)]
 upstream_rates=old['metric_coeff_enclosure']['k']
 mixing=sum(.002*max(map(abs,upstream_rates[i])) for i in (3,4))
 envelope=sum(scale_pair(v,c)[1] for v,c in zip(
    b['affine_components'],[[1,1],[-.002,.002],[-.002,.002],[-.05,b['world_yaw_upper_rad_per_mm']],[-.002,.002],[-2,2]]))
 assert envelope<-.04948 and mixing<.001
 # Analytic propagation in D of the W3 normal pair: active support
 # avg cancels spin; difference leaves nonzero hub coefficient after pitch.
 diff=a(z['end'][1,2]-z['end'][0,2])
 avg=a(z['end'][:,2]).mean(0)
 assert mx(avg[23:])<1e-15 and abs(diff[23])>.017 and abs(diff[24])<1e-15
 axis=a(rr['E'])-rr['C']; assert axis[1]==0
 assert abs(float(z['W'][0])-g['mid_mm'][0]/1000)>.373
 w0_res=mx(lift(j['eq'])@K)
 assert w0_res<1e-12
 # Source guards on 4 spherical two-motor paired offsets.
 offsets=[7,9,11,13]
 gain=[a(z['U'])[2*k:2*k+2,x] for k,x in enumerate(offsets)]
 sep=min(abs(i[0]-i[1]) for i in gain)
 assert sep>1.2 and max(mx(i) for i in gain)<2.
 # In U=0 fiber, positive singular gap backs the exact closed-chain argument.
 qU,ru,sU,_=sv_kernel(np.vstack((z['E'],z['U'])),z['scale'],lambda:op('decomposition','D1',gsha))
 assert qU.shape[1]==0
 write0('D1_几何与传递独核.json',dict(pass_=True,gsha=gsha,old_eq_reused='D_W0_独立任务与速度核验/physical_rows',
    exact=True,nominal_floor_gaps_mm=floor,points_world_mm=ps,max_dif=dif,right_y_axis_absolute=axis[1],
    old_W0_to_W3='只证明 W3 包含于 W0 的已核名义速度域，反向包含不成立于当前 W0 见证。',
    w0_inclusion_residual=w0_res,zero_controls_task_fibre=qU.shape[1],U_rank=ru,U_smin=min(sU),
    same_limit_rad=.05,same_old_metric_coeff=upstream_rates,zero_world_yaw_max_abs_kappa=mixing,
    old_yaw_029_b_upper_rederived_mm_per_mm=envelope,validated_augmented_rank=rank,spherical_min_phase_separation=sep,
    right_aux_sample_normal_avg=avg,right_aux_sample_normal_diff=diff))
 print('D geometry',floor[1],envelope,mixing,rank,ru)