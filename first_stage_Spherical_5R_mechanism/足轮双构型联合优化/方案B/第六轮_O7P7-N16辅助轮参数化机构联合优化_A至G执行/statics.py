from engine import *
def reaction(st,r,db,ind=False,outer=False):
 m,qd,w,v,_,_,core,mat=db; is450=r['config']=='Wheel_450';g=r['g'];typ=r['typ']; Rg=[1,0] if ind else [0,1];slots=[];passive_groups={};wheelcent={};wheels=v['end_wheels'] if not is450 else [k['wheel450'] for k in j(st,Path(m['A_四轮物理卡.json']))];G=np.zeros(12);grav=mat['gravity'].copy();pt0=a([k['world_point'] for k in w['wheels']]);old=a(mat['motor'][:,:18]).reshape(12,6,3);cg=pt0[0]-a([mat['A'][5,1],mat['A'][3,2],mat['A'][4,0]])
 # Each auxiliary ideal unit has rolling/fork mass assigned and the remaining fixed bracket counterbalances to the frozen W0 auxiliary CG.
 # W1 spinning wheel .04 kg at C, fork .04 kg at (S+C)/2; swivel balances gravity on both,
 # W2 ball .04 kg at ball center, W3 symmetric unit rollers summing .04kg, centered on hub. Bracket requires physical verification.
 if is450:
  old450=j(st,Path(m['A_450端点原键重建.json']));sc=db[4]['Wheel_450'];pp=[]
  for side in 'LR':
   p=sc['sides'][side];pp.append({k:a(p[v0])/1000 for k,v0 in zip('OCDPEWA',['O_world_mm','C_world_mm','D_world_mm','P_world_mm','E_world_mm','WM_world_mm','WA_world_mm'])})
  vv=dict(v,body=old450['pose'],model_points=pp,end_wheels=wheels);ww=dict(w,headings=[0,0]);oo,_,_,motor,_=raw(st,ww,vv)
  orig450=[]
  for k in old450['wheels']:
   orig450.extend([(k['wheel'],a(p),a(f)) for p,f in zip(k['xyz'],k['forces'])])
  cg=sum((p*f[2] for _,p,f in orig450),start=np.zeros(3))/147.15
  # Moments of horizontal forces at ground are zero about x,y. Ground world origin used below, gravity brings only moment from cg.xy.
  def coeff(wheel,p):
   side=0 if wheel.endswith('L') else 1;o=oo[side];K='A' if wheel.startswith('WA') else 'W';J=a(o['V'][K])-skew(p-pp[side][K])@a(o['om']);arr=np.zeros((12,3))
   for j,(gg,*_) in enumerate(o['upper']):
    k=6+4*side+2*j;midx=4*side+2*j;p1=J[:,k];p2=J[:,k+1];arr[midx]=(p2-gg[1]*p1)/(gg[0]-gg[1]);arr[midx+1]=p1-arr[midx]
   return arr
  tor=a(old450['torque']);grav=-tor-sum((coeff(w,p)@f for w,p,f in orig450),start=np.zeros(12))
 else:
  def coeff(wheel,p):
   if wheel=='WM-L':return old[:,0,:]
   if wheel=='WM-R':return old[:,1,:]
   # At any point of the same rigid body the force Jacobian is affine in its position, recover both ground-plane columns from noncollinear W0 sources.
   jj=[1,3,5] if ind else [1,2,4];u0,u1,u2=pt0[jj,:2];d1=u1-u0;d2=u2-u0;d=p[:2]-u0;det=d1[0]*d2[1]-d1[1]*d2[0];a1=(d[0]*d2[1]-d[1]*d2[0])/det;a2=(d1[0]*d[1]-d1[1]*d[0])/det
   return old[:,jj[0],:]*(1-a1-a2)+old[:,jj[1],:]*a1+old[:,jj[2],:]*a2
 for sideidx in Rg:
  side='LR'[sideidx];main=wheels[sideidx*2];wm=main['wheel'];wheelcent[wm]=a(main['center']);slots.append((wm,0,a(main['contact_xyz_m'][0]),[]))
  if side=='R' or is450:
   row=next(x for x in r['rows'] if x['side']==side);features=list(reversed(row['features'])) if ind else row['features'];ww='WA-'+side
   for no,ff in enumerate(features):
    ppnt=a(ff['p_mm'])/1000;aa=[]
    for j0,k in enumerate(ff['axes']):
     ky=ww+('/roller'+str(ff['index']) if typ=='W3' and j0==1 else '/axis'+str(j0));axis=a(k['unit']);org=a(k['origin_mm'])/1000
     C=a(row['aux']['center'])/1000;gravity_moment=axis@np.cross(C-org,n*(-.06*9.81)) if typ=='W1' and j0==0 else 0.;passive_groups[ky]=gravity_moment;aa.append((ky,axis,org))
    slots.append((ww,no,ppnt,aa))
 N=len(slots);nv=3*N+1;Eq=np.zeros((6+len(passive_groups),nv));b=np.r_[0.,0.,147.15,0.,0.,0.,[-v for v in passive_groups.values()]];MM=np.zeros((12,nv));U=[];ub=[];bd=[(None,None)]*nv;wheelkeys=sorted(set(s[0] for s in slots));nload={k:np.zeros(nv) for k in wheelkeys};drive={k:np.zeros(nv) for k in wheelkeys if k.startswith('WM')};acaps=np.r_[[11.16]*8,[10.]*4]
 for i,(wk,idx,p,axes) in enumerate(slots):
  seg=slice(3*i,3*i+3);Eq[:3,seg]=np.eye(3);Eq[3:6,seg]=skew(p-cg);MM[:,seg]=coeff(wk,p);nload[wk][3*i+2]=1.;bd[3*i+2]=(0.,147.15)
  if wk.startswith('WM'):
   wheel=next(k for k in wheels if k['wheel']==wk);drive[wk][seg]=-a(wheel['axis'])@skew(p-wheelcent[wk])
  for ky,axis,org in axes:Eq[6+list(passive_groups).index(ky),seg]=axis@skew(p-org)
  # Original Q1 uses the guaranteed zero-shear comparison. At mu=0 both regular 8-gons reduce to the same apex; outer infeasibility has no meaning for an unknown real mu.
  for t0 in range(8):
   angle=(2*t0+(0 if outer else 1))*pi/8;ur=np.zeros(nv);ur[seg]=[cos(angle),sin(angle),0.];U.append(ur);ub.append(0.)
 for wk,nv0 in nload.items():U.append(-nv0);ub.append(-10. if is450 and wk.startswith('WA') else -1e-6)
 for k,val in drive.items():U+= [val,-val];ub+=[4,4]
 for qq in range(12):
  for sign in (-1,1):
   ur=sign*MM[qq];ur[-1]=acaps[qq];U.append(ur);ub.append(acaps[qq]-sign*grav[qq])
 obj=np.zeros(nv);obj[-1]=-1.;bd[-1]=(0.,1.);lab=('450' if is450 else 'Q1')+(' outer' if outer else ' inner');o=lp(st,r,'static',lab,obj,Eq,b,a(U),a(ub),bd,ind)
 if 'x' in o:
  x=o['x'];F=x[:-1].reshape((-1,3));tor=-(MM@x+grav);o.update(axes12_Nm=tor,loads={k:nload[k]@x for k in nload},slotted_forces=[dict(wheel=q[0],slot=q[1],point_m=q[2],world_N=f) for q,f in zip(slots,F)],main_drive_and_host_Nm={k:[row@x,-row@x] for k,row in drive.items()},passive_gravity_Nm=passive_groups,passive_equilibrium_residual_Nm=(Eq@x-b)[6:],float_residual=(Eq@x-b)[:6],circular_cone_residual_N=np.max(np.linalg.norm(F[:,:2],axis=1)),twelve_min_margin_Nm=[np.min(acaps[:8]-abs(tor[:8])),np.min(acaps[8:]-abs(tor[8:]))],closed_chain_reference='Unloaded feet, same foot posture and N16 component masses. O1/O2/F/E remain those of unloaded ankle subsystem in same archive; external loads of new wheel act at CPE.',ankle_wrench_raw=txt(st,qd/'CD_两结果六维扳手.csv') if not is450 else '450原冻结数学分体扳手档；新轮静力数值仅在本组合输出',full_matrices=dict(A=Eq,b=b,U=U,ub=ub,motor=MM,gravity=grav,cap=acaps,mu=0),scope='固定旧辅助组件总质量/质心，运动件理想配重，轮胎mu=0数学对照；实际装配、轴承阻力及实物摩擦未定')
 return plain(o)

