from base import *
from scipy.optimize import linprog
EXP={'B':6,'C':24,'D':16,'E':64,'F':24,'G':18}; LP={'C':3,'D':2,'E':8,'F':4,'G':4}; angles=['d','p','q','psi','L','R']
def snapshot(st):
 m,q,w,v,s,c=cfg(st);core=j(st,P/'base_matrix.json');zz=np.load(io.BytesIO(src(st,q/'CD_同点力学矩阵.npz')));mat={k:zz[k] for k in zz}; return m,q,w,v,s,c,core,mat
def pair(st,typ,i,g,db,config='Q1_K012',fixed_h=None):
 _,_,w,v,sc,cards,core,_=db; rr=[];h=fixed_h
 for side in ['R','L']:
  reserve(st,f'{i}:{config}/{side}',typ+' explicit',1,EXP[st]);O,T=env(sc,cards,config,side)
  if h is None:
   assert config=='Q1_K012' and side=='R';h0=0.
  else:h0=h
  pts,aux,bad=shape(typ,g,O,T,h0);z=min(x[1][2] for x in pts)
  if h is None:
   h=-z/(T@n)[2];delta=h*T@n;pts=[(k,p+delta,[(e,c+delta) for e,c in axes]) for k,p,axes in pts];aux['center']=aux['center']+delta
   if 'ground_axis' in aux: 
    e=pts[0][2][0][0];S=pts[0][2][0][1];cross=S-S[2]/e[2]*e;aux['ground_axis']=cross;aux['trail']=(cross-pts[0][1])@unit(np.cross(pts[0][2][1][0],n));aux['lateral']=(cross-pts[0][1])@unit(pts[0][2][1][0]-(pts[0][2][1][0]@n)*n)
  gap=min(x[1][2] for x in pts)
  if abs(h)>R0/2+1e-9:bad.append('h outside window')
  if config=='Wheel_450':role='contact'
  elif config=='Q1_K012':role='contact' if side=='R' else 'air'
  else:
   source=next(u for u in cards if u['配置']==config and u['侧']==side)
   role='air' if float(source['最低点对地高mm'])>1e-7 else 'contact'
  if (role=='contact' and abs(gap)>1e-7) or (role=='air' and gap<1e-7):bad.append('ground role')
  row=dict(side=side,mode=role,gap_mm=gap,features=[dict(index=k,p_mm=p,axes=[dict(unit=e,origin_mm=c) for e,c in axes]) for k,p,axes in pts],aux=aux,problems=bad,origin_mm=O)
  if role=='contact':
   axes=pts[0][2];cols=np.column_stack([np.cross(e,(pts[0][1]-c)/100) for e,c in axes]);sv=np.linalg.svd(cols,compute_uv=False);non=sv[sv>1e-8];row['passive_singular_scaled']=sv;row['inv_smallest_nonzero']=1/min(non) if len(non) else None;row['independent_column_work_residual']=max(abs(np.sum(cols.T*np.array([.2,.5,-.3]),axis=1)-np.array([e@np.cross((pts[0][1]-c)/100,[.2,.5,-.3]) for e,c in axes])))
  rr.append(row)
 return plain(dict(typ=typ,id=i,config=config,g=g,h=h,rows=rr,geom_ok=all(not x['problems'] for x in rr),minimum_geometric_margin=min(R0/2-abs(h),rr[1]['gap_mm']) if config=='Q1_K012' else None))
def sched(ls,n):
 # compare within same layer and where both conditioning and geometric margin available.
 def layer(r):
  i=r['id'];return (int(i)%4 if r['typ']=='W1' else ((int(i)-1)%4 if r['typ']=='W3' and int(i) else 0)) if isinstance(i,int) else 0
 valid=[k for k in ls if k['geom_ok']]
 def measure(r):return r['rows'][0]['inv_smallest_nonzero'],r['minimum_geometric_margin']
 out=[]
 for r in valid:
  c,m=measure(r)
  if not any(layer(s)==layer(r) and measure(s)[0]<c-1e-7 and measure(s)[1]>m+1e-7 for s in valid if s is not r):out.append(r)
 groups={}
 for r in out:groups.setdefault(layer(r),[]).append(r)
 return [g[k] for k in range(max((len(g) for g in groups.values()),default=0)) for _,g in sorted(groups.items()) if k<len(g)][:n]
def lp(st,r,cls,label,c,eq,b,U,ub,bounds,ind=False):
 typ=r['typ'];reserve(st,f"{r['id']} {label} {'independent' if ind else 'main'}",typ+' '+cls,1,LP[st]);start=time.perf_counter();res=linprog(c,A_ub=U,b_ub=ub,A_eq=eq,b_eq=b,bounds=bounds,method='highs-ipm' if ind else 'highs-ds',options={'time_limit':25,'maxiter':500,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9});out=dict(call=label,backend='IPM' if ind else 'DS',status=res.status,message=res.message,iterations=res.nit,seconds=time.perf_counter()-start)
 if res.success:out.update(x=res.x,objective=res.fun,eq_inf=np.max(abs(eq@res.x-b)),ub_violation=max(0,np.max(U@res.x-ub)),duals_eq=res.eqlin.marginals,duals_ub=res.ineqlin.marginals)
 return out
def tangent(st,r,db,query,ind=False):
 _,_,w,v,_,_,core,_=db;row=r['rows'][0];f=row['features'][0];fset=row['features'];inds=sorted(set(p['index'] for p in fset));cols=1+len(inds) if r['typ']=='W3' else len(f['axes']);N=24+cols;ii=a(w['inverse_map'])[:6];base=a([x['row'] for x in core['rows'] if x['kind']=='等式' and not x['key'].startswith('WA-R/')]);ob=core['obj'][1];pt=a(f['p_mm'])/1000;O=a(row['origin_mm'])/1000;J=a(ob['V']['A'])-skew(pt-O)@a(ob['om']);pas=np.column_stack([np.cross(a(k['unit']),pt-a(k['origin_mm'])/1000) for k in f['axes']]);G=np.pad(base,((0,0),(0,cols)));jrows=[];prows=[]
 for ff in fset:
  pp=a(ff['p_mm'])/1000;jr=a(ob['V']['A'])-skew(pp-O)@a(ob['om']);pr=np.zeros((3,cols))
  for z,kk in enumerate(ff['axes']):
   col=1+inds.index(ff['index']) if z==1 and r['typ']=='W3' else z;pr[:,col]=np.cross(a(kk['unit']),pp-a(kk['origin_mm'])/1000)
  jrows.extend(jr);prows.extend(pr)
 J=a(jrows);pas=a(prows);G=np.vstack((G,np.c_[J,pas]));gb=np.zeros(len(G));met={k:np.pad(a(x),(0,cols)) for k,x in core['met'].items()};u=np.pad(ii,((0,0),(0,cols)));M=np.pad(a(core['M']),((0,0),(0,cols)));cap=a(w['input_caps'])
 # Retain all frozen six caps and give additional shape motion no new budget: admissible 12 rate vectors must be representable with the archived six-command resource box. A coupled actuator image ensures extra shape freedom is not free.
 # Introduce second six-vector as certificate for actuator image. In addition preserve residual direction for all unobservable ankle coefficients: main contact edges force both CPE rolls zero at this horizontal posture.
 N+=6;pad=lambda x:np.pad(x,((0,0),(0,6))) if np.ndim(x)==2 else np.pad(x,(0,6))
 G=np.vstack((pad(G),np.c_[M,-a(w['actuator_coeff_rad'])]));gb=np.r_[gb,np.zeros(12)];met={k:pad(x) for k,x in met.items()};u=pad(u);G=np.vstack((G,met['a']));gb=np.r_[gb,1.];bounds=[(None,None)]*(N-6)+[(-k,k) for k in cap];bounds[21]=(0,0);bounds[23]=(0,0)
 U=list(np.r_[u,-u]);ub=list(np.r_[cap,cap]);rho=float(w['b_fixed'][0]+(w['b_fixed'][1]-w['b_fixed'][0])/2)
 # shared target nominal from original source; exact central value via archived F witness if available
 witness=db[0];rho=db[-1].get('rho',rho)
 if query=='F':G=np.vstack((G,met['b']));gb=np.r_[gb,rho]
 if query in ['F','Ymax','Ymin']:
  U.extend([-met['rB'],-met['rL'],met['roll'],-met['roll']]);ub.extend([-.6,-.6,.01,.01])
 if query=='Z':U.append(-met['b']);ub.append(0)
 if query.startswith('Y'):U.append(met['k']);ub.append(1.41512773730)
 c=met['k'] if query in ['F','Z'] else met['b']*(-1 if query=='Ymax' else 1)
 o=lp(st,r,'tangent',query,c,G,gb,a(U),a(ub),bounds,ind)
 if 'x' in o:
  x=o['x'];o.update(metrics={k:y@x for k,y in met.items()},six_inputs=u@x,axes12_rad_per_mm=M@x[:-6],WM_rates=x[[20,22]],passive_rates=x[24:24+cols],contact_velocity=J@x[:24]+pas@x[24:24+cols],whole_sole_z_m=[a(k['S'])[2]@x[:24] for k in core['obj']],common_resource_witness=x[-6:],inherited_input_limitation='conservative reachable actuator image, any excluded free shape outside this image is unresolved; numerical feasible sample, no full-domain minimum',passive_rate_general='returned representative plus kernel of Ap; homogeneous ball spin or zero trail gauge produces same material velocity',independent_circular_error='Q1 matrix source error bounds for old coordinates do not certify new geometric parameters throughout domain')
 return plain(o)

