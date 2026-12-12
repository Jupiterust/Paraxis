"""Signed LP slots only, on the persisted physical chart."""
from supervise import *
import sys
import numpy as np
def A(x):return np.asarray(x,dtype=float)
def mx(a):return float(np.max(np.abs(a),initial=0))
CAP=A([2,2,.01,.002,.002,.05])
RHO=2.7166487106598143

def request(d,k,slot,anchor=None,method='highs-ds',reverse=False):
    K=A(k['K'])
    obs=A(d['obs'])@K
    U=np.vstack((d['ports'],d['hub']))@K
    T=A(d['task'])@K
    N=len(K[0])
    if slot in (7,8):
        H=U[:12 if slot==7 else 14]
        AV=np.vstack((U,-U,obs,-obs)); bv=np.r_[[.05]*28,CAP,CAP]
        c=np.r_[-T[4],T[4]]
        Ab=np.block([[AV,np.zeros_like(AV)],[np.zeros_like(AV),AV]])
        E=np.block([[H,np.zeros_like(H)],[np.zeros_like(H),H]])
        f=np.tile(anchor[:len(H)],2); bb=np.tile(bv,2)
        B=[(None,None)]*(2*N)
    else:
        cap=.01 if slot==6 else .05
        Ab=np.vstack((U,-U,obs,-obs,-T[1]))
        bb=np.r_[[cap]*28,CAP,CAP,0.]
        E=[T[0]]
        f=[1.]
        c=np.zeros(N)
        B=[(None,None)]*N
        if slot in (1,5,6):E.append(T[4]);f.append(0.)
        if slot==2:E.append(T[6]);f.append(0.)
        if slot in (3,4):c=T[4].copy()
        if slot==4:
            E.append(T[1]);f.append(RHO)
            Ab=np.vstack((Ab,-T[2],-T[3],T[5],-T[5]))
            bb=np.r_[bb,-.60,-.60,.010,.010]
        E=A(E)
        if slot in (1,2,6):
            # Maximize a shared fractional slack in the original resource
            # rows of this feasibility query. A positive slack provides
            # a vehicle to verify equality correction; no extra LP.
            st=np.r_[[cap]*28,CAP,CAP,1.]
            Ab=np.column_stack((Ab,st)); E=np.column_stack((E,np.zeros(len(E))))
            c=np.r_[c,-1.]; B.append((0,1))
        if slot==5:
            Ab=np.column_stack((Ab,np.r_[[-.010]*28,[0.]*(len(Ab)-28)]))
            bb[:28]=0.
            E=np.column_stack((E,np.zeros(len(E))));c=np.r_[c,1.];B.append((0,None))
    nr=len(c)
    perm=np.arange(nr-1,-1,-1) if reverse else np.arange(nr)
    nx=list(map(int,perm))
    return dict(c=A(c)[perm].tolist(),A=Ab[:,perm].tolist(),b=A(bb).tolist(),E=E[:,perm].tolist(),
          f=A(f).tolist(),bounds=[B[j] for j in perm],method=method,permutation=nx,n_y=N,query=slot)

def get_witness(req,raw,d,z):
    if not raw['success']:return None
    A1,B,E,F,C=map(A,(req['A'],req['b'],req['E'],req['f'],req['c']))
    x=A(raw['x'])
    lm=A(raw['ineq_marg']);em=A(raw['eq_marg']);lo=A(raw['lower_marg']);hi=A(raw['upper_marg'])
    bias=E.T@em+A1.T@lm+lo+hi
    n=req['n_y'];size=n if req['query']<7 else 2*n
    can=np.empty(len(x));can[req['permutation']]=x
    K=A(z['K'])
    axis_names=[f'{s}_M{i}' for s in 'LR' for i in range(1,5)]+[f'{s}_N16_{i}' for s in 'LR' for i in (1,2)]
    def one(y):
        v=K@y
        t=A(d['task'])@v
        return dict(physical_24_plus=v.tolist(),six_observed=(A(d['obs'])@v).tolist(),
            k_deg_per_mm=t[4],task=t.tolist(),axis_names=axis_names,port_12=(A(d['ports'])@v).tolist(),
            hubs=(A(d['hub'])@v).tolist(),passives=dict(names=d['passive'],speed=v[23:].tolist()),
            contact_velocity_residual=mx(A(d['eq'])@v),rim_rates=(A(d['rim'])@v).tolist())
    p=one(can[:n])
    q=one(can[n:2*n]) if size==2*n else None
    mu=float(B@lm+F@em)
    Ybound=float(np.linalg.norm(np.r_[[.05]*14,CAP/100])/z['min_singular'])
    resid=C-bias
    rev=np.empty(len(x));rev[req['permutation']]=resid
    positive_violation=float(np.max(lm,initial=0.))
    # Marginals are returned with the exact signed constraint. For the
    # signed t=5 C3/C4/copy queries this provides a numerical lower bound
    # for the persisted model, with stationarity gap bounded on the
    # recorded norm of the observable coordinates. Geometry uncertainty
    # and rho source allowance are registered separately.
    dual_corr=Ybound*float(np.linalg.norm(rev[:n]))
    if q is not None:dual_corr+=Ybound*float(np.linalg.norm(rev[n:2*n]))
    residuals=dict(eq=mx(E@x-F),ineq=max(0.,float(np.max(A1@x-B))),stationary=mx(resid),
                   complementarity=mx(lm*(A1@x-B)),positive_dual_inequality=positive_violation)
    rec=dict(primal=p,second=q,objective=float(C@x),residuals=residuals,
        normalized_coordinate_bound=Ybound,dual_nominal=mu,dual_stationarity_loss=dual_corr,
        nominal_dual_lower=mu-dual_corr if req['query'] in (3,4,7,8) and positive_violation<=0 else None,
        signed_rho_sensitivity=abs(float(em[1])) if req['query']==4 else None,
        extra=float(can[-1]) if len(can)>size else None,resource_anchor=p['port_12']+p['hubs'],
        evidence='名义归档矩阵回代。几何、严格零校正及跨模型误差由最后证据等级单列。')
    return rec

def one(m,model,prefix,slot,req,d,z):
    stem=f'{prefix}_{model}_{slot}'
    inp=O/(stem+'_矩阵.json')
    save(inp.name,req)
    out=stem+'_原双向量.json'
    with m.op('lp',model,f'{prefix}{slot}',sha(inp.read_bytes())):
        launched=child(m,O/'lp_worker.py',[str(inp),out])
        if launched.get('timeout'):
            raw=dict(success=False,status=-25,message='监督超时并退出',supervision=launched)
        else:
            assert launched['code']==0,launched
            raw=load(O/out)
        w=get_witness(req,raw,d,z)
    return dict(model=model,slot=slot,prefix=prefix,status=raw['status'],text=raw['message'],witness=w)

def run():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter('C')
    with m.package('原三类具名模型各8槽，先新W0'):
        rows=[]
        for mod in ['W0','W1','W2']:
            d=load(O/f'B_{mod}_物理矩阵.json'); z=load(O/f'B_{mod}_观测商与提升.json')
            anchor=None; cand={}
            for slot in range(1,9):
                if slot==7:
                    pick=next((cand[i] for i in (1,3,4) if cand[i]['witness']),None)
                    if pick is not None:anchor=pick['witness']['resource_anchor']
                if slot>=7 and anchor is None:
                    r=dict(model=mod,slot=slot,status=None,text='无合规锚点，封存',witness=None)
                else:
                    req=request(d,z,slot,anchor)
                    r=one(m,mod,'C',slot,req,d,z)
                    if slot>=7:r['anchor_source_slot']=pick['slot']
                cand[slot]=r;rows.append(r)
                w=r['witness'];print(mod,slot,r['status'],None if not w else (w['objective'],w['primal']['task'],w['extra']),flush=True)
        save('C_逐槽结果及原向量索引.json',rows)
if __name__=='__main__':run()
