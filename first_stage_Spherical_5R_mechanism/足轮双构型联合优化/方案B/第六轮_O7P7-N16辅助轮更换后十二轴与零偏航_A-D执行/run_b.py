from physical import *
import sys
def mx(a):return float(np.max(abs(a),initial=0))
def wb(s,d):
    o=s['old']; B=A(o['closed_basis']); U=A(o['inverse_map'])[:6]
    vv=A(o['rank']['forward_basis_with_air_free_rotor'] if 'forward_basis_with_air_free_rotor' in o['rank'] else o['forward_basis_with_air_free_rotor'])
    errors={}
    errors['input']=mx(d['obs']@B-np.eye(6))
    errors['eq']=mx(d['eq']@vv)
    errors['motor']=mx(d['ports']@B-A(o['actuator_coeff_rad']))
    for i,k in enumerate(('a','b','rB','rL','k','roll')):
        errors[k]=mx(d['task'][i]@B-A(o['metric_coeff'][k]))
    # Use archived W0 symbolic bound and same old K012 resource domain.
    b11=s['b11']
    needed=['a','b','rB','rL','k','roll']
    assert all(errors[k]<1e-9 for k in [*needed,'eq','input','motor']),errors
    assert b11['yaw_nonpositive_implies_collective_b_upper']<-1.318725
    q=next(v for v in s['b02'] if v['case']['id']=='B02' and v['domain']=='D2')
    w=A(q['nominal_witness_u']);x=B@w;t=d['task']@x
    assert abs(t[0]-1)<1e-10 and max(abs(A(o['b_fixed'])-t[1]))<2e-6
    assert min(t[2:4])>=.5999999 and abs(t[5])<=.010000001
    card=dict(errors=errors,old_b11_bound=b11['yaw_nonpositive_implies_collective_b_upper'],old_b11_proof=b11['closure'],
              old_F_interval=q['range'],old_F_values=t,old_F_witness=x,active_scope='原W0六观测资源、原K012；新共同域需单独求证')
    save('B_W0旧域回归.json',dump(card))

def execute():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter('B')
    with m.package('逐型完整物理组装及W0关口'):
        with m.op('read',None,'从A已登记输入缓存回读'):
            s=sources(m)
        models=[]
        for model in ['W0','W1','W2','W3']:
            with m.op('assembly',model,'B1'):
                p=physical(s,0);d=assemble(s,p,model)
            if 'blocker' in d:
                save('B_W3具名接触端点失配.json',d['blocker'])
                models.append(dict(model=model,status='未决：名义母线材料端点源键失配'))
                break
            with m.op('assembly',model,'B2'):
                q=physical(s,1);dj=assemble(s,q,model)
                same={k:mx(d[k]-dj[k]) for k in ['eq','rim','ports','hub','obs','task']}
                assert max(same.values())<1e-10,same
            with m.op('assembly',model,'B3'):
                sc=np.r_[[.1]*3,[1.]*(d['eq'].shape[1]-3)]
                rs=np.r_[[1. if '角' in k or '相容' in k else .1 for k in d['ek']]]
                D=d['eq']*sc/rs[:,None]
                with m.op('svd',model,'B3'):
                    _,ss,vt=np.linalg.svd(D,full_matrices=True)
                rank=int(sum(ss>1e-9)); kern=sc[:,None]*vt[rank:].T
                with m.op('svd',model,'B3'):
                    _,su,vu=np.linalg.svd(np.vstack((D,d['ports']*sc)),full_matrices=True)
                ru=int(sum(su>1e-9)); ku=sc[:,None]*vu[ru:].T
                with m.op('svd',model,'B3'):
                    _,sh,vh=np.linalg.svd(np.vstack((D,d['ports']*sc,d['hub']*sc)),full_matrices=True)
                rh=int(sum(sh>1e-9)); kh=sc[:,None]*vh[rh:].T
                nil=[mx(d['task']@a) for a in [ku,kh]]
                assert mx(d['eq']@kern)<1e-10
                if model=='W0':assert rank==17
            with m.op('assembly',model,'B4'):
                if model=='W0':wb(s,d)
                d.update(geom=dump(p['legs']),branch='名义接触',scale=sc,row_scale=rs,
                    rank=rank,sv=ss,kernel=kern,nominal_fibre_U_task= d['task']@ku,
                    nominal_fibre_UH_task=d['task']@kh,nominal_ranks=[ru,rh],nominal_control_residuals=nil,
                    independent_discrepancy=same,axis_cards=p['cards'],
                    source_refs={n:s['reg'][n]['sha256'] for n in ['P0_02_关节安装面与质量.json','B_冻结种子杆长与分支.csv','B_唯一端点四项改善与滚动.json','G_endpoint.json']},
                    grade='物理行与名义核。严格秩/端口纤维须由相应有界证书补充。')
                save(f'B_{model}_物理矩阵.json',dump(d))
                models.append(dict(model=model,status='名义组装通过',rank=rank,dim=len(sc),sv_gap=ss[rank-1],control=nil))
        save('B_物理组装与覆盖.json',models)
        print(models)

if __name__=='__main__':execute()
