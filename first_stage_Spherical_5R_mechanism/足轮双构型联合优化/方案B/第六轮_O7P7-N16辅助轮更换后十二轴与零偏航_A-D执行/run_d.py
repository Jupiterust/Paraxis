"""Independent physical-row path, then alternate backend on signed slots."""
from physical import *
from certify_b import chart
from run_c import request,one
import sys
def main():
    sys.stdout.reconfigure(encoding='utf8'); m=Meter('D')
    with m.package('按同型独立重组及内点复核'):
        with m.op('read',None,'冻结原物理源缓存'):
            s=sources(m)
        qs=load(O/'C_逐槽结果及原向量索引.json')
        out=[]
        for model in ['W0','W1','W2']:
            with m.op('assembly',model,'D_geom'):
                g=physical(s,1)
                d=assemble(s,g,model)
                sc=np.r_[[.1]*3,[1.]*(d['eq'].shape[1]-3)]
                rs=A([1. if '角' in k or '相容' in k else .1 for k in d['ek']])
                D=d['eq']*sc/rs[:,None]
                with m.op('svd',model,'D_geom'):
                    _,ss,vt=np.linalg.svd(D,full_matrices=True)
                n=int(sum(ss>1e-9))
                d['kernel']=sc[:,None]*vt[n:].T
                d['kern_sigma_min']=float(ss[n-1])
                z=chart(d,m,model,'D_geom')
            with m.op('assembly',model,'D_task'):
                orig=load(O/f'B_{model}_物理矩阵.json')
                diff={a:mmax(A(orig[a])-d[a]) for a in ('eq','ports','hub','task','obs','rim')}
                assert max(diff.values())<1e-10
                ck=[]
                for r in qs:
                    if r['model']!=model or not r['witness']:continue
                    for k in ('primal','second'):
                        y=r['witness'][k]
                        if y is None:continue
                        v=A(y['physical_24_plus'])
                        assert mmax(d['eq']@v)<1e-8
                        dv=mmax(d['ports']@v-y['port_12'])
                        assert dv<1e-8
                        ck.append([r['slot'],k,dv,mmax(d['task']@v-y['task'])])
                save(f'D_{model}_独立任务与速度核验.json',dump(dict(diff=diff,all_raw_vectors_rechecked=ck,
                     K=z['K'],rank=n,sv=ss,physical_rows={k:d[k] for k in ('eq','ek','ports','hub','task','obs','rim')})))
            for dslot,cslot in enumerate([1,3,4,7],1):
                src=next(q for q in qs if q['model']==model and q['slot']==cslot)
                if dslot==4:
                    # Use the analytical U+H uniqueness proof, but U
                    # alone still needs the planned fibre comparison.
                    p=next(q for q in qs if q['model']==model and q['slot']==src['anchor_source_slot'])
                    anchor=p['witness']['resource_anchor']
                    sw=src['witness']['objective']
                    if model!='W0' and sw>=-1e-8:continue
                else:anchor=None
                req=request(d,z,cslot,anchor,method='highs-ipm',reverse=True)
                r=one(m,model,'D',dslot,req,d,z)
                r['C_query']=cslot
                out.append(r)
                print(model,dslot,r['status'],None if not r['witness'] else r['witness']['objective'],flush=True)
        save('D_逐槽复核及原向量索引.json',out)
if __name__=='__main__':main()
