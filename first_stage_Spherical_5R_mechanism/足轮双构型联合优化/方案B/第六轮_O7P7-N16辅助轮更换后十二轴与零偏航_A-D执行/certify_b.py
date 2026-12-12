"""Saved B4 observation quotient and algebraic witnesses for C/D."""
from physical import *
def chart(d,m,model,slot):
    # H+U+O bounds the informative quotient. An invisible vector must
    # be verified against task and rim projection before it can be removed.
    J=A(d['kernel'])
    F=np.vstack((A(d['ports']),A(d['hub']),A(d['obs'])/100.))
    with m.op('svd',model,slot):
        _,s,v=np.linalg.svd(F@J,full_matrices=True)
    r=int(sum(s>1e-9))
    gone=J@v[r:].T
    t=np.vstack((A(d['task']),A(d['rim'])))
    assert mmax(t@gone)<1e-9
    K=J@v[:r].T
    return dump(dict(K=K,removed_invisible_representatives=gone,observable_singular=s,
              b_true_by_singular=None, min_singular=float(s[r-1]),input_task_invariant_error=mmax(t@gone),
              invariant_proof='WA-L空轮相位自由且未参与；W2球地自由自旋沿触点半径，球心与接触速度不变。其余零空间在14端口和六观测中均可读。'))
def main():
    m=Meter('B')
    with m.package('B4已开工槽补存无任务自由自转商空间'):
        for model in ['W0','W1','W2']:
            p=O/f'B_{model}_物理矩阵.json'
            m.emit('cache',path=str(p),source=sha(p.read_bytes()))
            d=load(p)
            c=chart(d,m,model,'B4')
            save(f'B_{model}_观测商与提升.json',c)
if __name__=='__main__':main()
