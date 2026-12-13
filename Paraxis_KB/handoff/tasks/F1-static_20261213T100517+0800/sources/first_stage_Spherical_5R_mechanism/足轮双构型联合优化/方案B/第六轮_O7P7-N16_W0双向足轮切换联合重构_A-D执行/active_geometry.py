"""Analytic active-ankle form of the frozen geometry entry."""
import numpy as np
from types import SimpleNamespace
from legacy import module
twist_trace=[]
def use_active_model(p3):
    c=p3.m.hp.u.c
    detail=c.d
    # This is the exact archived rigid rotation axis. The old implementation
    # recovered the Fourier coefficients via three evaluations. Use the
    # scalar Rodrigues identity here to avoid unused perturbed poses.
    def yaw(des,sc,body,targets,orientation):
        T=detail.m.geo.geometry(des,np.r_[body[:5],0.,0.],sc,targets,mark_only=True)
        if not T['reg'][0]:raise ValueError('frozen horizontal ankle geometry is irregular')
        H=T['hip'][0]; a=targets-H;a/=np.linalg.norm(a,axis=1)[:,None]
        frame=detail.frame_basis(T)[0];M=frame@detail.m.ankle.REST.transpose(0,2,1)
        left=orientation[:,:,0];right=M[:,:,1]
        dot=lambda x,y:np.sum(x*y,axis=-1)
        con=dot(left,a)*dot(right,a);co=dot(left,right)-con;si=dot(left,np.cross(a,right))
        amp=np.hypot(co,si)
        if np.any(amp<1e-10) or np.any(abs(con)>amp):raise ValueError('ankle yaw root unresolved')
        arg=np.arctan2(si,co);dd=np.arccos(-con/amp)
        cand=(np.stack((arg+dd,arg-dd),axis=1)+np.pi)%(2*np.pi)-np.pi
        out=[]
        for j in range(2):
            keep=cand[j,abs(cand[j])<=detail.ROLL_ANGLE+1e-9]
            if len(keep)!=1:raise ValueError('ankle root not unique in the archived signed chart')
            out.append(float(keep[0]))
        twist_trace.append(dict(values=out,candidates=cand.tolist(),harmonic_c=con.tolist(),
                             harmonic_cos=co.tolist(),harmonic_sin=si.tolist()))
        return np.asarray(out)
    detail.best_yaw_twists=yaw
    # The retired passive spring law is irrelevant to the active N16
    # kinematic chain. Only unused legacy pressure/spring fields get
    # neutral placeholders; the frozen masses and N16 chart are retained.
    def config(cfg):
        des,sc,feet=c.build(cfg)
        P=SimpleNamespace(stiffness=0.,rest=0.)
        return des,sc,feet,(P,P),np.zeros(2)
    def reference(chart,law):
        return np.zeros(2),np.zeros((2,4))
    c.case_setup=config
    detail.m.foot.reference=reference
    p3.m.hp.n.m.foot.reference=reference
