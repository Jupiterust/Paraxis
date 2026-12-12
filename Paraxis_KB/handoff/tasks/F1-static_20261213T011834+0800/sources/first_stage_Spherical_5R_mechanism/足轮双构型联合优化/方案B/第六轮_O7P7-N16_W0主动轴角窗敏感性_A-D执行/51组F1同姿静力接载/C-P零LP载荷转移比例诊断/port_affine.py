"""Fixed-pose differential of the archived N16 force path, in six wrench coordinates."""
import numpy as np


def cross(v,matrix):
    return np.cross(v,matrix.T).T


def derivative(foot,side,df):
    g,k,q,R=(foot[x] for x in ("g","k","q","R"))
    dfF=np.c_[R.T,np.zeros((3,3))]
    dfM=np.c_[np.zeros((3,3)),R.T]
    Ry=df.ry(-q[0])
    Eroll=Ry@df.EX
    shift=Ry@df.Z
    ext=np.stack((-dfM[1],-(1-2*side)*Eroll@(dfM-cross(shift,dfF))))
    V,U=df.physical_coords(q,g,k["theta_rad"])
    n=(V-U)/np.linalg.norm(V-U,axis=1,keepdims=True)
    J=np.stack((-np.cross(V,n)@df.EY,-(1-2*side)*np.cross(V-shift,n)@Eroll),axis=1)
    # This is a 2x2 rigid load-map derivation, not a new pose or load solve.
    gain=-np.linalg.inv(J.T)@ext
    rodU=-n[:,:,None]*gain[:,None,:]
    rodV=-rodU
    momentO=np.array([cross(u-o,f) for u,o,f in zip(U,g["o"],rodU)])
    forceF=rodU.sum(axis=0)
    momentF=(momentO+np.array([cross(o-g["F"],f) for o,f in zip(g["o"],rodU)])).sum(axis=0)
    forceE=dfF+rodV.sum(axis=0)
    momentE=dfM+np.array([cross(v,f) for v,f in zip(V,rodV)]).sum(axis=0)
    F_closure=forceE+forceF-dfF
    M_closure=momentE+momentF+cross(g["F"],forceF)-dfM
    roll_moment=momentE-cross(shift,forceE)
    tau=[]
    supports=[]
    residuals={}
    pieces={
        "O_on_support":np.concatenate((rodU,momentO),axis=1),
        "F_on_CPE":np.r_[forceF,momentF],"E_on_CPE":np.r_[forceE,momentE],
        "rod_force_on_rod_U":-rodU,"rod_force_on_rod_V":-rodV,
        "roll_S_on_I":np.r_[forceE,roll_moment],"rod_pressure_N":gain,
        "yaw_on_CPE_Nm":(R.T@foot["yaw_axis_world"])@momentE}
    for j,(a,f,m) in enumerate(zip(g["physical_outward"],rodU,momentO)):
        axial=a@f
        far=(cross(a,m)+.012*(f-a[:,None]*axial))/.018
        near=-f-far
        hold=-a[:,None]*(a@m)
        tau.append(a@hold)
        supports.append(dict(near=near,far=far,axial_N=axial,output_holding_Nm=hold))
        residuals[f"support_{j}_force"]=f+near+far
        residuals[f"support_{j}_moment"]=m+cross(.012*a,near)+cross(.030*a,far)+hold
    tau=np.asarray(tau)
    pieces.update(tau=tau)
    for j in range(2):
        pieces.update({f"support_{j}_{k}":v for k,v in supports[j].items()})
    residuals.update(rod_force=(-rodU-rodV),rod_moment=np.array([cross(V[j]-U[j],-rodV[j]) for j in range(2)]),
        assembly_force=F_closure,assembly_moment=M_closure,passive_Roll=Eroll@roll_moment,passive_Pitch=momentE[1])
    scales=dict(rod_transmission_inverse_inf=float(np.linalg.norm(np.linalg.inv(J.T),np.inf)),
          transform_inf=float(np.linalg.norm(R.T,np.inf)),max_length_m=float(max(np.linalg.norm(x)
            for x in np.r_[U,V,g["o"],g["F"][None,:],shift[None,:]])))
    return pieces,residuals,tau,scales