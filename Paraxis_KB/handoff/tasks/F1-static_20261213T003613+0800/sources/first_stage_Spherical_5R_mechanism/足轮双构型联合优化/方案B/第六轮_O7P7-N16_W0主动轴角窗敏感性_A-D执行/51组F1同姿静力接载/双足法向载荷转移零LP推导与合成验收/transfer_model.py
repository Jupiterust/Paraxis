"""Two-foot normal restriction. Only synthetic fixtures can create force vectors here."""
from dataclasses import dataclass
from pathlib import Path
from hashlib import sha256
import json
import os

import numpy as np

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
CZ=ARCH/"C-Z固定三列同键算术补正"
CP=ARCH/"C-P原预留槽正载查询"
REVIEWED=ARCH/"C-Z法向化简补正验收"
FROWS=np.array([2,3,4])
ZROWS=np.array([0,1,5])
VARIABLES=4321
WORK_TOL=1.e-7


def fp(path):
    data=path.read_bytes()
    return dict(bytes=len(data),sha256=sha256(data).hexdigest().upper())


def obj(path):
    return json.loads(path.read_bytes())


def save(name,data):
    path=HERE/name
    stage=path.with_suffix(path.suffix+".writing")
    if path.exists():
        raise FileExistsError(path)
    text=json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.tolist())+"\n"
    with stage.open("x",encoding="utf8",newline="\n") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    stage.replace(path)
    return fp(path)["sha256"]


@dataclass(frozen=True)
class NormalRestriction:
    columns: np.ndarray
    retained_rows: np.ndarray
    dropped_rows: np.ndarray
    eq: np.ndarray
    rhs: np.ndarray
    ub: object
    ub_rhs: np.ndarray
    c: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    singular_values_scaled: np.ndarray
    synthetic: bool

    def embed_synthetic(self,z):
        if not self.synthetic:
            raise PermissionError("F1 vector generation is outside the current authorization")
        y=np.asarray(z,dtype=float)
        if y.shape!=self.columns.shape or not np.all(np.isfinite(y)):
            raise ValueError("invalid reduced synthetic vector")
        vector=np.zeros(VARIABLES)
        vector[self.columns]=y
        return vector


def select(eq,rhs,ub,right,c,lo,hi,side,area,points,*,synthetic=False):
    assert eq.shape==(6,VARIABLES) and ub.shape==(11553,VARIABLES)
    assert np.array_equal(side,np.repeat([0,1],720)) and np.all(area>=0.)
    ids=np.flatnonzero(area>0.)
    assert tuple(np.bincount(side[ids]))==(696,696)
    assert np.ptp(points[ids,2])==0.
    left=ids[side[ids]==0]
    right_ids=ids[side[ids]==1]
    cols=np.r_[3*ids+2,VARIABLES-1]
    assert np.all(lo[cols]>=0.) and np.all(np.isfinite(hi[cols]))
    assert np.all(eq[np.ix_(ZROWS,cols)]==0.) and np.all(rhs[ZROWS]==0.)
    eliminated_cells=np.flatnonzero(area==0.)
    fixed=(3*eliminated_cells[:,None]+np.arange(3)).ravel()
    assert np.all(lo[fixed]==0.) and np.all(hi[fixed]==0.)
    B=eq[np.ix_(FROWS,cols)]
    sv=np.linalg.svd(B[:,:-1]*np.array([1.,10.,10.])[:,None],compute_uv=False)
    assert sv[-1]>1.e-4
    U=ub[:,cols].tocsr(copy=True)
    U.eliminate_zeros()
    # Automatic rows proven here in the absolute nonnegative force variables.
    # An affine shift to left increments must not be used for this sign test.
    drop_mask=(np.asarray((U>0).sum(axis=1)).ravel()==0)&(right>=0.)
    keep=np.flatnonzero(~drop_mask)
    drop=np.flatnonzero(drop_mask)
    assert len(keep)==33 and len(drop)==11520
    assert np.array_equal(keep,np.arange(11520,11553))
    assert np.array_equal(c[cols],np.r_[np.zeros(len(left)),-np.ones(len(right_ids)),0.])
    assert np.array_equal(U[-1].toarray()[0],-c[cols])
    return NormalRestriction(cols,keep,drop,B,rhs[FROWS],U[keep],right[keep],
                             c[cols],lo[cols],hi[cols],sv,synthetic)


def full_checks(lp,vector,lo,hi,band):
    A=lp["Aub"]
    rhs=lp["bub"]
    eps=32*np.finfo(float).eps
    residual=lp["Aeq"]@vector-lp["b"]
    nominal=A@vector-rhs
    guards=abs(A)@band+eps*(abs(A)@abs(vector)+abs(rhs))
    bound_guard=band+eps*abs(vector)
    fixed=(lo==0.)&(hi==0.)
    bound_guard[fixed]=0.
    lower_slack=vector-lo-bound_guard
    upper_slack=hi-vector-bound_guard
    rows=nominal+guards
    finite_eq=bool(np.all(abs(residual)<=np.r_[[1.e-5]*3,[1.e-6]*3]))
    zeros=bool(np.all(vector[fixed]==0.) and np.all(band[fixed]==0.))
    maxrows=float(max(0.,max(rows)))
    maxbounds=float(max(0.,max(-lower_slack),max(-upper_slack)))
    return dict(eq_residual=residual,finite_eq=finite_eq,strict_zero= zeros,
         guarded_inequality_excess=maxrows,guarded_variable_excess=maxbounds,
         original_inequality_count=len(rows),original_variable_count=len(vector),
         accepted=finite_eq and zeros and max(maxrows,maxbounds)<=WORK_TOL)


def checked_manifest(folder,manifest_digest):
    manifest=folder/"交付指纹.json"
    assert fp(manifest)["sha256"]==manifest_digest
    marks={str(manifest):fp(manifest)}
    for name,card in obj(manifest).items():
        path=folder/name
        assert fp(path)==card,path
        marks[str(path)]=card
    return marks