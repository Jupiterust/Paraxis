"""Geometry shared by Stage B fixed-path and historical-candidate checks."""

from contextlib import contextmanager
from dataclasses import replace

import numpy as np

import paraxis_audit_paths as audit3
import paraxis_round4_lateral as lat
import paraxis_round4_support as support
import paraxis_round5_loads as prior


UP=np.array([0.,0.,1.])
BASE=lat.D


def rod_mass(design):
    return np.dot([.52,.52,.40,.48],design.lengths)


def mass_scenario(design, fixed_total=True):
    mass=15. if fixed_total else 15.+2*(rod_mass(design)-rod_mass(BASE))
    return replace(prior.SC,mass=mass)


def tyre(centers,normal,radius,width=0.):
    """Select supporting point for an ideal finite cylinder, midpoint at zero camber."""
    centers=np.asarray(centers)
    normal=np.asarray(normal)
    z=normal[...,2]
    projected=UP-z[...,None]*normal
    length=np.linalg.norm(projected,axis=-1)
    if np.any(length<1.e-9):
        raise ValueError('axle vertical, disk support set requires separate handling')
    offset=np.where(abs(z)>1.e-11,np.sign(z)*width/2,0.)
    return centers-radius*projected/length[...,None]-offset[...,None]*normal


@contextmanager
def historical_geometry(design):
    # Local process only. Original source and artifacts are never changed.
    before=lat.D
    lat.D=design
    try:
        yield
    finally:
        lat.D=before


def geometry(design,x,scenario,feet=None,mark_only=False):
    with historical_geometry(design):
        g=lat.geometry(x,scenario,feet)
    pts=g['points']
    n=g['norm']
    w=tyre(pts[...,4,:],n,design.radius,.028)
    a=tyre(pts[...,5,:],n,design.aux_radius,.022)
    g['thin_w']=g['w']
    g['point_a']=g['a']
    g['w']=w
    g['a']=a
    g['error'][:,2]=np.min(np.column_stack((w[...,2],a[...,2],pts[...,:3,2].min(axis=-1)-.007)),axis=1)
    with historical_geometry(design):
        gaps=audit3.distance_components(design,g['q'])
    dp=audit3.PROJECTED_3D.index('mainwheel_DP')
    g['wheel_dp_mark_m']=gaps[...,dp].min(axis=1)
    if mark_only:
        # Retain the union of other proxy rules used for the anchored and
        # three-dimensional historical checks, relaxing only main tyre/DP.
        g['error'][:,3]=np.delete(gaps,dp,axis=-1).min(axis=(1,2))
    return g


def state(design,g,scenario):
    with historical_geometry(design):
        return support.static_state(g,scenario)


def leg_frame(g):
    x=g['points'][0,:,3]-g['points'][0,:,0]
    x/=np.linalg.norm(x,axis=-1,keepdims=True)
    y=-g['norm'][0]
    return np.stack((x,y,np.cross(x,y)),axis=-1)


def single_torque(st,mass,side=1):
    load=np.array([0.,0.,mass*9.81])
    torque=-st['gravity'].copy()
    M=np.cross(st['cg']-st['feet'][side],load)
    lower=st['J'][side,3].T@load+st['AA'][side].T@M
    torque[side]-=st['dec'][side]@lower
    return torque.flatten(),M
