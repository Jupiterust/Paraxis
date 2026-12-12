"""Inactive adapter prepared for review.

Tests use synthetic fake modules. A production entry must register the
real pose in a separately approved supervisor; this adapter has no real
launch command and Slot.start refuses non-empty operation.
"""
from contextlib import contextmanager
import math

import numpy as np

from analytic_state import Design, near, static_state as build_analytic
from bottom_meter import Denied, sha_bytes


def distance_components_from_points(design, world, hip):
    """Exact same 13 distances, using rigid invariance and cached points."""
    c, d, p, e, w, a = np.moveaxis(np.asarray(world) - np.asarray(hip)[..., None, :], -2, 0)
    def norm(v):
        return np.linalg.norm(v, axis=-1)

    def segment(target, lo, hi):
        delta = hi - lo
        p = np.sum((target - lo) * delta, axis=-1)
        t = np.clip(p / np.maximum(np.sum(delta * delta, axis=-1), 1e-10), 0., 1.)
        return norm(target - lo - t[..., None] * delta)

    O = np.zeros_like(c)
    near_C = c * .084562 / design.lengths[0]
    near_D = d * .084562 / design.lengths[1]
    r, ra = design.radius, design.aux_radius
    return np.stack((
        segment(O, c, e)-.060, segment(O, d, p)-.060, segment(w, d, p)-r-.007,
        segment(w, near_C, c)-r-.007, segment(w, near_D, d)-r-.007,
        norm(w)-r-.053, norm(w-e)-r-.05, norm(a-w)-ra-r,
        segment(a, d, p)-ra-.007, norm(a)-ra-.053, segment(a, near_D, d)-ra-.007,
        norm(a-e)-ra-.05, segment(e, d, p)-.057), axis=-1)


def array_shape(q):
    return tuple(map(int, np.asarray(q).shape))


def target_fingerprint(body, feet, orientation, rest):
    parts = []
    for values, shape in zip((body, feet, orientation, rest), ((6,), (2,3), (2,3,3), (2,3,3))):
        a = np.asarray(values, dtype="<f8")
        if a.shape != shape or not np.isfinite(a).all():
            raise Denied("invalid frozen outer target")
        parts.append(a.tobytes(order="C"))
    return sha_bytes(b"W0-frozen-slot-v1\x00" + b"".join(parts))


class Adapter:
    """Guards the actual shared lower primitive, not only the outer entry."""
    def __init__(self, slot, contact, geo, differential, cpe, groups_deg, phase_rad,
                 body, feet, orientation, rest):
        self.slot = slot
        self.contact = contact
        self.geo = geo
        self.lat = geo.lat
        self.planar = self.lat.k
        self.audit = geo.audit3
        self.supp = geo.support
        self.differential = differential
        self.cpe = cpe
        self.groups_deg = groups_deg
        self.phase = phase_rad
        self.primitives = dict(lower=contact.leg_geometry, inverse=differential.inverse,
                               proxy=cpe.geometry, lat=self.lat.geometry,
                               tip_inverse=self.planar.inverse)
        self.frame_stage = None
        self.lower_authorized = False
        self.lower_seen = 0
        self.tip_inverse_seen = 0
        self.frames = 0
        self.last_frame = None
        self.last_design = None
        self.body = np.asarray(body,dtype=float).copy()
        self.footprints = np.asarray(feet,dtype=float).copy()
        self.expected_feet = self.footprints.copy()
        self.orientation = np.asarray(orientation,dtype=float).copy()
        self.rest = np.asarray(rest,dtype=float).copy()
        if target_fingerprint(self.body,self.footprints,self.orientation,self.rest) != self.slot.key_sha:
            raise Denied("frozen target does not match reserved physical key")
        self.selected_twist = None
        self.state_built = False
        if (self.body.shape != (6,) or self.footprints.shape != (2,3) or
                self.orientation.shape != (2,3,3) or self.rest.shape != (2,3,3)):
            raise Denied("invalid frozen outer target")
        for w in (self.orientation,self.rest):
            near(w @ w.transpose(0,2,1),np.broadcast_to(np.eye(3),w.shape),1e-11,"frozen frame")

    @contextmanager
    def installed(self):
        # Confirm alias identity immediately before any body evaluation.
        if hasattr(self.lat, "s") and self.lat.s.m is not self.contact:
            raise Denied("lower primitive not shared by lateral module")
        if hasattr(self.audit, "m") and self.audit.m is not self.contact:
            raise Denied("legacy proxy lower primitive not linked")
        patches = ((self.contact,"leg_geometry",self.lower),
                   (self.lat,"geometry",self.lateral),
                   (self.planar,"inverse",self.tip_inverse),
                   (self.geo,"geometry",self.geometry),
                   (self.geo,"state",self.state),
                   (self.audit,"distance_components",self.block_proxy),
                   (self.supp,"static_state",self.block_state),
                   (self.differential,"inverse",self.inverse),
                   (self.cpe,"geometry",self.part_proxy))
        before = [(m,n,getattr(m,n)) for m,n,_ in patches]
        try:
            for m,n,fn in patches:
                setattr(m,n,fn)
            yield self
        finally:
            for m,n,fn in reversed(before):
                setattr(m,n,fn)

    def block_state(self, *args, **kwargs):
        return self.slot.blocked("legacy_state","historical finite-difference state")

    def block_proxy(self, *args, **kwargs):
        return self.slot.blocked("legacy_proxy","historical pose-reevaluating proxy")

    def tip_inverse(self, params, targets):
        if (not self.lower_authorized or self.frame_stage is None or self.tip_inverse_seen
                or array_shape(params) != (2,10) or array_shape(targets) != (2,2)):
            return self.slot.blocked("unscoped_lower","unsupported planar inverse entry")
        self.tip_inverse_seen += 1
        with self.slot.reserve("planar_inverse",self.frame_stage):
            return self.primitives["tip_inverse"](params,targets)

    def lower(self, design, q):
        if not self.lower_authorized or self.frame_stage is None or self.lower_seen:
            return self.slot.blocked("unscoped_lower","outside single frozen bracket")
        if array_shape(q) != (1,2,2,2):
            return self.slot.blocked("unscoped_lower","batched or malformed bracket")
        self.lower_seen += 1
        with self.slot.reserve("lower_closed", self.frame_stage, {"q_shape": list(array_shape(q))}):
            return self.primitives["lower"](design,q)

    def lateral(self, x, scenario, feet=None):
        if self.frame_stage is None or self.lower_authorized:
            return self.slot.blocked("unscoped_lower","direct lateral or reentry")
        if np.asarray(x).shape not in ((7,),(1,7)) or np.asarray(feet).shape != (2,3):
            return self.slot.blocked("difference","multi-pose or unfrozen-foot evaluation")
        self.lower_authorized = True
        try:
            g = self.primitives["lat"](x, scenario, feet)
        finally:
            self.lower_authorized = False
        if self.lower_seen != 1 or self.tip_inverse_seen != 1:
            raise Denied("one bilateral lower construction was required")
        return g

    @staticmethod
    def frames_from_points(g):
        cpe = g["points"][0,:,3] - g["points"][0,:,0]
        cpe /= np.linalg.norm(cpe,axis=-1,keepdims=True)
        v = -g["norm"][0]
        return np.stack((cpe,v,np.cross(cpe,v)),axis=-1)

    def next_twist(self,g):
        axis = g["feet"][0] - g["hip"][0]
        axis /= np.linalg.norm(axis,axis=-1,keepdims=True)
        frame = self.frames_from_points(g) @ self.rest.transpose(0,2,1)
        a,b = self.orientation[:,:,0],frame[:,:,1]
        dot = lambda x,y: np.sum(x*y,axis=-1)
        c = dot(a,axis)*dot(b,axis)
        ca = dot(a,b)-c
        si = dot(a,np.cross(axis,b))
        amp = np.hypot(ca,si)
        if min(amp) <= 1e-10 or np.any(abs(c)>=amp):
            raise Denied("yaw harmonic branch unresolved")
        arg, off = np.arctan2(si,ca),np.arccos(-c/amp)
        candidates = (np.stack((arg+off,arg-off),axis=1)+np.pi)%(2*np.pi)-np.pi
        selected = [v[abs(v)<=.75+1e-9] for v in candidates]
        if any(len(v)!=1 for v in selected):
            raise Denied("yaw root not unique in old branch")
        return np.asarray([v[0] for v in selected])

    def advance_offset(self,g):
        m = self.orientation.transpose(0,2,1) @ self.frames_from_points(g) @ self.rest.transpose(0,2,1)
        near(m[:,0,1],np.zeros(2),1e-9,"locked yaw")
        roll = np.arctan2(m[:,2,1],m[:,1,1])
        d = .014
        offset = np.stack((np.zeros(2),d*np.sin(roll),d*(1-np.cos(roll))),axis=-1)
        self.expected_feet = self.footprints+np.einsum("lij,lj->li",self.orientation,offset)

    def geometry(self, design, x, scenario, feet=None, mark_only=False):
        if self.frame_stage is not None:
            return self.slot.blocked("difference","nested frame or extra probe")
        i = self.frames + 1
        if i <= 8:
            step = np.asarray(x).reshape(-1)
            expected = np.zeros(2) if i%2 else self.selected_twist
            if (step.shape != (7,) or expected is None or
                    not np.allclose(step[:5],self.body[:5],rtol=0.,atol=1e-13) or
                    abs(float(scenario.height)-self.body[5])>1e-13 or
                    not np.allclose(step[5:],expected,rtol=0.,atol=1e-12) or
                    not np.allclose(feet,self.expected_feet,rtol=0.,atol=1e-12)):
                return self.slot.blocked("difference","input outside frozen body or signed update")
        self.frames = i
        self.frame_stage = f"{(i-1)//2+1}/{'neutral' if i%2 else 'selected'}"
        self.lower_seen = 0
        self.tip_inverse_seen = 0
        try:
            with self.geo.historical_geometry(design):
                g = self.lat.geometry(x, scenario, feet)
            if not np.asarray(g["reg"]).all():
                raise Denied("frozen closure or spherical branch is irregular")
            p = g["points"]
            n = g["norm"]
            w = self.geo.tyre(p[...,4,:], n, design.radius,.028)
            a = self.geo.tyre(p[...,5,:], n, design.aux_radius,.022)
            g["thin_w"],g["point_a"] = g["w"],g["a"]
            g["w"],g["a"] = w,a
            g["error"][:,2] = np.min(np.column_stack((w[...,2],a[...,2],p[...,:3,2].min(axis=-1)-.007)),axis=1)
            with self.slot.reserve("proxy_from_points",self.frame_stage):
                gaps = distance_components_from_points(design,p,g["hip"])
            dp = self.audit.PROJECTED_3D.index("mainwheel_DP")
            g["wheel_dp_mark_m"] = gaps[...,dp].min(axis=1)
            if mark_only:
                g["error"][:,3] = np.delete(gaps,dp,axis=-1).min(axis=(1,2))
            if i%2:
                self.selected_twist = self.next_twist(g)
            else:
                self.advance_offset(g)
            self.last_frame,self.last_design = g,design
            return g
        finally:
            self.frame_stage = None

    def state(self, design, g, scenario):
        if g is not self.last_frame or design is not self.last_design or self.frames != 8:
            return self.slot.blocked("difference","state not from last permitted offset update")
        with self.slot.reserve("analytic_state","final offset update"):
            st = build_analytic(Design.from_archived(design),g,self.groups_deg,self.phase)
            self.state_built = True
            return st

    def _side(self, kind, side):
        if side not in ("L","R") or self.frames != 8 or not self.state_built:
            return self.slot.blocked("difference","N16 stage or side unresolved")
        return self.slot.reserve(kind,side)

    def inverse(self,g,q,*args,**kwargs):
        with self._side("n16_inverse",g.get("side")):
            return self.primitives["inverse"](g,q,*args,**kwargs)

    def part_proxy(self,g,f,k,peer,n=1025):
        if n!=1025:
            return self.slot.blocked("difference","proxy resolution differs from frozen grid")
        with self._side("n16_proxy",g.get("side")):
            return self.primitives["proxy"](g,f,k,peer,n=n)
