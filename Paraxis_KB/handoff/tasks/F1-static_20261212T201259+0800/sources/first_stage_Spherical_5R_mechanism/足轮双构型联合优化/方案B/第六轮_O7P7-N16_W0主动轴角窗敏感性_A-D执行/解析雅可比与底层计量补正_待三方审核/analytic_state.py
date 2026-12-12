"""Analytic lower-loop differential for an already constructed pose.

World inputs, q columns [phi_C, theta_C, phi_D, theta_D]. No call to a
position evaluator, and no import from any archived project module.
"""
import math
from dataclasses import dataclass

import numpy as np


class GeometryEvidenceError(ValueError):
    pass


@dataclass(frozen=True)
class Design:
    oc: float
    od: float
    ce: float
    dp: float
    fraction: float
    wheel_ratio: float
    caster: tuple[float, float]
    branch: float

    @classmethod
    def from_archived(cls, design):
        return cls(*map(float, design.lengths), float(design.row[4]),
                   float(design.wheel_ratio), tuple(map(float, design.caster_offset)),
                   float(design.branch))


def near(actual, expected, tolerance, label):
    error = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
    if not math.isfinite(error) or error > tolerance:
        raise GeometryEvidenceError(f"{label}: residual {error:.9g} exceeds {tolerance:.9g}")


def spherical_ray(q):
    phi, theta = q
    sp, cp = math.sin(phi), math.cos(phi)
    st, ct = math.sin(theta), math.cos(theta)
    ray = np.array([st * sp, ct, -st * cp])
    derivatives = np.array([[st * cp, ct * sp],
                            [0., -st],
                            [st * sp, -ct * cp]])
    return ray, derivatives


def columns_cross(left, right):
    return np.cross(left.T, right).T


def differentiate_leg(design, q, points, hip, normal, world_from_body):
    d = design
    R = np.asarray(world_from_body, dtype=float)
    near(R.T @ R, np.eye(3), 2e-12, "body rotation orthogonality")
    near(np.linalg.det(R), 1., 2e-12, "body rotation handedness")
    if not 0 < d.fraction < 1 or min(d.oc, d.od, d.ce, d.dp) <= 0 or abs(d.branch) != 1:
        raise GeometryEvidenceError("invalid lengths or frozen assembly pole")
    if np.shape(q) != (2, 2) or np.shape(points) != (6, 3):
        raise GeometryEvidenceError("expected two spherical rays and six named points")
    C, D, P, E, W, A = np.asarray(points, dtype=float)
    O = np.asarray(hip, dtype=float)
    normal = np.asarray(normal, dtype=float)
    u, du = spherical_ray(q[0])
    v, dv = spherical_ray(q[1])
    near(C - O, d.oc * (R @ u), 2e-9, "OC ray")
    near(D - O, d.od * (R @ v), 2e-9, "OD ray")

    raw = np.cross(u, v)
    length = float(np.linalg.norm(raw))
    if length <= 1e-6 or abs(raw[1]) <= 1e-10:
        raise GeometryEvidenceError("leg plane or sign is unresolved")
    sign = 1. if raw[1] < 0. else -1.
    n = sign * (R @ raw) / length
    near(normal, n, 2e-10, "signed leg normal")

    raw_derivative = np.column_stack((columns_cross(du, v), np.cross(u, dv.T).T))
    dn = sign * ((np.eye(3) - np.outer(n, n)) @ R @ raw_derivative) / length
    JC = np.column_stack((d.oc * (R @ du), np.zeros((3, 2))))
    JD = np.column_stack((np.zeros((3, 2)), d.od * (R @ dv)))

    cp, dp = P - C, P - D
    near(np.linalg.norm(cp), d.fraction * d.ce, 2e-9, "CP length")
    near(np.linalg.norm(dp), d.dp, 2e-9, "DP length")
    near(n @ (P - O), 0., 2e-9, "coplanarity")
    signed_root = float(np.cross(D - C, P - C) @ n)
    if signed_root * d.branch <= 1e-10:
        raise GeometryEvidenceError("wrong or ambiguous P circle branch")
    M = np.stack((cp, dp, n))
    row_scale = np.linalg.norm(M, axis=1)
    if min(row_scale) <= 1e-9:
        raise GeometryEvidenceError("degenerate lower-loop rows")
    Mn = M / row_scale[:, None]
    smin = float(np.linalg.svd(Mn, compute_uv=False)[-1])
    if smin <= 1e-8:
        raise GeometryEvidenceError("P closure Jacobian is singular")
    rhs = np.stack((cp @ JC, dp @ JD, -(P - O) @ dn))
    JP = np.linalg.solve(Mn, rhs / row_scale[:, None])
    near(M @ JP, rhs, 2e-10, "differential P closure")
    JE = JC + (JP - JC) / d.fraction
    e = (E - C) / d.ce
    de = (JE - JC) / d.ce
    near(E, C + cp / d.fraction, 2e-9, "E attachment")
    near(np.linalg.norm(e), 1., 2e-10, "CE axis")
    near(W, C + d.wheel_ratio * (E - C), 2e-9, "main-wheel dependency")
    h, k = d.caster
    near(A, C + h * e + k * np.cross(n, e), 2e-9, "auxiliary-wheel dependency")
    JW = JC + d.wheel_ratio * (JE - JC)
    JA = JC + h * de + k * (columns_cross(dn, e) + np.cross(n, de.T).T)

    y, dy = -n, -dn
    z = np.cross(e, y)
    dz = columns_cross(de, y) + np.cross(e, dy.T).T
    angular = .5 * (np.cross(e, de.T) + np.cross(y, dy.T) + np.cross(z, dz.T)).T
    near(np.cross(angular.T, e).T, de, 2e-9, "CPE angular compatibility")
    near(np.cross(angular.T, y).T, dy, 2e-9, "CPE signed normal rate")
    J = np.stack((JC, JD, JP, JE, JW, JA))
    return J, angular, dict(lower_scaled_smin=smin, signed_P_branch_m2=signed_root,
                            plane_cross_norm=length)


def upper_drive(q, groups_deg, phase_rad):
    """Analytic signed J1/J5 chart, same sign order as the archive."""
    q = np.asarray(q, dtype=float)
    angle = np.empty((2, 2, 2))
    inverse_transpose = np.zeros((2, 4, 4))
    card = []
    signs = np.array([-1., 1.])
    for g, (alpha, beta) in enumerate(np.deg2rad(groups_deg)):
        for side in range(2):
            phi, theta = q[side, g]
            st, ct = math.sin(theta), math.cos(theta)
            sa, sb = math.cos(alpha), math.sin(beta)
            cb = math.cos(beta)
            if abs(st * sb) <= 1e-10:
                raise GeometryEvidenceError("singular upper chart denominator")
            c = (-sa - signs * cb * ct) / (sb * st)
            c0 = -sa / sb
            margin = 1. - c * c
            if min(margin) <= 1e-10 or abs(c0) >= 1.:
                raise GeometryEvidenceError("upper signed branch is not resolved")
            gain = (signs * cb + sa * ct) / (sb * st**2 * np.sqrt(margin))
            V = np.column_stack((np.ones(2), gain))
            if abs(gain[1] - gain[0]) <= 1e-9:
                raise GeometryEvidenceError("upper drive map is singular")
            angle[side, g] = phi - phase_rad[g] - np.arccos(c) + math.acos(c0)
            i = 2 * g
            inverse_transpose[side, i:i + 2, i:i + 2] = np.linalg.solve(V.T, np.eye(2))
            card.append(dict(side=side, group=g, closure_discriminant=margin.tolist(), gain=gain.tolist()))
    return angle.reshape(8), inverse_transpose, card


def static_state(design, gg, groups_deg, phase_rad):
    """Drop-in state record. Mass terms here match the historical state
    record, before the existing N16 component-mass correction.
    """
    d = design
    q = np.asarray(gg["q"][0])
    R = np.asarray(gg["world_R"][0])
    hip = np.asarray(gg["hip"][0])
    xyz = np.asarray(gg["points"][0])
    rays = [differentiate_leg(d, q[i], xyz[i], hip[i], gg["norm"][0][i], R) for i in range(2)]
    J = np.stack([r[0] for r in rays])
    AA = np.stack([r[1] for r in rays])
    phase, dec, upper = upper_drive(q, groups_deg, phase_rad)
    ma, mb, mc, md = .52 * d.oc, .52 * d.od, .40 * d.ce, .48 * d.dp
    massJ = (ma * J[:, 0] / 2 + mb * J[:, 1] / 2 + mc * (J[:, 0] + J[:, 3]) / 2
             + md * (J[:, 1] + J[:, 2]) / 2 + .18 * J[:, 3] + J[:, 4] + .23 * J[:, 5])
    gravity = np.einsum("nij,nj->ni", dec, -9.81 * massJ[:, 2])
    ce = xyz[:, 3] - xyz[:, 0]
    return dict(q=q, J=J, AA=AA, dec=dec, gravity=gravity, massJ=massJ,
                angle=np.arctan2(ce[:, 2], ce[:, 0]), hip=hip, gg=gg, phase=phase,
                feet=gg["feet"][0], cg=gg["com"][0], xyz=xyz,
                analytic_evidence=dict(lower=[r[2] for r in rays], upper=upper,
                    coordinate_order=["phi_C", "theta_C", "phi_D", "theta_D"],
                    fixed_base=True, numeric_pose_probes=0))
