# SFM 5R V1 — MATLAB kinematics prototype

## Run

1. Open MATLAB R2026b (or another recent release that supports local functions in scripts).
2. Open `SFM_5R_V1.m` and click **Run**.
3. Edit the parameters in the first section and run again.

It creates:
- A 3D plot of mathematically reachable **R3 axis directions** `w` over sampled motor-angle pairs (both mathematical roots, not physically validated).
- A polar-angle (`theta`, `phi`) workspace scatter plot.
- An animated **axis-direction skeleton** displaying the two driven intermediate joint axes, the solved R3 axis, and a reference closed chain drawn using chords between unit-sphere points.
- Console diagnostics for closure constraints, degeneracies, and the measured eight-motor mass budget.

## Meaning of the four shape parameters

- `alpha1_deg`: axis-angle between motor input joint R1 and passive R2.
- `alpha2_deg`: axis-angle between motor input joint R5 and passive R4.
- `beta1_deg`: axis-angle between R2 and the central passive R3.
- `beta2_deg`: axis-angle between R4 and the central passive R3.

The actual motor zero angle, sign, limits, fixed axis-angle values, and offsets **have not been established** for the user's Fusion assembly. All defaults are *teaching examples*, not design recommendations.

## Geometry model vs real hardware

This first version models the **five rotation-pair axes** of one ideal spherical 5R group. R1 and R5 lie on the same input axis. The model does not reproduce actual CAD links, mounts, carbon-fiber tubes, bearings, collisions, or gear reducer geometry. The plotted chords are only aids to visualize the angular relationships; do not interpret chord lengths as real link lengths.

The geometry produces a *direction* `w` of the passive R3 axis — not the end-of-leg foot location. The robot requires **two** spherical 5R groups (four joint motors per leg), plus an explicitly established front/rear-to-foot geometry model. Do not apply a simple vector sum to a new topology unless its assumptions are demonstrated.

## Motor and structural planning

- User-measured single motor/joint-module mass: **1.3–1.6 kg**.
- Eight modules for a biped: **10.4–12.8 kg**, before frames, links, battery, control electronics and legs.
- Carbon fiber is planned for foot-connecting rods; aluminum alloy for mechanical joining components.
- WK8110 motor and 15:1 gearbox: a given idealized rated joint torque reference is `0.93*15=13.95 N*m`, **before reducer losses**. Neither continuous joint torque nor foot-load capacity is established by this script.

No inertial, force, thermal, collision, friction, reduction-efficiency, or contact calculations are done here. The next phase is to confirm real topology, add front/rear geometry, calculate `J_foot`, then use virtual work and dynamics with real masses/inertias. A motor's theoretical output torque cannot alone determine an admissible carbon-fiber link length.

## Minimal verification

For the example input `q1=-45°`, `q2=45°`, the code verifies that both candidate `w` vectors satisfy

```
v1 · w = cos(beta1)
v2 · w = cos(beta2)
w · w  = 1
```

These mathematical checks alone do not validate a manufacturable spherical mechanism. The `abs(det(A)) < 0.05` test is a preliminary diagnostic, not a proven structural safety margin.
