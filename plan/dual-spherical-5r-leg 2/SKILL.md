---
name: dual-spherical-5r-leg
description: Resume engineering validation or theory instruction for a dual spherical 5R parallel robotic leg with leg–wheel switching. Tracks the single-loop CAD baseline, force transmission, and unresolved coupled-foot design.
---

# Dual spherical 5R leg with leg–wheel switching

> Read this skill; inspect workspace, verify latest checkpoint, continue from first pending validation.

For any agent, attach or paste this file as project context. If file access is available, place the extracted folder beside the project and explicitly ask the agent to read it. The references provide optional depth. A session with text access alone can resume the theory lesson and identify the evidence needed for engineering work.

## Project intent and limits

**PLANNED** — Prototype a biped. Each leg uses two spherical five-revolute-joint (5R) parallel mechanisms. Two active inputs per mechanism give four leg actuators per leg and eight across the biped. The fore and aft mechanisms are intended to coordinate upper-leg links through a mechanically coupled foot. The actuator count describes leg actuation. **UNKNOWN** — Actual interconnection, effective mobility, four independent foot coordinates, and full forward kinematics (FK). Establish these from assembly constraints and current components.

**PLANNED** — In leg mode the robot walks on its feet. The wheel-mode visualization shows external hub wheels near each lower leg, a small support wheel near each knee, and a folding foot plate and linkage. The robot crouches until the lower legs are nearly horizontal and the hubs and knee wheels contact the ground. Transition geometry, interference clearance, load transfer, and stability await design and simulation.

**USER-REPORTED** — Candidate WK8110 motor, 24 V, 15:1 cycloidal reduction. Discussed motor figures are 0.39 N·m/A, about 0.93 N·m rated and 2.4 N·m peak/stall. Confirm variant, shaft, current convention, torque definition, duty cycle, temperature and efficiency before selection. The estimate of 1.3–1.6 kg applies per module. Assembled leg mass is unknown. Aluminum and carbon fiber are material concepts.

## Current state | source review 2026-11-19

- **USER-REPORTED · CAD, November 16.** One SolidWorks loop with J1/J5 coaxial active revolutes, J2–J4 passive, and five axes through fitted center O. The repaired assembly solved 13 near-nominal poses over independent and combined ±5° input excursions. Maximum axis-to-O distance was 5.196 × 10⁻⁵ mm.
- **USER-REPORTED · CAD-derived simulation, November 17.** The equivalent R2026a Simscape model reproduced 13 CAD reference poses in 13 s. Reported mobility was two, falling to zero with both inputs locked. Maximum six-body pose discrepancies were about 0.077 µm and 2.39 × 10⁻¹⁵ rad. Those numbers quantify model alignment on this trajectory. J1/J5 ideal actuator-torque Scope traces exist. **UNKNOWN** — Numerical peak, RMS and peak times from this model. Its masses are provisional and the ground-contact load is absent.
- **VERIFIED · separate teaching benchmark.** Inspected R2026b parameter code, validation code and saved reports for a 4 s ideal mechanism with assumed 60°/70° geometry. Its six case reports record passing checks. Those files support internal benchmark comparisons only. Keep their data under their own model identity.
- **VERIFIED · progress record.** The November 18 daily entry and November 19 hub update record lessons 43–44 and a focused Jacobian review. November 18 added theory, with no new MATLAB/Simscape numerical result recorded. The latest dated daily entry found was November 18. The original R2026a model, torque log and CAD export were unavailable at this review.
- **THEORY** — Prior work covers planar and spherical FK/IK branches, differential loop closure, passive rates, axis direction, body angular velocity, point/center-of-mass velocity, gravity, inertia, inverse dynamics, power, reflected rotor inertia, wrench mapping and directional transmission. For a load applied to the mechanism at P, external generalized torque is +J_PᵀF; the actuator contribution needed to balance it is −J_PᵀF. A point-Jacobian rank loss alone cannot establish whole-loop singularity.

## Resume here

**PLANNED · Engineering.** First discover the R2026a export, pose table, model, run settings and original numeric torque signals. Match the 13-pose trajectory, preserve the baseline, and log J1/J5 torque and speed on an experimental copy. Report signed extrema, absolute peak and time, time-weighted RMS and mechanical power per actuator. Next run the same-pose four-condition dynamics split and energy check, establish real mass properties, compare applied wrench with the Jacobian prediction, then scan workspace, singularities, collisions and limits. Establish coupled-leg topology and independent foot coordinates before deriving full-leg FK. Wheel transition, grounded dynamics and motor/control validation follow.

**PLANNED · Theory.** Continue with closed-loop singularity classification. Derive the constraint differential on one assembly branch. Compare locked-input self-motion, lost input transmission and rank loss at a selected point. Use one near-nominal pose to connect the algebra to load support. Teach incrementally, show intermediate algebra and emphasize new concepts and engineering application. Keep arithmetic drills brief.

**Exact artifacts.** Historical search anchors are `workspace/Spherical_5R_Workspace/exports_2026a/EXPORT_REPORT.md`, the sibling archive `exports_2026a.zip` alongside the export directory, and project directory `Spherical5R_2026a/`. Discover and verify paths. The separate teaching model is identifiable by `spherical5r/s5r_parameters.m` and `spherical5r/results/baseline_report.json`. See the [evidence and artifact inventory](references/checkpoints.md), [mathematical conventions](references/model.md), and [validation procedure](references/validation.md).

## Working rules

Inspect files and numerical logs before engineering conclusions. Use **VERIFIED** for a directly inspected source or reproduced result and name which one. Use **USER-REPORTED** for inherited execution claims, **THEORY** for derived relations or studied concepts, **PLANNED** for design intent and unexecuted tests, and **UNKNOWN** for missing evidence. A progress entry verifies what was recorded. Its underlying run retains its own evidence status.

Preserve the validated assembly, simulation baseline, original exports and raw signals. Create experimental copies. Carry forward SI units, joint signs and zero offsets, branch, frame definitions, fitted O, closure constraints and test tolerances. Prefer current CAD and component evidence for actual geometry. State which sources the session could inspect. Request a specific missing file only after attempting discovery within available access.

End each session with **Current state** (dated, tagged result and scope), **Next action** (first unresolved test or lesson), and **Exact artifacts** (relative input/output paths, model revision, and evidence still needed).
