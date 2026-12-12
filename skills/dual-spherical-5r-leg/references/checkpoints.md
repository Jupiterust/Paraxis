# Engineering checkpoints

**Evidence cutoff: 2026-11-19.** The closing learning review and project handoff in the original study conversation were read directly. The project hub, Weekly Study Tracker, Milestones, Study Manual and Daily Learning Records were inspected. The newest daily entry was dated Nov 18. The Nov 19 edits to the summary pages describe Nov 18 learning. The original CAD, STEP package, Simscape model and run logs were unavailable for direct inspection. Figures below retain the status of their sources.

| Date and source | Status | Result and scope |
|---|---|---|
| Nov 8–13, Study Manual | USER-REPORTED | MATLAB V1.5 virtual skeleton ran. A B1 center-of-mass Jacobian was compared with central differences. The numerical errors and a step-size convergence record are unavailable. Four-link inverse dynamics and energy code were studied. |
| Nov 15, MATLAB source | VERIFIED | Source inspection of `spherical5r_workspace_acceptance.m` confirmed a DEMO default, two analytic branches, closure residuals, direct/inverse indicators and finite-difference comparisons. It describes the R3 direction on the unit sphere. No run result was inspected. |
| Nov 16, Weekly Study Tracker and Milestones | USER-REPORTED | J3 repaired as a revolute hinge, J4 axial constraint corrected, both motor housings grounded. Two coaxial active axes. Thirteen independent and combined J1/J5 poses around nominal, within ±5°, solved with zero mate errors. Across those poses the largest distance from the five axis lines to the same fitted center was 5.196 × 10⁻⁵ mm. Reported geometric test tolerances were 0.001 mm and 0.001°. |
| Nov 16, export record | USER-REPORTED | Six independent STEP rigid-body files, joint frames on both sides, mass properties and 13 CAD pose references. Three B-spline metadata differences recorded. An older validated STEP was retained. No official Multibody Link XML at this checkpoint. Rebuild connectivity from frames and mates for this export. STEP geometry alone does not supply the official XML assembly import. CAD mass properties used a default density of 1000 kg/m³. |
| Nov 17, Daily Learning Record and handoff | USER-REPORTED | The later CAD-derived equivalent Simscape model prescribed J1/J5 angle histories and solved J2/J3/J4 passively. The reported 13 s drive covers 13 references with 0.8 s smooth transitions and 0.2 s holds. There were 1,810 solver output times and zero warnings. Controller sampling rate is unknown. No singularity was reported on that trajectory. |
| Nov 17, same run | USER-REPORTED | Six bodies compared at 13 poses. Maximum simulated-to-CAD body position difference about 0.077 µm and rotation difference about 2.39 × 10⁻¹⁵ rad. These quantify numerical agreement. Joint origins were aligned to the existing fitted center for ideal closure, with maximum translation 9.914 nm. The original geometry was retained. This correction measures a different quantity from the Nov 16 across-pose line-to-center residual. |
| Nov 17, torque sensing | USER-REPORTED | Actuator Torque Sensing yielded J1/J5 Scope traces. Flange, output and fixed motor mass assumptions were 65 g, 45 g and 1000 g per respective component. Rotor inertia was omitted as a separate moving element. The prescribed-motion inverse dynamics used placeholder inertias, without representative foot loads, collision/contact, feedback or drive limits. |
| Nov 18, Daily Learning Record | VERIFIED | The entry records wrench mapping, directional SVD and a review of Jacobians. It leaves the loaded/unloaded comparison, real-CAD pose Jacobians and workspace scan pending. |

**USER-REPORTED • joint ranges on the reference drive** (degrees)

| Joint | J1 | J2 | J3 | J4 | J5 |
|---|---:|---:|---:|---:|---:|
| Minimum | −5 | −15.556 | −13.911 | −0.093 | −5 |
| Maximum | +5 | +12.976 | +9.108 | +2.457 | +5 |

These extrema describe motion on a prescribed trajectory. Mechanical stops and the collision-free envelope are UNKNOWN.

## Asset discovery

**USER-REPORTED historical names.** Discover and verify paths. Set `<project-root>` to the locally discovered project folder. Search for the following names if its layout has changed. The engineering files are external to this skill.

| Look for | Expected use |
|---|---|
| `<project-root>/workspace/Spherical_5R_Workspace/exports_2026a.zip` | Preserved export archive |
| `exports_2026a/` containing `EXPORT_REPORT.md`, `README_zh.md` and `NEXT_AGENT_PROMPT.md` | Identify file revisions, component bodies, frame pairs, units, sign conventions and pose references |
| `Spherical5R_2026a/` | Find the matching model, scripts, reports, numerical results and Scope capture. Specific filenames and log formats are UNKNOWN. |
| `spherical5r_workspace_acceptance.m` | The tutorial script was inspected separately. Its location in a project checkout is UNKNOWN. Confirm MODE, physical branch, limits, angles and axis conventions before applying it to CAD. |

## Complete-leg design inputs

**PLANNED.** The inner motor pair is intended to drive the front upper link (B1 in the leg concept), the outer pair the rear (B2). Confirm how these names correspond to bodies in each single-loop export. The candidate material scheme uses aluminum joints and carbon-fiber links. The footplate folds through a linkage in wheel mode. Exact pin locations, stops, wheel mounting and the load path through the foot are UNKNOWN.

**USER-REPORTED.** Candidate WK8110 module, 24 V bus, 15:1 cycloidal reduction. Working motor-side figures are about 0.39 N·m/A, 0.93 N·m rated and 2.4 N·m peak/stall as quoted. Identify winding, thermal duration, speed curve, current convention and reducer efficiency before using these numbers. A module is estimated at 1.3–1.6 kg, or 10.4–12.8 kg for eight modules. A complete leg also includes links, mounts, wheel, foot and wiring. Real assembled masses and inertias are UNKNOWN.
