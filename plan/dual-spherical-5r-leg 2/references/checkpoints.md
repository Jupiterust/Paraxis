# Evidence and artifact inventory

**VERIFIED · records reviewed 2026-11-19.** Project hub, Weekly Study Tracker, Milestones, Study Manual and Daily Learning Records. The November 17 entry attributes engineering execution to the project report. The November 18 entry records theory on wrenches and SVD. The hub update on November 19 summarizes November 18. The dated November 16 export entry predates the November 17 equivalent-model run.

| Status and scope | Checkpoint | Interpretation |
|---|---|---|
| USER-REPORTED · November 16 CAD | J3 repaired as a genuine revolute hinge, J4 axial mate corrected, both motor housings fixed to ground. Two active axes coaxial. All 13 solved poses had zero mate errors. Maximum distance of five axes from fixed best-fit O was 5.196 × 10⁻⁵ mm under the 0.001 mm / 0.001° test criteria. | Single-loop 2DoF behavior around nominal. This test covers independent and combined J1/J5 changes within ±5°. |
| USER-REPORTED · November 16 export | Independent STEP bodies, joint frames, geometry, 13 pose references and companion reports. Three B-spline metadata differences recorded. Older validated STEP and original assembly preserved. Default CAD density 1000 kg/m³. | Geometry handoff. Official Multibody Link XML was outstanding. A STEP assembly alone lacks the official XML joint description needed for that smimport workflow. |
| USER-REPORTED · November 17 R2026a | Five revolutes. J1/J5 prescribed angle, J2–J4 passive. Reported 13 s test, 0.8 s smooth transitions and 0.2 s holds, 1810 solver output times and zero simulation warnings. | Solver output count gives no controller sampling rate. Both inputs locked left zero mobility on the tested branch. |
| USER-REPORTED · range | Active excursions ±5°. Passive angles J2 [−15.556°, 12.976°], J3 [−13.911°, 9.108°], J4 [−0.093°, 2.457°]. No singularity encountered on the test trajectory. | Observed extrema. Mechanical stops, interference and global singularities remain UNKNOWN. |
| USER-REPORTED · alignment | Joint origins snapped to the existing fitted O for ideal closure. Largest translation 9.914 nm. Original geometry retained. Six rigid bodies compared at 13 poses, maxima about 0.077 µm position and 2.39 × 10⁻¹⁵ rad rotation. | Numerical cross-model agreement. Physical accuracy remains UNKNOWN. |
| USER-REPORTED · inverse dynamics | Placeholder masses per component were flange 65 g, output 45 g and fixed motor 1000 g. Rotor inertia omitted. Actuator Torque Sensing produced J1/J5 Scope traces. | Ideal prescribed motion with provisional inertia. Foot load, collision response, drive limits and feedback control remain outside the test. Screenshot estimates cannot establish numerical torque statistics. |
| USER-REPORTED · earlier exercises | MATLAB V1.5 virtual skeleton and B1 center-of-mass Jacobian versus central differences were reported run. | Saved errors and step-size convergence for that exercise remain UNKNOWN. |

## Where to look

Use a placeholder base directory `<project-root>` and **discover and verify paths**. The following historical R2026a locations are USER-REPORTED and were unavailable for direct inspection. Search by basename if the project was moved.

- `workspace/Spherical_5R_Workspace/exports_2026a/` containing `EXPORT_REPORT.md`, `README_zh.md` and `NEXT_AGENT_PROMPT.md`.
- `workspace/Spherical_5R_Workspace/exports_2026a.zip`. Compare its manifest and reference poses with the unpacked directory.
- `Spherical5R_2026a/`. Discover the model, scripts, reports, solver settings, CAD frames, pose references and raw J1/J5 channels. Their current names and locations are UNKNOWN.

**VERIFIED · separate local R2026b teaching project.** Relative to its own parent, inspected files include `spherical5r/README.md`, `spherical5r/s5r_parameters.m`, `spherical5r/run_s5r.m`, `spherical5r/s5r_validate.m` and `spherical5r/results/baseline_report.json`. The model file `spherical5r/spherical5r_baseline.slx` and result file `spherical5r/results/baseline.mat` were located. The review inspected stored reports and code without rerunning MATLAB.

The four moving links have assumed masses of 0.15, 0.12, 0.12 and 0.15 kg. The 4 s baseline report records 807 output times and maximum absolute J1/J5 torques of 0.163895 and 0.163402 N·m. The validation script compares inverse dynamics at 61 instants. Baseline, either single motor moving, opposite assembly branch, tighter solver and gravity-off cases each have a passing individual report. These are evidence for the ideal 60°/70° model. The CAD-derived 13 s torque statistics remain UNKNOWN.
