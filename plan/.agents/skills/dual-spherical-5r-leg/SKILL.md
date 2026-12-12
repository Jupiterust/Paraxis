---
name: dual-spherical-5r-leg
description: Resume engineering or teaching work on a dual spherical 5R robotic leg with leg–wheel switching. Use for CAD and Simscape checkpoints, dynamics validation, singularity analysis, and planning the coupled foot.
---

# Dual spherical 5R leg

> Read this skill; inspect workspace, verify latest checkpoint, continue from first pending validation.

Use this file on its own by attaching it or pasting its contents into a new conversation. If the agent can read files, extract the ZIP to a project folder and point it to this file. Load the references only for the task at hand. Check which project files and simulation tools the session can actually access.

## Current state • records checked 2026-11-19

| Status | What the next session should know |
|---|---|
| PLANNED | Each leg pairs two spherical 5R loops. Two active motors per loop drive the front and rear upper links in pairs. The biped has eight planned leg actuators. The foot mechanically couples the two chains. |
| UNKNOWN | Foot attachment geometry, independent output coordinates, effective mobility and the four-input foot map await a coupled assembly. Four commands alone do not establish four independent foot motions. |
| PLANNED | In a crouch, each lower leg swings back toward horizontal, the footplate folds alongside it, and an outer hub wheel and a smaller wheel near the knee contact the ground. This gives four intended rolling contacts across the biped. Current evidence covers the concept and reference visualizations only. |
| USER-REPORTED • Nov 16–17 | One SolidWorks loop and a CAD-derived R2026a Simscape equivalent reached the 13-pose comparison. J1 and J5 are coaxial prescribed inputs. J2–J4 are passive. The reported loop has two DoF, zero with both inputs locked. Tests span ±5° around nominal. J1/J5 ideal torque traces exist with placeholder masses. Raw model, run logs and torque statistics were unavailable for this handoff. |
| VERIFIED • record contents | The Nov 18 daily entry and the closing review in the original project conversation agree. They record lessons 43–44 on external wrenches and SVD, a review of the different Jacobians, and no additional MATLAB or Simscape numerical validation that day. The engineering checkpoint above remains user-reported. |
| VERIFIED • source code | An inspected MATLAB direction-workspace script defaults to synthetic DEMO geometry. It scans assembly branches and includes a finite-difference direction-Jacobian check. Its existence establishes neither a CAD scan nor a successful run. |

## Resume here

**Engineering.** Locate the Nov 17 model, drive inputs, CAD pose table and run logs. Freeze that baseline and reproduce its 13 poses on a copy. Then export signed numerical J1/J5 torque and motion on their actual time base. Report peak magnitude, signed value and time, time-weighted RMS and mechanical power for each joint. These are ideal simulation outputs. Hold physical motor sizing until real inertia, loads and drivetrain data exist.

**Theory.** Start with closed-loop singularities of a single spherical 5R. Differentiate the two angle constraints and the unit-vector constraint. Compare loss of rank of the closure matrix, loss of input transmission, and rank loss at one chosen point. Use the example of a point at the fixed center: its position Jacobian is always zero, including at regular loop poses. Show intermediate algebra and connect each case to a CAD observable. Prioritize new engineering applications over repeated arithmetic exercises.

**If primary assets are unavailable.** Search by the historical names below. Record which files are actually visible and ask for the smallest missing input for the next check. For a torque extraction task, a timestamped numeric log with units and signal conventions can be enough. For a reproducibility claim, obtain the matching model, inputs and reference poses too.

## Working conventions

- Use VERIFIED for a specific observation from an inspected artifact or reproduced run. State which. Use USER-REPORTED for engineering outcomes known from notes or screenshots, THEORY for derivations, PLANNED for proposed work, and UNKNOWN for missing facts. Cite the dated artifact and tested domain when changing a status.
- Preserve the source assembly, export and baseline simulation. Experiment in a separate copy. Record SI units, frame and point, joint signs and zeros, assembly branch, fitted center O, solver settings, residuals and tolerances.
- Use the CAD joint names J1 and J5 for the two active inputs. In derivations use q = (q1, q2), with q2 corresponding to J5 after confirming sign and offset. Keep the R3 passive-axis direction w distinct from a link attitude and a foot position.
- Close each session with **Current state**, **Next action** and **Exact artifacts**. Include the actual relative paths and run identifiers inspected or produced. Label missing evidence. Keep personal details and workspace identifiers out of portable updates.

## Open only what the task needs

- [Engineering checkpoints](references/checkpoints.md) — dated evidence, numeric baselines, candidate hardware and historical asset names.
- [Mathematical model](references/model.md) — closure, branches, Jacobian conventions, singularity tests, dynamics and force transmission.
- [Validation sequence](references/validation.md) — torque extraction, four-condition decomposition, energy and load tests, and progression to the complete leg.
