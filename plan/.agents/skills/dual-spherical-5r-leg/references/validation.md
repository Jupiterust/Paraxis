# Validation sequence

**PLANNED.** Execute on an experimental copy. Advance individual checks only when their inputs and results can be inspected. The filenames below in bold are suggested outputs for new work.

1. **Freeze and replay the baseline.** Discover the model, initialization scripts, component transforms, axis frames, drive law and 13 CAD reference poses. Record file revisions or hashes, software version, units, solver settings, gravity and assembly branch. Reproduce the drive on a copy. Compare all six bodies at the same reference times in the same world frame. For position use the Euclidean norm. For attitude use a relative-rotation angle with a numerically stable small-angle method. Report per-pose errors, maximum errors, closure and warnings alongside the historical values. Keep CAD pose tolerances distinct from numerical cross-model residuals.
2. **Extract torque from numbers.** Save **joint-drive.csv** with time in seconds, joint angles in rad, rates in rad/s, accelerations in rad/s² if available and signed J1/J5 actuator torque in N·m. Record actuation/sensor sign, units and signal alignment. For each joint preserve the signed value and time at max |τ|. Compute RMS = sqrt(∫τ² dt / elapsed time) by time-aware integration on the actual solver timestamps. Compute power = τ q̇ before integration. Identify motion and hold intervals. Label simulation results with the mass assumptions used.
3. **Isolate dynamics at one common instant.** Choose a regular pose q*, one branch and prescribed v*, a*. Create smooth trajectories crossing q* at the same reference instant with the four derivative pairs below. Keep gravity, inertia, ideal joints and all other loads identical. Confirm actual states at the comparison instant. Compute residuals from raw torque samples and repeat with tighter numerics to estimate their uncertainty.

   | Case | (q̇, q̈) at q* | Expected ideal actuator torque, no external wrench |
   |---|---|---|
   | Hold H | (0, 0) | G |
   | Speed V | (v*, 0) | h + G |
   | Acceleration A | (0, a*) | M a* + G |
   | Combined C | (v*, a*) | M a* + h + G |

   Check τ_C − τ_V − τ_A + τ_H. A small residual tests local superposition of these terms. Additional independent acceleration vectors are needed to identify both columns of M.
4. **Check energy independently.** Compute link T and U from centers, velocities and inertia tensors. On the lossless, unloaded baseline form E(t) − E(0) − ∫τᵀq̇ dt. Report absolute residual, an energy scale, integration method and sensitivity to solver tolerance. Inspect holds and transitions. If introducing losses or an external wrench, include their signed work explicitly.
5. **Replace placeholder properties.** Build a body table with source, material, mass, CoM, inertia reference point, frame and units. Rotate and shift tensors once. Check symmetry, principal moments and gravity predictions at known poses. Identify fixed housings and moving rotors. Rerun torque and energy comparisons on a separately identified revision.
6. **Apply a known external wrench.** Choose a CAD point and body orientation, define a world-frame wrench about that point and prescribe identical loaded/unloaded motion. Compare Δτ_act = τ_loaded − τ_unloaded with −J_sᵀ W_P. Try a tangential force, a radial force and a pure couple. Record generalized torque and any constraint reactions as different outputs.
7. **Map the single-loop workspace.** Start at the 13 reference poses. Fit actual axis angles, signs, offsets, reference point and stops. Compare analytic Jacobians with central differences on one continuous branch, sweep step size and retain residuals. Plot closure feasibility, σ_min(A), loss of input transmission and the point-Jacobian singular values separately. Check passive and active stops, body interference and continuous reachability before labeling a region usable. Report tolerances and uncovered regions.
8. **Establish the coupled leg and wheel transition.** From a dimensioned assembly, identify bodies, both loop centers, four input axes, shared links, foot joints and contact points. Write independent constraints, solve coupled FK and test mobility and foot twist rank across intended postures. For wheel mode, trace the fold through intermediate poses. Check clearance, wheel contact sequence, support polygon, center of mass and contact loads. Use these loads and verified inertia to evaluate joint torque–speed duty, thermal margin, reducer losses and feedback control.

**Handoff after each check**

| Field | Record |
|---|---|
| Current state | Evidence tag, model revision, settings, pose/trajectory, result, units and tested scope |
| Next action | First unresolved check and the input or decision it needs |
| Exact artifacts | Relative model, input, log and result paths actually inspected or produced |
