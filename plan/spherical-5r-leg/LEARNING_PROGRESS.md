# Learning record through 2026-11-07

**Checkpoint.** The learner reports understanding six of seven planned introductory theory topics for one ideal spherical 5R. The seventh, workspace analysis, has yet to be studied. No independent assessment, MATLAB validation, CAD kinematic verification or hardware test has been recorded. The six-topic count describes lesson coverage only.

## What the learner has studied

| Topic | Scope of the reported understanding |
| --- | --- |
| 1. Topology and spherical motion | Five links including ground, five revolute pairs, one closed loop. All five rotation axes pass through O in the ideal model. The two input angles parameterize a regular branch of the teaching mechanism. |
| 2. Geometry and closure | A rigid link fixes the included angle between its two joint axes. Choose unit directions v₁, v₂ and w in a common frame. Write vᵢ · w = dᵢ, where dᵢ is the cosine of the fixed angle between vᵢ and w. Both dot-product constraints and w · w = 1 must hold. |
| 3. Forward kinematics | From q = (q₁, q₂), form v₁(q₁) and v₂(q₂). For nonparallel v₁ and v₂, their two constraint planes intersect in a line. Let w₀ be the point on that line closest to O. Intersect the line with the unit sphere to recover the two candidate assembly branches, their merger, or no real solution. |
| 4. Inverse kinematics | Given w, solve each fixed-angle equation for its input angle in the idealized frame. Keep the periodic angle solutions and input branch choices, then substitute back into closure. A round trip through FK must account for the chosen output assembly branch. |
| 5. Velocity kinematics | Differentiate both dot products and the unit-length constraint. The resulting linear system gives a Jacobian mapping two input rates to a three-component tangent velocity at w. The derivation was studied in the ideal frame. |
| 6. Introductory singularities | For A with rows v₁ᵀ, v₂ᵀ, wᵀ, det(A) = (v₁ × v₂) · w. The learner has related rank loss to merger of the FK branches and studied the separate parallel-axis degeneracy. A complete singularity analysis of the coupled leg remains open. |

### The branch test to carry forward

For nonparallel v₁ and v₂, take n = (v₁ × v₂) / ‖v₁ × v₂‖. The FK candidates are w = w₀ ± h n, where h = √(1 − ‖w₀‖²). Since w₀ lies in the span of v₁ and v₂, the determinant on either branch is ±h ‖v₁ × v₂‖.

| Distance from O to the intersection line | Ideal-model result |
| --- | --- |
| ‖w₀‖ < 1 | Two distinct directions on the sphere. Each requires its own feasibility check. |
| ‖w₀‖ = 1 | Tangency. The branches meet, and det(A) = 0 at that configuration. |
| ‖w₀‖ > 1 | The line misses the sphere. There is no real configuration at which to evaluate A. |

If v₂ = ±v₁, their axis lines through O coincide. The plane constraints can conflict or reduce to one plane, depending on the two signed constants. The line construction no longer applies. A compatible plane cuts the sphere in a circle or touches it at one point for cosine data. Always check compatibility before interpreting a singularity.

## Next milestones and evidence of completion

These are planned steps. None is marked complete as of the checkpoint.

| Order | Milestone | Evidence to look for |
| --- | --- | --- |
| 1 | Workspace analysis of one ideal 5R | Define workspace as a set of reachable directions on the unit sphere for stated input ranges. Keep each assembly branch identifiable. Explain how closure, limits, singularities and interference affect different notions of usable workspace. |
| 2 | Numerical validation and plotting in MATLAB | Reproduce FK/IK round trips with branch selection and residuals. Compare the analytical Jacobian with branch-preserving central differences at regular inputs. Plot the two branches and mark unreachable inputs and singular loci separately. |
| 3 | Simplified Fusion kinematic skeleton | Label bodies, joint pairs and axis lines. Measure axis concurrency and fixed axis angles. Record signs, zeros and limits. Compare several skeleton poses to the corresponding model and examine interference. |
| 4 | Combine the actual front and rear linkages | Identify attachment frames and shared bodies. Define the independent leg or foot outputs, derive closure for all four inputs, and check the rank of the resulting mapping at regular configurations. |
| 5 | Later engineering | Use the established kinematics to begin dynamics, loads and strength analysis, motor selection and prototyping. Wheel-assisted operation and wheel–leg switching belong to a later system phase. |

## Timing and handoff

- **November 2026.** Continue theory and reproducible kinematics practice as postgraduate exam study permits. The learner decides when to start workspace analysis.
- **December 2026.** Pause robotics learning for final exams.
- **Summer 2027.** Expected return to substantive project work. Resume from the last evidenced checkpoint. Later engineering milestones have no committed dates.

When updating this record, date the change and say what the learner reported or what a calculation, plot, drawing or test actually demonstrated. An example written by an assistant is a teaching resource. The learner's progress advances when there is fresh evidence about their own work.
