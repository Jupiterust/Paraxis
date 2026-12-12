# Mathematical model

**THEORY.** Use this notation for one ideal spherical loop. Specify the body and the point before choosing a Jacobian. Five revolute axis lines intersect at fixed O. In the project convention J1 and J5 share a line. Use SI internally and express all vectors in the same world frame W unless stated otherwise.

## From inputs to the passive axis

1. Choose the common active axis as z. For chain i, set θᵢ = sᵢ qᵢ + δᵢ, where sᵢ is the CAD-to-model sign and δᵢ the zero offset. Then vᵢ = (sin αᵢ cos θᵢ, sin αᵢ sin θᵢ, cos αᵢ)ᵀ. The adjacent-axis angle βᵢ imposes vᵢᵀw = cos βᵢ. The direction w has unit norm. Values α = 90° and β = 60° are tutorial examples. Obtain actual geometry from axis frames.
2. Stack the two rows vᵢᵀ into V and let c = (cos β₁, cos β₂)ᵀ. For independent rows, solve (VVᵀ)λ = c and set w₀ = Vᵀλ. Then Vw₀ = c. The remaining freedom lies along n = (v₁ × v₂)/‖v₁ × v₂‖. Every candidate has the form w₀ + t n.
3. Since w₀ is orthogonal to n, unit length gives t² = 1 − ‖w₀‖². Positive gives two assembly branches, zero a touching solution and negative no real solution. Scale numerical tolerances to the data. When v₁ and v₂ are collinear, check consistency and solve the remaining constraints separately. Identify the physical branch from CAD and follow it continuously.
4. For inverse kinematics with specified w, each equation reads sin αᵢ (wₓ cos θᵢ + wᵧ sin θᵢ) = cos βᵢ − cos αᵢ w_z. Let r = hypot(wₓ,wᵧ) and φ = atan2(wᵧ,wₓ). When r sin αᵢ ≠ 0, solve cos(θᵢ−φ) = (cos βᵢ−cos αᵢ w_z)/(r sin αᵢ). Check feasibility, both angle solutions, signs, stops and closure. Handle zero denominators using the original equation.

## Differentiate and classify

Differentiate vᵢᵀw = cos βᵢ to obtain vᵢᵀẇ + (wᵀ ∂vᵢ/∂qᵢ) q̇ᵢ = 0. Differentiating wᵀw = 1 gives wᵀẇ = 0. Stack rows v₁ᵀ, v₂ᵀ, wᵀ into A. Put wᵀ ∂v₁/∂q₁ and wᵀ ∂v₂/∂q₂ in the first two diagonal entries of the 3 × 2 matrix B, with other entries zero. Then Aẇ + Bq̇ = 0. At a regular pose solve A J_w = −B. The teaching script uses H J_w = D, with H = A and D = −B in these conventions.

| Map or test | What it measures |
|---|---|
| A, with q̇ fixed at zero | det A = (v₁ × v₂)·w. Rank loss admits first-order axis motion under the linearized constraint. Verify the full loop and higher-order behavior before inferring finite self-motion. |
| B at regular A | A vanishing chain coefficient can remove one input direction from the axis-direction transmission. Record simultaneous deficiencies separately. |
| J_passive | Maps the two active rates to passive joint rates on the chosen closed-loop branch. Recover from the differentiated loop using the actual joint coordinates. |
| J_w, J_ω | ẇ = J_w q̇. For a body carrying w, ẇ = ω × w. Rotation about w leaves w unchanged. To recover ω = J_ω q̇, use a full link attitude or a second body-fixed direction. |
| J_P, J_C | For a rigid link rotating around fixed O, ṗ = ω × (p−O) gives J_P = −[p−O]× J_ω. At its center of mass this gives J_C. Use the general point velocity if the base moves. |

At a regular loop pose P = O gives J_P = 0. A poorly chosen output point can hide motion. For a 3 × 2 point Jacobian, J_P = UΣVᵀ gives J_P vᵢ = σᵢ uᵢ and J_Pᵀuᵢ = σᵢvᵢ. A unit joint-speed norm maps to an ellipse in the attainable velocity plane. For a unit torque component along vᵢ the corresponding force magnitude along uᵢ is 1/σᵢ when σᵢ > 0. Forces in the left null space do no virtual work on the modeled coordinates. Specify norms, units, pose, point and frame when reporting σ or condition number.

## Loads, inertia and power

Let F_g,i = mᵢ g, where g points downward. With U = −Σ F_g,iᵀ r_C,i, G = ∂U/∂q = −Σ J_C,iᵀ F_g,i. A positive G is the actuator compensation term in the chosen coordinates.

For each moving body, rotate the CAD inertia about its CoM into W using I_C^W = R I_C^body Rᵀ. Check the CAD reference point, units and products-of-inertia sign convention. The kinetic energy per link is (m ‖J_C q̇‖² + (J_ω q̇)ᵀ I_C^W (J_ω q̇))/2. Collecting the quadratic terms gives

    M = Σ (m J_Cᵀ J_C + J_ωᵀ I_C^W J_ω).

For links in pure rotation about fixed O, let d = r_C − O. Then I_O^W = I_C^W + m[(dᵀd)I − ddᵀ] and equivalently M = Σ J_ωᵀ I_O^W J_ω. Use one form per body to avoid double-counting translational energy.

For an environment-on-body wrench W_P = [F_P; N_P], let J_s = [J_P; J_ω] with linear rows first. Express the moment about P. From instantaneous power, W_Pᵀ J_s q̇ = (J_sᵀ W_P)ᵀ q̇, so Q_ext = J_sᵀ W_P. A radial force on an ideal spherical link can generate constraint reactions while contributing zero generalized work. At a prescribed motion,

    τ_act = M q̈ + h(q,q̇) + G − Q_ext.

Here h contains the ideal velocity-dependent inertial terms. For a point force only, Q_ext = J_PᵀF_P. With no dissipation or external work, τ_actᵀq̇ = d(T+U)/dt. With an applied wrench, add its power to the actuator power. For a fixed-axis reduction N = |ω_motor/ω_joint|, matching rotor kinetic energy gives J_eq = N²J_rotor on the output side. Real reducer friction, efficiency in each power-flow direction, speed/current limits and thermal duty require separate evidence. A fixed motor housing contributes no moving-link kinetic energy in the grounded single-loop model.
