# Mathematical conventions for one spherical 5R

**THEORY** throughout. Use SI and radians in calculations. Use world-frame column vectors unless a body frame is named. The two independent inputs are q = [q₁, q₂]ᵀ, corresponding to J1 and J5 with the chosen joint signs and angular offsets. The second input index does not designate joint J2. Fit signs, offsets, axes and angles to CAD before using this model for a physical mechanism.

## Closure, branches and differential motion

All five revolute axes intersect fixed O. The two active axes are coaxial. On a regular branch two independent inputs determine the single-loop configuration. In a frame with the active axis along +z, absorb azimuth offsets into qᵢ and write

    vᵢ(qᵢ) = [sin αᵢ cos qᵢ, sin αᵢ sin qᵢ, cos αᵢ]ᵀ
    vᵢᵀ w = cos βᵢ,      wᵀ w = 1.

Here v₁ and v₂ are the outer passive-axis directions and w is the central passive-axis direction. With C having rows v₁ᵀ and v₂ᵀ and c = [cos β₁, cos β₂]ᵀ, the closest point on the intersection of the two constraint planes is w₀ = Cᵀ(CCᵀ)⁻¹c for independent rows. Set n = (v₁ × v₂)/‖v₁ × v₂‖ and h₀² = 1 − ‖w₀‖². The two FK branches are w± = w₀ ± h₀n for h₀ > 0. Zero margin merges them, negative margin excludes a real solution. Check dependent planes separately. In IK solve each vᵢ(qᵢ)ᵀw = cos βᵢ, retain valid input combinations and track the physical branch continuously. The 90°/60° tutorial angles and the separate 60°/70° benchmark both use assumed geometry.

Differentiate both dot products and half the unit-norm constraint. For i = 1,2 the result is vᵢᵀẇ + (wᵀ∂vᵢ/∂qᵢ)q̇ᵢ = 0, with wᵀẇ = 0. Stack the three rows:

    A = rows(v₁ᵀ, v₂ᵀ, wᵀ)
    B = rows([wᵀv₁′, 0], [0, wᵀv₂′], [0, 0])
    A ẇ + B q̇ = 0,       ẇ = J_w q̇,       J_w = −A⁻¹B.

Use a linear solve at regular poses. The last row enforces tangency to the unit sphere.

| Map | What its output means |
|---|---|
| Closure blocks A, B | Constraint residual rates. Inspect rank with the chosen independent coordinates and representation. |
| Passive-rate Jacobian | Maps active rates to J2/J3/J4 angle rates after solving the loop. Include orientation signs from the joint frames. |
| J_w | Derivative of a unit axis. For a body carrying that axis, ẇ = ω × w. Spin parallel to w is invisible. |
| J_ω,i | Full link angular velocity ωᵢ = J_ω,i q̇. Obtain columns from (∂Rᵢ/∂qⱼ)Rᵢᵀ as skew matrices for body-to-world Rᵢ. |
| J_P, J_C,i | Point or center-of-mass linear velocity. For a material point rotating about fixed O, ṗ = ω × (p−O), hence J_P = −[p−O]× J_ω. Substitute the CoM for P to obtain J_C. |
| Stacked spatial Jacobian | Stack J_P above J_ω for the twist ordered [linear velocity at P, angular velocity]. Pair force and moment about P in that order and in the same frame. |

## Dynamics and load transmission

Let F_g,i = mᵢg and U = −Σ F_g,iᵀr_C,i up to a constant. The holding term is G = ∂U/∂q = −Σ J_C,iᵀF_g,i. Rotate each central inertia tensor into world axes with I_Cᵂ = R I_Cᵇ Rᵀ. For d = r_C−O the parallel-axis shift is I_Oᵂ = I_Cᵂ + m[(dᵀd)I₃−ddᵀ]. Check CAD length units, inertia units, reference point and product-of-inertia signs during import.

    T = ½ q̇ᵀ M q̇
    M = Σ (mᵢ J_C,iᵀ J_C,i + J_ω,iᵀ I_C,iᵂ J_ω,i)
      = Σ J_ω,iᵀ I_O,iᵂ J_ω,i       (pure rotation about fixed O)
    τ_unloaded = M q̈ + h(q,q̇) + G

Here h groups the Coriolis and centrifugal terms. Virtual power gives q̇ᵀτ_ext = ṗᵀF_P + ωᵀN_P. Thus τ_ext = J_PᵀF_P + J_ωᵀN_P, or the transpose of the stacked Jacobian times [F_P; N_P]. The wrench acts **on** the link. Required actuator torque is τ_act = M q̈ + h + G − τ_ext. A radial force through O can produce zero generalized torque while the structure carries a reaction. With ideal constraints, no dissipation and no external work, Στ_act,i q̇ᵢ = d(T+U)/dt.

For an ideal fixed ratio N = |ω_motor/ω_joint|, rotor energy gives output-side J_eq = N² J_rotor. Account for reflected inertia once. Motoring output torque is approximately ηN times motor shaft torque in magnitude under the corresponding efficiency model. Backdriving losses, direction, friction, thermal duty and actual rotor inertia need separate evidence.

For J_P (3 × 2), J_P = UΣVᵀ gives J_P vⱼ = σⱼuⱼ and J_Pᵀuⱼ = σⱼvⱼ. A unit actuator-speed norm produces speed σⱼ along uⱼ. With a unit actuator-torque norm, the ideal pure force along that same direction has magnitude 1/σⱼ for σⱼ > 0. Force components in null(J_Pᵀ) do zero virtual work. Condition number σ₁/σ₂ applies at full column rank under the stated scaling. Near loss of rank, examine closure and actuation separately. As a simple example, P = O gives J_P = 0 even at a regular mechanism pose.
