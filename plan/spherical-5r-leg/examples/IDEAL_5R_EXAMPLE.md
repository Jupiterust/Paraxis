# A hand check for one ideal spherical 5R

This worked example gives a new tutor reproducible FK, IK and velocity values. All numerical angles and zeros are chosen for this example. It describes one ideal 5R and carries no measurement or progress claim about the learner's Fusion model.

## Geometry and conventions

Use a right-handed frame centered at O. Both ideal input axes are the positive z-axis. Each input angle qᵢ increases by the right-hand rule. Set qᵢ = 0 when the intermediate axis vᵢ points along positive x. Choose the angle from z to each vᵢ to be α = 90°, and the fixed angle between vᵢ and the common joint axis w to be β = 60°. Use radians in calculations.

Rotating the positive x direction about z by qᵢ gives vᵢ = (cos qᵢ, sin qᵢ, 0). Each branch enforces vᵢ · w = cos 60° = 1/2. Since w is a unit direction, also enforce w · w = 1.

## Forward kinematics at one input

1. Choose q₁ = 0 and q₂ = π/2. Then v₁ = (1, 0, 0) and v₂ = (0, 1, 0).
2. Write w = (x, y, z). The first dot product gives 1x + 0y + 0z = 1/2, hence x = 1/2. The second gives 0x + 1y + 0z = 1/2, hence y = 1/2.
3. The intersection line consists of all points (1/2, 1/2, z). Their squared distance from O is 1/4 + 1/4 + z². It is smallest when z = 0, so w₀ = (1/2, 1/2, 0).
4. Impose unit length. From 1/4 + 1/4 + z² = 1, obtain z² = 1 − 1/2 = 1/2, hence z = ±1/√2. The two FK candidates are w₊ = (1/2, 1/2, 1/√2) and w₋ = (1/2, 1/2, −1/√2).
5. On either branch, both dot products equal 1/2 and the squared norm is 1/4 + 1/4 + 1/2 = 1. The triple product is (v₁ × v₂) · w = (0, 0, 1) · w = ±1/√2. Both are regular for the output constraint matrix here. Their opposite z components describe different pointing directions for the same inputs.

## Inverse kinematics for w₊

1. Expand vᵢ · w₊ = 1/2. This gives (1/2)cos qᵢ + (1/2)sin qᵢ + 0(1/√2) = 1/2. Multiplying both sides by 2 gives cos qᵢ + sin qᵢ = 1.
2. Use cos(qᵢ − π/4) = cos qᵢ cos(π/4) + sin qᵢ sin(π/4). Both coefficients are 1/√2, hence cos(qᵢ − π/4) = (cos qᵢ + sin qᵢ)/√2 = 1/√2.
3. Therefore qᵢ − π/4 = ±π/4 + 2kπ, for integer k. Adding π/4 gives qᵢ = 0 or π/2 modulo 2π, independently for each input.
4. Choose (0, π/2) to recover the original pair. The FK calculation above gives both the requested w₊ and the other output w₋. The swapped pair (π/2, 0) also satisfies both dot products. The equal-angle pairs satisfy closure but make v₁ = v₂, so their constraints repeat. Keep them identifiable as degenerate inputs.

## Velocity on the positive branch

Let a dot denote a time derivative. At the selected inputs, v̇₁ = (0, q̇₁, 0) and v̇₂ = (−q̇₂, 0, 0), obtained by differentiating vᵢ = (cos qᵢ, sin qᵢ, 0). Input rates are in radians per second.

1. The link angle stays fixed, so differentiating vᵢ · w = 1/2 gives v̇ᵢ · w + vᵢ · ẇ = 0. Moving the first term to the right gives vᵢ · ẇ = −v̇ᵢ · w.
2. With w = w₊, the first row gives ẋ = −(0, q̇₁, 0) · w = −q̇₁/2. The second gives ẏ = −(−q̇₂, 0, 0) · w = q̇₂/2.
3. Differentiate w · w = 1. The product rule gives 2w · ẇ = 0, hence w · ẇ = 0. Substitute the point and the first two rates to obtain −q̇₁/4 + q̇₂/4 + ż/√2 = 0. Moving both input terms to the right gives ż/√2 = (q̇₁ − q̇₂)/4. Thus ż = (q̇₁ − q̇₂)/(2√2).
4. Reading off the coefficients of (q̇₁, q̇₂), the three Jacobian rows are (−1/2, 0), (0, 1/2) and (1/(2√2), −1/(2√2)). For q̇₁ = 1 and q̇₂ = 0, the predicted direction rate is ẇ = (−1/2, 0, 1/(2√2)). Substitution gives w · ẇ = −1/4 + 0 + 1/4 = 0. The rate lies in the tangent plane of the unit sphere, as a changing unit direction must.

For a future MATLAB check, perturb one input by +ε and −ε radians at this regular point. Solve FK on the same branch for both perturbations. Divide the difference between the two directions by 2ε and compare with the corresponding analytical column. Repeat on the other input. The attached foot geometry is unspecified, so these columns predict axis-direction rates only.
