# Project context for a new AI assistant

**Project handoff · 2026-11-07.** The immediate project is one **4-DOF spherical parallel mechanism robotic leg**. Use this page on its own to pick up the work. It records the learner's design intent, their reported learning progress and the questions that remain open.

## The learner

The learner is an undergraduate studying Electrical Engineering and Automation. They have a foundation in embedded systems, STM32, motor control and automatic control theory. They are familiar with MATLAB and Simulink and are designing the mechanism in Autodesk Fusion. Mechanism theory is newer to them. An explanation can build on their familiarity with input/output maps, constraints and linearization, while introducing the physical meaning of joints, links and assembly branches.

Preparation for China's postgraduate entrance examination has priority. The subjects include mathematics, English I and automatic control principles. During November 2026, theory and short simulation exercises can fit around that work. Robotics study pauses in December 2026 for final exams. Substantive project work is expected to resume in summer 2027.

## The leg being designed

The project evolved from an earlier four-wheel-legged robot concept. The long-term aim is a legged robot with eventual wheel–leg switching or wheel-assisted modes. The **current design target is a single leg**. Wheel integration belongs to a later phase.

| Part of the concept | Learner's intended arrangement |
| --- | --- |
| Front linkage | Two independent inner coaxial motors drive the front linkage. |
| Rear linkage | Two independent outer coaxial motors drive the rear linkage. |
| Combined leg | Conceptually, two 2-DOF spherical 5R parallel submechanisms are coupled to form one four-motor leg. The target mobility is four DOF. |

Coaxial describes the intended motor axes within each pair. Each motor supplies its own input angle. The sketch still has to establish the axis lines, how each motor drives a link, how the front and rear mechanisms connect, and what each independent output motion would be. Counting motors alone cannot establish output mobility.

## What exists and what is unknown

A rough Fusion CAD model exists. There is no recorded fabrication, validated kinematic skeleton, numerical validation of the learner's geometry, or prototype test. The next CAD pass needs to establish the following facts.

| Question | Evidence needed |
| --- | --- |
| Which bodies form each loop? | Identify the ground body, each moving link, the two bodies at each joint, and any shared body or attachment between the front and rear linkages. |
| Is each loop spherical? | In one frame, record a point and a direction for every joint axis. Check whether all five axis lines in each proposed 5R pass through one center within a stated tolerance. Determine the relationship of the two centers separately. |
| What belongs in a calculation? | Measure inter-axis angles, motor sign conventions and zero offsets, joint limits and relevant offsets or lengths. Several bearings can lie at different places along the same axis. |
| What does the foot do? | Locate the foot reference point and frame and establish their fixed geometry relative to the links. Choose candidate position and orientation coordinates, impose the coupling constraints, and test how many independent motions remain. |

## The model used in lessons

One ideal spherical 5R has five rigid links including ground and five revolute pairs in a closed loop. The extended rotation axes pass through a common center O. The two axes carried by any one rigid link have a fixed angle. A unit vector represents a chosen sense along an axis. A link's visible longitudinal direction and the position of a bearing are separate geometric quantities.

In the ideal coaxial-input teaching model, two input angles (q₁, q₂) determine the intermediate unit axis directions v₁ and v₂. The unit direction w of the joint axis common to the two branches satisfies two fixed-angle dot products and the unit-norm constraint. The components of w live in three-dimensional space, but the unit-length constraint leaves two independent pointing coordinates. A full rigid-body orientation also specifies a rotation about w. Locating an actual foot point requires its attachment geometry.

Some lessons used a right inter-axis angle such as α = 90° and convenient input zeros. Those are teaching choices. The actual axis angles, offsets, assembly branch, link lengths and relation of w to the leg output have yet to be measured. A forward or inverse solution is a candidate until it is checked against physical assembly, joint limits and interference.

## Where to resume

As of 2026-11-07 the learner reports understanding topology and concurrency, dot-product closure, forward kinematics (FK) and its branches, inverse kinematics (IK) in ideal coordinates, the differentiated velocity constraints and Jacobian, and introductory singularities. These six topics have been taught. Independent assessment and engineering validation are pending.

**Workspace analysis is the first unstudied topic.** The intended sequence is to analyze reachable pointing directions for one ideal 5R, check FK/IK/Jacobian numerically and plot the results in MATLAB, then build a simplified Fusion skeleton. After establishing the actual coupling, derive the four-input leg-to-foot mapping. Dynamics, strength, motor selection, prototyping and wheel–leg switching follow in later phases. The learner decides when to move on from a progress recap.

## How to help

Tutor in Chinese unless asked otherwise. For mathematics, state assumptions, coordinates, units, signs and zeros before using them. Show every algebraic step, explain the physical meaning, work through numbers and verify the result. Give invented example values an explicit label. For a real-design question, name the drawing, axis measurement or attachment detail that would resolve the uncertainty. Keep the learner's self-report, results for an ideal model and evidence from the actual mechanism separately identifiable.
