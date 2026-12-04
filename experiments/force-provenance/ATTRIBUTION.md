# Can physical attribution be automatic?

Yes for a narrow, explicitly typed subset. A scratch script uses the existing native instance graphs and signed MAT channels. It adds no equations to the four original models. It applies the same rules to a held-out attachment change, and refuses a second native model whose shared node does not identify pairwise load ownership.

Reproduce with `python experiments/force-provenance/run.py` if the original exports are absent, then `python experiments/force-provenance/heldout.py` and `python experiments/force-provenance/attribute.py`. OMC v1.28.0-dev.2213 ran headless using the existing isolated profile. `attribution-samples.json` contains the 0.50-second source-labelled body records, subsystem support/gravity resultants, guide mode and guard witnesses, and residual maxima over the full 2-second native runs. Force is world x/y, and torque is CCW. The 1-D mass uses the common translational axis. Residuals compare interpretations with channels of the same native solve, rather than independently verifying the solver.

## Evidence and marginal work

| Model | What the same attribution pass recovered |
|---|---|
| SpringMass | Two separate endpoint forces at the mass's flange and their opposite ends; the flange sum gives the body balance. At 0.50 s the spring and damper contribute -0.912038 N and +0.334221 N. |
| CartPendulum | Rail constraint reaction, one reciprocal hinge interaction, and gravity on each COM. The massless rod carries the hinge wrench to the bob; its proximal position and shifted moment are retained. |
| SpringCartPendulum | The same graph traversal sees the active inherited spring, traces its endpoint flow through the prismatic axis, and separates it from the residual rail reaction. At 0.50 s the new external axial contribution is -1.662515 N. There was no new equation or interpretation rule for the mounted variant. |
| MovingWedgeGF | The block-side guide cut separates into declared normal and friction channels; the wedge side keeps the aggregate reciprocal guide wrench through the massless rotation. These are two levels of description of one interaction. Mode 0 at release versus +1 during sliding is reported alongside the signed force and lift-off guard. |
| HeldOut | Instances were renamed, the pivot was moved onto a new (0.25, 0.20) m rigid standoff, and bob inertia was set to 0.04 kg m^2 so the moment test was nontrivial. No attribution rule changed. At 0.50 s the pivot transfers -1.405025 N m about the carrier COM, balanced by the rail couple. About the bob COM the pivot contributes +0.039512 N m, matching I*z. |
| SharedNode | Adding a second body to the same rigid node still simulates. The probe refuses to allocate other endpoint forces among the two bodies. Their native aggregate cuts do not identify physical source-to-body pairs. |

The checks cover Newton and Euler about each COM, reciprocal forces and moments transported to a common point, rigid-transfer equivalence, joint/guide kinematics, and the assembled planar subsystem balance about a fixed world origin. The largest residual was 4.3e-14 in the relevant channel's SI units. The subsystem uses the aggregate fixed-support cut and gravity, so spring and contact terms are not counted again at that boundary. Constraint reactions are not promoted to applied drives.

## Where automation stops

- **Native evidence:** instance classes, inherited base graph, conditional activation, endpoint pairs, declared port roles and documented frame conventions. Flat equations give node sums, constitutive laws and kinematics. Init XML names signed aliases, and the MAT alias table supplies numeric values. Source and operations metadata witness substitutions. Neither a signed alias nor a node sum identifies which body owns a source.
- **Generic operations:** traverse inheritance, filter conditions, form complete connection sets, sum signed flows, and transport a wrench to a nominated reference by adding r x F. Reciprocal checks and whole-subsystem balances expose double-counting. The scratch pass refuses unsupported body-to-body ownership and only crosses a rigid part with one known upstream port and a matching transported wrench.
- **Class-specific semantics:** the body frame is the COM for these PlanarMechanics bodies; uniform gravity acts there; a spring or damper endpoint contributes the opposite connector flow; a prismatic flange acts along e0; an unactuated revolute carries force through a common pivot; GuideFriction explicitly identifies n0, e0, normal, friction, mode and lift-off. An equivalent wrench point on a prismatic axis or at a transported cut does not reveal a physical contact patch. A plate, flexible part, multi-source cut, general driven joint, or genuinely ambiguous body ownership needs further semantics or a declaration. This probe does not infer arbitrary equations, connector arrays, cyclic bodies, or support topology.

## mech_sb comparison

Read-only reference checkout 8ba3886. `planar_applied_forces.py` retains source IDs and body IDs for particle contributions. `planar_contact_loads.py` records source ID, owner, world application point, explicit moment reference, force or couple, domain obligations and generalized components; its resultant sums the latter. The useful convention is to retain attribution and reference before summing. Modelica already has much of the topology and numeric evidence, so there is no need to transfer mech_sb's solver or its authoring format.

Smallest next test: apply this same cut/reference check to one existing example whose chosen body has an off-COM applied force and a separately applied couple. Require both to be traceable with the existing class and port metadata before considering a reusable rule. Keep ambiguous cuts as aggregate witnesses unless their attribution is declared.
