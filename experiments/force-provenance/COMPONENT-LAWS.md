# Native local laws, connections and applicability

Exploratory reproduction on Sollab d2d586e with OMC 1.28-dev and MSL 4.1.0. The fixture preserves the Original and Modified values from the LocalLaws study, promotes physical dimensions and coefficients to independent Real parameters, and adds a damper reconnection. The Python probe uses a once-per-class transcription of the Spring, Damper and Mass roles, including the inherited flange relations. OMC supplies native equations and numeric witnesses. See [INDEX.md](INDEX.md) for toolchain pins and the numeric comparison.

## Native evidence

Source inventory, verbatim from getNthEquation (semicolons included):

```modelica
f = c*(s_rel - s_rel0);
f = d*v_rel;
s_rel = flange_b.s - flange_a.s;
flange_b.f = f;
flange_a.f = -f;
flange_a.s = s - L/2;
flange_b.s = s + L/2;
m*a = flange_a.f + flange_b.f;
```

The source rows belong to Spring, Damper, their PartialCompliant bases, PartialRigid and Mass, respectively. The OMC class listings identify the MSL classes that supply those rows. getModelInstance retains types, parameter bindings, extends and endpoint identities. Here the inherited and direct connections must both be traversed. No source equation string was parsed or passed to SymPy.

Flat, backEnd, and stateSpace MathML all succeeded and kept the selected spring/damper constitutive rows in these models. For example Modified-flat.xml contains `link.f = link.c * (link.s_rel - link.s_rel0)` with structured ci identifiers and arithmetic operators in the MathML child. It also rewrites some connector balances using component force names, rather than preserving every original flange as an explicit solve variable. Operations JSON and signed aliases locate such changes. The init XML shows first.flange_b.f as a negated alias of link.f and second.flange_a.f as a positive alias. All selected force and position channels resolved from the MAT alias table.

The existing native_symbolic helper reads all three force and acceleration systems from the same OMC export in the compiler's chosen state coordinates. Agreement with the OMC result channels is a same-solve consistency check. Every requested independent top-level physical parameter remained changeable and symbolic, including both finite lengths. Component-local rest parameters such as anchor.s_rel0 were dependent bindings and were not returned by the helper's relation lookup. The backend force relation explicitly uses top-level rest instead. This is dependency substitution and an accessor limit, not evidence that the rest setting was numerically folded away. In the original case, body length can drop out of the dynamic balance in the relative-extension coordinate while still shifting the physical flange location. Compiler-selected coordinates and actor/receiver semantics are separate.

## Physically labelled result

The class-specific probe transcribes the above six roles once: fixed point, mass centre and signed half-length, relative displacement or velocity, local spring or damper law, signed port flow, and body mass balance. Generic graph logic walks inherited connection sets and requires one known physical anchor per endpoint. The force applied to a receiver is the negative of the source flange flow. This role mapping is the tradeoff with the backend extractor: the latter expands arbitrary supported scalar assignments, while the former keeps the local physical meaning and explicitly names the receiving port.

For the reversed link, its b port is attached to first.flange_b and its a port to second.flange_a. In human shorthand with centre coordinates x1, x2, the transcribed f_link is kc*(x1+L1/2-x2+L2/2-restc). The first body receives -f_link at x1+L1/2, the second receives +f_link at x2-L2/2. At 0.50 s these receiver forces are +1.733341 N and -1.733341 N. The common 1-D axis gives no moment arm perpendicular to the force, but treating the attachment positions as the centres would give the wrong spring extension.

DamperMoved reconnects only drag.flange_b, from first.flange_a to second.flange_b. The same graph rules move the force to x2+L2/2 and the second Newton balance. At 0.50 s the force on the second mass is +0.292946 N. OMC also switches the compiler-selected position state from second.s to first.s while retaining the damper relative states. Native force channels, body m*a and signed attachment coordinates agree with the labelled expressions to round-off. A separately written textbook ODE integrated from the authored initial values matches native centre displacement and velocity to at most 4.20e-9 in their respective SI units. These are checks on these runs, not a general admissibility result for arbitrary parameter changes.

## Applicability boundary

The MovingWedgeGF control is exported from the repository fixture. The regime study fingerprints the loaded MSL Brake/PartialFriction and GuideFriction listings. GuideFriction declares `f_friction = -brake.f;`, `mode = brake.mode;` and `liftOff = N <= normalTol;`, with a latched refusal outside when. The brake's locked branch solves sa as a reaction, with the stick threshold f0_max=peak*f0 and start/pre(mode) events. The sliding branch uses the signed table-derived mu and cgeo*fn. The free branch returns zero when fn <= 0, but the GuideFriction wrapper can refuse that state to prevent interpreting an ideal bilateral constraint as viable contact. The transformed regular equation retains a locked/free/sliding conditional and the lift-off assignment can be replaced by a generated when-condition symbol. Branch applicability also needs velocity, normal, and event-side evidence. The prior sampled run showed why mode=0 at release alone is insufficient.

The existing native_symbolic helper refuses that export: "Event indicators, time events, external objects or inputs". The event boundary also refuses the guarded RopeRest export and keeps both controls outside symbolic evaluation. Table lookups, when, and guards are native evidence. No trajectory validity follows from reading a guard. Likewise the graph rule refuses shared or unrecognized receiving anchors rather than distributing an aggregate cut. Existing ledger roles and applicability audits complement the physical reading, but do not reconstruct the source-labelled force laws.

The smallest workable generalization is a typed, source-linked identification of the local constitutive row and its applicability, alongside existing graph endpoints. The observed MathML arithmetic is already structured enough for these selected rows. Row ownership, inherited semantics, guard meaning and receiver ownership are the missing pieces. There is no reason from this test to add a general parser.

## Reproduction

Run the component-law pair with the same output directory as described in [INDEX.md](INDEX.md). The export also builds the MovingWedgeGF and RopeRest refusal controls. Native artifacts and component-results.json are written to that directory.
