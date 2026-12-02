"""Reviewed assembly items for the pinned M4 models and compiler.

OMC returns each mixed equation section as one item, including its connections.
Keep these strings fixed so a changed assembly requires review.
"""

AUDITED_EQUATIONS = {
    # Tensions read gear flows. Guards test tautness and capstan traction.
    "Atwood": (
        """Cases.Atwood Equation: connect(left.frame, a.frame_a);
connect(right.frame, b.frame_a);
connect(a.frame_b, ma.frame_a);
connect(b.frame_b, mb.frame_a);
connect(a.flange_a, ga.flangeT);
connect(b.flange_a, gb.flangeT);
connect(ga.flangeR, shaft.flange_a);
connect(gb.flangeR, shaft.flange_b);
connect(bearing.flange_a, shaft.flange_b);
connect(bearing.flange_b, ground.flange);
assert(min(Ta, Tb) > 0, "slack");
assert(max(Ta, Tb) <= exp(mu*Modelica.Constants.pi)*min(Ta, Tb), "sheave slip");""",
        'Cases.Atwood binding: Ta = ga.flangeT.f',
        'Cases.Atwood binding: Tb = gb.flangeT.f',
    ),
    # pull.f commands the counted Force. Gear friction is read only for the rolling guard.
    "PullCylinder": (
        """Cases.PullCylinder Equation: pull.f = 4;
connect(ground.frame, roll.frame_a);
connect(roll.frame_b, hub.frame_a);
connect(roll.flange_a, rolling.flangeT);
connect(roll.flange_a, payout.supportT);
connect(payout.flangeT, pull.flange);
connect(payout.flangeR, cylinder.flange_a);
connect(rolling.flangeR, cylinder.flange_b);
assert(abs(friction) < 0.8*2*9.81, "rolling infeasible");""",
        'Cases.PullCylinder binding: friction = -rolling.flangeT.f',
    ),
    # Wrap and net physical rope power are observables. Both assertions guard contact.
    "SplitSheave": (
        """Cases.SplitSheave Equation: assert(physicalWrap > 0.001 and physicalWrap < 2*Modelica.Constants.pi - 0.001, "physical wrap boundary");
assert(max(incoming.T, outgoing.T) <= exp(0.8*physicalWrap)*min(incoming.T, outgoing.T), "sheave slip");
connect(hub.frame, shaft.frame_a);
connect(shaft.frame_b, wheel.frame_a);
connect(track.frame, a.frame_a);
connect(a.frame_b, left.frame_a);
connect(a.frame_b, incoming.frame_start);
connect(hub.frame, incoming.frame_pulley[1]);
connect(hub.frame, outgoing.frame_pulley[1]);
connect(hub.frame, east.frame_a);
connect(hub.frame, west.frame_a);
connect(east.frame_b, tailA.frame_a);
connect(west.frame_b, tailB.frame_a);
connect(tailA.frame_b, incoming.frame_end);
connect(tailB.frame_b, outgoing.frame_start);
connect(rail.frame, b.frame_a);
connect(b.frame_b, right.frame_a);
connect(b.frame_b, outgoing.frame_end);
connect(tailA.flange_a, ga.flangeT);
connect(tailB.flange_a, gb.flangeT);
connect(ga.flangeR, shaft.flange_a);
connect(gb.flangeR, shaft.flange_a);""",
        'Cases.SplitSheave binding: physicalWrap = incoming.wrap[1] + outgoing.wrap[1] - Modelica.Constants.pi',
        'Cases.SplitSheave binding: ropePower = incoming.T*incoming.u[1, 1]*a.v + outgoing.T*outgoing.u[2, 2]*b.v - 0.25*(outgoing.T - incoming.T)*shaft.w',
    ),
    # Span tensions and physical rope power are observables. Guards test slack and slip.
    "Oblique": (
        """Cases.Oblique Equation: assert(Tright > 0, "slack at hanging end");
assert(max(Tleft, Tright) <= exp(0.8*rope.wrap[2])*min(Tleft, Tright), "sheave slip");
connect(hub.frame, shaft.frame_a);
connect(shaft.frame_b, wheel.frame_a);
connect(track.frame, a.frame_a);
connect(a.frame_b, ma.frame_a);
connect(a.frame_b, rope.frame_start);
connect(idler.frame, rope.frame_pulley[1]);
connect(hub.frame, rope.frame_pulley[2]);
connect(hub.frame, rail.frame_a);
connect(rail.frame_b, b.frame_a);
connect(b.frame_b, rope.frame_end);
connect(b.frame_b, mb.frame_a);
connect(b.flange_a, gear.flangeT);
connect(gear.flangeR, shaft.flange_a);""",
        'Cases.Oblique binding: Tleft = rope.T',
        'Cases.Oblique binding: Tright = rope.T + gear.flangeT.f',
        'Cases.Oblique binding: ropePower = Tleft*rope.u[1, 1]*a.v - Tright*b.v - 0.25*(Tright - Tleft)*shaft.w',
    ),
    # Power and wound length only observe the mechanism.
    "Yoyo": (
        'Cases.Yoyo binding: ropePower = -rope.T*(drop.v + 0.25*shaft.w)',
        'Cases.Yoyo binding: woundLength = rope.L_seg[2] + 0.25*rope.wrap[1]',
    ),
    # drive.tau commands the counted Torque. Tension and power are observables, with a slack guard.
    "Hoist": (
        """Cases.Hoist Equation: drive.tau = torque;
assert(tension > 0, "slack at hoist");
connect(rail.frame, lift.frame_a);
connect(lift.frame_b, load.frame_a);
connect(lift.flange_a, gear.flangeT);
connect(gear.flangeR, drum.flange_a);
connect(drive.flange, drum.flange_b);""",
        'Cases.Hoist binding: tension = -gear.flangeT.f',
        'Cases.Hoist binding: ropePower = tension*(lift.v - 0.25*drum.w)',
    ),
    # Normal force, friction, wound length and power are observables. The assertion guards rolling.
    "Spool": (
        """Cases.Spool Equation: connect(floorRail.frame, roll.frame_a);
connect(roll.frame_b, hub.frame_a);
connect(roll.frame_b, offset.frame_a);
connect(roll.frame_b, rope.frame_pulley[2]);
connect(offset.frame_b, tail.frame_a);
connect(tail.frame_b, rope.frame_end);
connect(tail.flange_a, winding.flangeT);
connect(roll.flange_a, rolling.flangeT);
connect(rolling.flangeR, spool.flange_a);
connect(winding.flangeR, spool.flange_b);
connect(rail.frame, drop.frame_a);
connect(drop.frame_b, load.frame_a);
connect(drop.frame_b, rope.frame_start);
connect(guide.frame, rope.frame_pulley[1]);
assert(normal > 0 and abs(friction) < 0.8*normal, "rolling infeasible");""",
        'Cases.Spool binding: normal = 2*9.81 + rope.T*rope.u[2, 2]',
        'Cases.Spool binding: friction = -rolling.flangeT.f',
        'Cases.Spool binding: woundLength = rope.L_seg[3] + 0.25*rope.wrap[2]',
        'Cases.Spool binding: ropePower = rope.T*(-drop.v - rope.u[2, 1]*roll.v - 0.25*spool.w)',
    ),
}

# Derived cases change parameters or add a supported BearingFriction via connect.
for case in ("Reference", "Bearing", "DryBearing", "HeldBearing"):
    AUDITED_EQUATIONS[case] = AUDITED_EQUATIONS["Atwood"]
AUDITED_EQUATIONS["ElevatedSpool"] = AUDITED_EQUATIONS["Spool"]
