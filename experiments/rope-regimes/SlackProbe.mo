package SlackProbe
  "Where a taut PlanarRope stops when its tension reaches zero (Sollab-owned probe, no user model)"
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;

  model Tether
    "A body held on a rail by a direct rope to a fixed anchor; the outward pull F0 - ramp*time
     crosses zero at t* = F0/ramp, so the required tension T = F0 - ramp*time does too"
    parameter Real F0(unit = "N") = 4;
    parameter Real ramp(unit = "N/s") = 2;
    parameter Boolean stop = false "PlanarRope.stopAtDomainBoundary";
    inner P.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    P.Parts.Fixed anchor;
    P.Joints.Prismatic rail(r = {1, 0}, s(start = 3.0), useFlange = true);
    P.Parts.Body mass(m = 1.0, I = 0.0, enableGravity = false);
    T.Sources.Force pull;
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = 3.0,
      animate = false, stopAtDomainBoundary = stop);
  equation
    pull.f = F0 - ramp*time;
    connect(anchor.frame, rail.frame_a);
    connect(rail.frame_b, mass.frame_a);
    connect(pull.flange, rail.flange_a);
    connect(anchor.frame, rope.frame_start);
    connect(mass.frame_a, rope.frame_end);
  end Tether;

  model TetherStop
    extends Tether(stop = true);
  end TetherStop;
end SlackProbe;
