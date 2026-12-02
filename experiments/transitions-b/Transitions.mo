
package Transitions
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;

  model CircleFlight
    "Free flight after a vertical string slackens, ending at outward full extension."
    parameter SI.Length L = 1;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position x0 = sqrt(8)/3, y0 = 1/3;
    parameter SI.Velocity vx0 = -0.6027713773341709, vy0 = 1.7048949136725895;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Body bob(m = 1, I = 0, r(start = {x0,y0}, fixed = {true,true}),
      v(start = {vx0,vy0}, fixed = {true,true}), phi(start = 0, fixed = true),
      w(start = 0, fixed = true));
    SI.Length distance = sqrt(bob.r * bob.r);
    SI.Velocity radialSpeed = bob.r * bob.v / distance;
    discrete Boolean armed(start = false, fixed = true);
  equation
    when distance < L - 1e-5 then
      armed = true;
    end when;
    when armed and distance >= L and radialSpeed > 0 then
      terminate("outward full extension");
    end when;
  end CircleFlight;

  model CircleCaught
    "Fixed-length successor, initialized on the lower branch with tangent velocity."
    parameter SI.Length L = 1;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position x0 = 0, y0 = -1;
    parameter SI.Velocity vx0 = 1;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Fixed pivot;
    P.Parts.Body bob(m = 1, I = 0, r(start = {x0,y0}, fixed = {true,true}),
      v(start = {vx0,0}, fixed = {true,false}), phi(start = 0, fixed = true),
      w(start = 0, fixed = true));
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = true, animate = false, allowZeroTension = true, stopAtDomainBoundary = true);
  initial equation
    assert(abs(rope.L0 - L) < 1e-7, "Capture pose must match the string length");
  equation
    connect(pivot.frame, rope.frame_start);
    connect(rope.frame_end, bob.frame_a);
  end CircleCaught;

  model PendulumStrike
    "Two frictionless bobs with retained revolute constraints and a conjugate impact port."
    parameter SI.Length L = 1.2, diameter = 0.25;
    parameter SI.Mass mA = 1, mB = 2;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Angle qA = -0.2, qB = 0;
    parameter SI.AngularVelocity wA = 2, wB = 0;
    parameter Boolean detect = true;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Fixed baseA, baseB(r = {diameter,0});
    P.Joints.Revolute a(phi(start = qA, fixed = true), w(start = wA, fixed = true),
      stateSelect = StateSelect.always);
    P.Joints.Revolute b(phi(start = qB, fixed = true), w(start = wB, fixed = true),
      stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armA(r = {0,-L}), armB(r = {0,-L});
    P.Parts.Body bobA(m = mA, I = 0), bobB(m = mB, I = 0);
    P.Sources.WorldForce forceA(resolveInFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
    P.Sources.WorldForce forceB(resolveInFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
    input SI.Force push;
    SI.Length offset[2] = bobB.r - bobA.r;
    SI.Length distance = sqrt(offset * offset);
    Real normal[2] = offset / distance;
    output SI.Velocity rate = normal * (bobB.v - bobA.v);
    SI.Force tensionA = {-sin(a.phi),cos(a.phi)} * {bobA.frame_a.fx,bobA.frame_a.fy};
    SI.Force tensionB = {-sin(b.phi),cos(b.phi)} * {bobB.frame_a.fx,bobB.frame_a.fy};
  equation
    connect(baseA.frame, a.frame_a);
    connect(baseB.frame, b.frame_a);
    connect(a.frame_b, armA.frame_a);
    connect(b.frame_b, armB.frame_a);
    connect(armA.frame_b, bobA.frame_a);
    connect(armB.frame_b, bobB.frame_a);
    connect(bobA.frame_a, forceA.frame_b);
    connect(bobB.frame_a, forceB.frame_b);
    forceA.force = {-push*normal[1],-push*normal[2],0};
    forceB.force = {push*normal[1],push*normal[2],0};
    when detect and distance <= diameter and rate < 0 then
      terminate("pendulum strike");
    end when;
  end PendulumStrike;

  model ChainPickup
    "One-dimensional intake of initially stationary links with uniform line density."
    parameter SI.LinearDensity lambda = 0.8;
    parameter SI.Length inventory = 4;
    Sollab.Mechanics.OpenMass1D moving(m0 = 1.2, v0 = 2.5);
  equation
    moving.v_stream = 0;
    moving.q = lambda * max(moving.v, 0);
    when moving.s >= inventory then
      terminate("pickup inventory exhausted");
    end when;
  end ChainPickup;
end Transitions;
