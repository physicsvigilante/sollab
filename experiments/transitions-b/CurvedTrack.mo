
package CurvedTrack
  import P = PlanarMechanics;
  import R = Modelica.Mechanics.Rotational;
  import T = Modelica.Mechanics.Translational;
  import SI = Modelica.Units.SI;
  import WorldFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB;

  partial model CircularGuide
    parameter SI.Acceleration g = 9.81;
    parameter SI.Length radius = 2, r = 0.3;
    parameter SI.Mass m = 1.5;
    parameter SI.Inertia I = m*r^2/2;
    parameter SI.Angle q0 = -0.4;
    parameter SI.AngularVelocity w0 = 0;
    final parameter SI.Length arm = radius-r;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Fixed center;
    P.Joints.Revolute orbit(useFlange = true, stateSelect = StateSelect.always,
      phi(start = q0, fixed = true), w(start = w0, fixed = true));
    P.Parts.FixedTranslation offset(r = {0,-arm});
    SI.Force N, traction;
  initial equation
    assert(arm > 0 and N > 0, "Requires a concave track and positive initial normal load");
  equation
    connect(center.frame, orbit.frame_a);
    connect(orbit.frame_b, offset.frame_a);
    when N <= 0 then
      terminate("circular contact unloaded");
    end when;
  end CircularGuide;

  model SlidingBead
    "Load-dependent kinetic friction for a point mass inside a circular guide."
    extends CircularGuide(r = 0, q0 = -0.7, w0 = 0.6);
    parameter Real mu = 0.15;
    P.Parts.Body bead(m = m, I = 0);
    R.Components.Brake brake(mu_pos = [0,mu; 10,mu], cgeo = arm, fn_max = m*g);
  equation
    connect(offset.frame_b, bead.frame_a);
    connect(orbit.flange_a, brake.flange_a);
    N = {-sin(orbit.phi),cos(orbit.phi)} * {bead.frame_a.fx,bead.frame_a.fy};
    traction = {cos(orbit.phi),sin(orbit.phi)} * {bead.frame_a.fx,bead.frame_a.fy};
    brake.f_normalized = N/brake.fn_max;
  end SlidingBead;

  partial model DiskGuide
    extends CircularGuide;
    parameter SI.AngularVelocity spin0 = 4;
    parameter Boolean fixSpin = true annotation(Evaluate = true);
    P.Joints.Revolute spinRel(useFlange = true,
      phi(start = 0, fixed = fixSpin), w(start = spin0, fixed = fixSpin));
    P.Parts.Body disk(m = m, I = I);
    R.Components.IdealGear gear(ratio = -radius/r);
    SI.Velocity slip = radius*orbit.w + r*spinRel.w;
  equation
    connect(offset.frame_b, spinRel.frame_a);
    connect(spinRel.frame_b, disk.frame_a);
    connect(spinRel.flange_a, gear.flange_a);
    N = {-sin(orbit.phi),cos(orbit.phi)} * {disk.frame_a.fx,disk.frame_a.fy};
    traction = {cos(orbit.phi),sin(orbit.phi)} * {disk.frame_a.fx,disk.frame_a.fy};
  end DiskGuide;

  model SlipToRoll
    "Brake acts on an ideal geared difference of orbit and relative spin."
    extends DiskGuide;
    parameter Real muK = 0.22, muS = 0.45;
    R.Components.Brake brake(useSupport = true, mu_pos = [0,muK; 10,muK],
      peak = muS/muK, cgeo = radius, fn_max = m*g);
  equation
    connect(gear.flange_b, brake.flange_a);
    connect(orbit.flange_a, brake.support);
    brake.f_normalized = N/brake.fn_max;
  end SlipToRoll;

  model BowlRim
    "Pure rolling to the end of an open lower hemisphere, then release at the rim."
    extends DiskGuide(q0 = 0, w0 = 5, fixSpin = false);
    parameter Real muS = 0.65;
    SI.Force reserve = muS*N - abs(traction);
  initial equation
    assert(reserve > 0, "Insufficient static friction at the initial pose");
  equation
    connect(gear.flange_b, orbit.flange_a);
    when reserve <= 0 then
      terminate("lost rolling traction");
    end when;
    when orbit.phi >= Modelica.Constants.pi/2 then
      terminate("bowl rim exit");
    end when;
  end BowlRim;

  model Flight
    "Unconstrained continuation of a finite-inertia body after support is removed."
    parameter SI.Mass m = 1.5;
    parameter SI.Inertia I = 0.0675;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position x0 = 1.7, y0 = 0;
    parameter SI.Velocity vx0 = 0, vy0 = 1;
    parameter SI.Angle phi0 = 0;
    parameter SI.AngularVelocity w0 = 0;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Body freeBody(m = m, I = I, r(start = {x0,y0}, fixed = {true,true}),
      v(start = {vx0,vy0}, fixed = {true,true}), phi(start = phi0, fixed = true),
      w(start = w0, fixed = true));
  end Flight;

  model SupportMargin
    "Virtual holding wrench for comparing the sliding and tipping thresholds."
    parameter SI.Mass m = 3;
    parameter SI.Length halfWidth = 0.3, halfHeight = 0.55, height = 0.8;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Force push = 8;
    parameter Real mu = 0.5;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Fixed floor;
    P.Parts.FixedTranslation cm(r = {0,halfHeight}), application(r = {0,height});
    P.Parts.Body box(m = m, I = m*(halfWidth^2+halfHeight^2)/3);
    P.Sources.WorldForce applied(resolveInFrame = WorldFrame.world);
    SI.Force N = -floor.frame.fy;
    SI.Force Ft = -floor.frame.fx;
    SI.Position pressureCenter = -floor.frame.t/N;
    SI.Length tipMargin = halfWidth - abs(pressureCenter);
    SI.Force slipMargin = mu*N - abs(Ft);
  equation
    connect(floor.frame, cm.frame_a);
    connect(floor.frame, application.frame_a);
    connect(cm.frame_b, box.frame_a);
    connect(application.frame_b, applied.frame_b);
    applied.force = {push,0,0};
  end SupportMargin;

  partial model CornerBody
    parameter SI.Mass m = 3;
    parameter SI.Length a = 0.3, b = 0.55;
    parameter SI.Inertia I = m*(a^2+b^2)/3;
    parameter SI.Acceleration g = 9.81;
    parameter Real muS = 0.25, muK = 0.15;
    parameter SI.Angle q0 = -0.75;
    parameter SI.AngularVelocity w0 = -2.6;
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Fixed floor;
    P.Joints.Revolute hinge(stateSelect = StateSelect.always,
      phi(start = q0, fixed = true), w(start = w0, fixed = true));
    P.Parts.FixedTranslation cm(r = {-a,b});
    P.Parts.Body box(m = m, I = I);
    SI.Force N = box.frame_a.fy;
    SI.Force Ft = box.frame_a.fx;
    SI.Force reserve = muS*N - abs(Ft);
  initial equation
    assert(N > 0 and q0 < 0 and q0 > -Modelica.Constants.pi/2,
      "Requires a loaded, isolated lower corner");
  equation
    connect(hinge.frame_b, cm.frame_a);
    connect(cm.frame_b, box.frame_a);
    when hinge.phi <= -Modelica.Constants.pi/2 or hinge.phi >= 0 then
      terminate("second corner contact");
    end when;
  end CornerBody;

  model CornerPivot
    "Stationary corner while the no-slip reaction lies in the Coulomb cone."
    extends CornerBody;
  initial equation
    assert(reserve > 0, "Corner cannot start in static contact");
  equation
    connect(floor.frame, hinge.frame_a);
    when reserve <= 0 then
      terminate("corner static margin exhausted");
    end when;
    when N <= 0 then
      terminate("corner support unloaded");
    end when;
  end CornerPivot;

  model CornerSlide
    "The same corner slides on the floor, then leaves when its normal load vanishes."
    extends CornerBody(q0 = -1.2, w0 = 4.4);
    parameter SI.Velocity u0 = -1;
    T.Components.Brake brake(mu_pos = [0,muK; 10,muK],
      peak = muS/muK, cgeo = 1, fn_max = m*g);
    P.Joints.Prismatic corner(useFlange = true, r = {1,0}, stateSelect = StateSelect.always,
      s(start = 0, fixed = true), v(start = u0, fixed = true));
    SI.Length dx = box.r[1]-corner.s;
    SI.Length dy = box.r[2];
    Real normalReserve(unit = "kg.m2") = I + m*dx*(dx+muK*dy*sign(corner.v));
  initial equation
    assert(normalReserve > 0, "Ill-posed sliding normal reaction at entry");
  equation
    connect(floor.frame, corner.frame_a);
    connect(corner.frame_b, hinge.frame_a);
    connect(corner.flange_a, brake.flange_a);
    brake.f_normalized = N/brake.fn_max;
    when normalReserve <= 0 then
      terminate("ill-posed sliding normal reaction");
    end when;
    when N <= 0 then
      terminate("sliding corner detached");
    end when;
  end CornerSlide;
end CurvedTrack;
