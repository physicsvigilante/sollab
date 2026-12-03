within;
package GuideFrictionSuite
  "Equivalence, closed-form oracle, and refusal qualification suite for Sollab.Mechanics.GuideFriction (zero hand-written EOM)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational;
  import Rot = Modelica.Mechanics.Rotational;
  import Heat = Modelica.Thermal.HeatTransfer.Components;
  import Blocks = Modelica.Blocks.Sources;

  // =========================================================================
  // 1. Fixed Incline: GuideFriction vs Hand-Wired Prismatic + Brake
  // =========================================================================
  model InclineGF
    parameter SI.Angle theta = 0.55;
    parameter Real mu_s = 0.45;
    parameter Real mu_k = 0.25;
    parameter SI.Mass m = 2.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position s0 = 3.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ramp(r = {0.0, 0.0}, phi = theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      useHeatPort = true,
      s(start = s0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(guide.heatPort, cal.port);
  end InclineGF;

  model InclineRaw
    parameter SI.Angle theta = 0.55;
    parameter Real mu_s = 0.45;
    parameter Real mu_k = 0.25;
    parameter SI.Mass m = 2.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position s0 = 3.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ramp(r = {0.0, 0.0}, phi = theta);
    PM.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = s0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true, useHeatPort = true);
    Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
    SI.Force N = (-rail.frame_b.fx) * (-sin(theta)) + (-rail.frame_b.fy) * cos(theta);
    SI.Force f_friction = -brake.f;
  equation
    connect(ramp.frame, rail.frame_a);
    connect(rail.frame_b, blockBody.frame_a);
    connect(rail.flange_a, brake.flange_a);
    connect(rail.support, brake.support);
    connect(brake.heatPort, cal.port);
    brake.f_normalized = N / brake.fn_max;
    assert(N > 0.0, "InclineRaw: non-positive normal");
  end InclineRaw;

  // Same physical incline with reversed rail direction r = {-1, 0} and supportSide = -1
  model InclineRightSideGF
    parameter SI.Angle theta = 0.55;
    parameter Real mu_s = 0.45;
    parameter Real mu_k = 0.25;
    parameter SI.Mass m = 2.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position s0 = -3.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ramp(r = {0.0, 0.0}, phi = theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {-1.0, 0.0}, supportSide = -1, mu_s = mu_s, mu_k = mu_k,
      useHeatPort = true,
      s(start = s0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(guide.heatPort, cal.port);
  end InclineRightSideGF;

  // =========================================================================
  // 2. Moving Free Wedge: Rough Slope on Translating Wedge
  // =========================================================================
  model MovingWedgeGF
    parameter SI.Angle theta = 0.60;
    parameter Real mu_s = 0.30;
    parameter Real mu_k = 0.20;
    parameter SI.Mass M_wedge = 4.0;
    parameter SI.Mass m_block = 1.5;
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ground(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic wedgeRail(
      r = {1.0, 0.0}, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body wedgeBody(m = M_wedge, I = 0.0);
    PM.Parts.FixedRotation slopeRot(alpha = -theta, animate = false);
    Sollab.Mechanics.GuideFriction slopeGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m_block, I = 0.0);
  equation
    connect(ground.frame, wedgeRail.frame_a);
    connect(wedgeRail.frame_b, wedgeBody.frame_a);
    connect(wedgeRail.frame_b, slopeRot.frame_a);
    connect(slopeRot.frame_b, slopeGuide.frame_a);
    connect(slopeGuide.frame_b, blockBody.frame_a);
  end MovingWedgeGF;

  model MovingWedgeRaw
    parameter SI.Angle theta = 0.60;
    parameter Real mu_s = 0.30;
    parameter Real mu_k = 0.20;
    parameter SI.Mass M_wedge = 4.0;
    parameter SI.Mass m_block = 1.5;
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ground(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic wedgeRail(
      r = {1.0, 0.0}, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body wedgeBody(m = M_wedge, I = 0.0);
    PM.Parts.FixedRotation slopeRot(alpha = -theta, animate = false);
    PM.Joints.Prismatic slopeRail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m_block, I = 0.0);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true);
    SI.Force N = (-slopeRail.frame_b.fx) * sin(theta) + (-slopeRail.frame_b.fy) * cos(theta);
    SI.Force f_friction = -brake.f;
  equation
    connect(ground.frame, wedgeRail.frame_a);
    connect(wedgeRail.frame_b, wedgeBody.frame_a);
    connect(wedgeRail.frame_b, slopeRot.frame_a);
    connect(slopeRot.frame_b, slopeRail.frame_a);
    connect(slopeRail.frame_b, blockBody.frame_a);
    connect(slopeRail.flange_a, brake.flange_a);
    connect(slopeRail.support, brake.support);
    brake.f_normalized = N / brake.fn_max;
    assert(N > 0.0, "MovingWedgeRaw: non-positive normal");
  end MovingWedgeRaw;

  // =========================================================================
  // 3. Rotating Planar Guide: Bead on Constant-Omega Arm in 0g
  // =========================================================================
  model RotatingGuideGF
    parameter SI.AngularVelocity omega = 2.0;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Mass m = 1.5;
    parameter SI.Position r0 = 0.5;
    parameter SI.Velocity v0 = 0.4;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0});
    PM.Parts.Fixed pivot(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Revolute hub(
      useFlange = true, animate = false,
      phi(start = 0.0, fixed = true));
    Rot.Sources.ConstantSpeed drive(w_fixed = omega, useSupport = false);
    Sollab.Mechanics.GuideFriction arm(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      s(start = r0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body bead(m = m, I = 0.0);
  equation
    connect(pivot.frame, hub.frame_a);
    connect(drive.flange, hub.flange_a);
    connect(hub.frame_b, arm.frame_a);
    connect(arm.frame_b, bead.frame_a);
  end RotatingGuideGF;

  model RotatingGuideRaw
    parameter SI.AngularVelocity omega = 2.0;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Mass m = 1.5;
    parameter SI.Position r0 = 0.5;
    parameter SI.Velocity v0 = 0.4;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0});
    PM.Parts.Fixed pivot(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Revolute hub(
      useFlange = true, animate = false,
      phi(start = 0.0, fixed = true));
    Rot.Sources.ConstantSpeed drive(w_fixed = omega, useSupport = false);
    PM.Joints.Prismatic arm(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = r0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body bead(m = m, I = 0.0);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true);
    SI.Force N = (-arm.frame_b.fx) * (-sin(hub.phi)) + (-arm.frame_b.fy) * cos(hub.phi);
    SI.Force f_friction = -brake.f;
  equation
    connect(pivot.frame, hub.frame_a);
    connect(drive.flange, hub.flange_a);
    connect(hub.frame_b, arm.frame_a);
    connect(arm.frame_b, bead.frame_a);
    connect(arm.flange_a, brake.flange_a);
    connect(arm.support, brake.support);
    brake.f_normalized = N / brake.fn_max;
    assert(N > 0.0, "RotatingGuideRaw: non-positive normal");
  end RotatingGuideRaw;

  // =========================================================================
  // 4. Block on Plank with Two Rough Interfaces
  // =========================================================================
  model BlockOnPlankGF
    parameter SI.Mass M_plank = 1.0;
    parameter SI.Mass m_block = 2.0;
    parameter Real mu_s1 = 0.12;
    parameter Real mu_k1 = 0.10;
    parameter Real mu_s2 = 0.50;
    parameter Real mu_k2 = 0.50;
    parameter SI.Velocity v0 = 3.0;
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed floorBase(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction floorGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s1, mu_k = mu_k1,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body plank(m = M_plank, I = 0.0);
    Sollab.Mechanics.GuideFriction topGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s2, mu_k = mu_k2,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body topBlock(m = m_block, I = 0.0);
  equation
    connect(floorBase.frame, floorGuide.frame_a);
    connect(floorGuide.frame_b, plank.frame_a);
    connect(floorGuide.frame_b, topGuide.frame_a);
    connect(topGuide.frame_b, topBlock.frame_a);
  end BlockOnPlankGF;

  model BlockOnPlankRaw
    parameter SI.Mass M_plank = 1.0;
    parameter SI.Mass m_block = 2.0;
    parameter Real mu_s1 = 0.12;
    parameter Real mu_k1 = 0.10;
    parameter Real mu_s2 = 0.50;
    parameter Real mu_k2 = 0.50;
    parameter SI.Velocity v0 = 3.0;
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed floorBase(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic floorRail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body plank(m = M_plank, I = 0.0);
    Trans.Components.Brake floorBrake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s1 / mu_k1, cgeo = mu_k1,
      fn_max = 1.0, useSupport = true);
    PM.Joints.Prismatic topRail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body topBlock(m = m_block, I = 0.0);
    Trans.Components.Brake topBrake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s2 / mu_k2, cgeo = mu_k2,
      fn_max = 1.0, useSupport = true);
    SI.Force N1 = -floorRail.frame_b.fy;
    SI.Force N2 = -topRail.frame_b.fy;
    SI.Force f1 = -floorBrake.f;
    SI.Force f2 = -topBrake.f;
  equation
    connect(floorBase.frame, floorRail.frame_a);
    connect(floorRail.frame_b, plank.frame_a);
    connect(floorRail.flange_a, floorBrake.flange_a);
    connect(floorRail.support, floorBrake.support);
    connect(floorRail.frame_b, topRail.frame_a);
    connect(topRail.frame_b, topBlock.frame_a);
    connect(topRail.flange_a, topBrake.flange_a);
    connect(topRail.support, topBrake.support);
    floorBrake.f_normalized = N1 / floorBrake.fn_max;
    topBrake.f_normalized = N2 / topBrake.fn_max;
    assert(N1 > 0.0 and N2 > 0.0, "BlockOnPlankRaw: non-positive normal");
  end BlockOnPlankRaw;

  // =========================================================================
  // 5. Right-Side Support (Ceiling / Underside Pressed Block)
  // =========================================================================
  model CeilingPressGF
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Force F_up = 25.0;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Velocity v0 = 4.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ceiling(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction guide(
      r = {1.0, 0.0}, supportSide = -1, mu_s = mu_s, mu_k = mu_k,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce press(force = {0.0, F_up, 0.0}, animation = false);
  equation
    connect(ceiling.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(press.frame_b, blockBody.frame_a);
  end CeilingPressGF;

  model CeilingPressRaw
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Force F_up = 25.0;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Velocity v0 = 4.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ceiling(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce press(force = {0.0, F_up, 0.0}, animation = false);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true);
    SI.Force N = rail.frame_b.fy; // (-frame_b.fy)*(-1) for downward -y normal
    SI.Force f_friction = -brake.f;
  equation
    connect(ceiling.frame, rail.frame_a);
    connect(rail.frame_b, blockBody.frame_a);
    connect(press.frame_b, blockBody.frame_a);
    connect(rail.flange_a, brake.flange_a);
    connect(rail.support, brake.support);
    brake.f_normalized = N / brake.fn_max;
    assert(N > 0.0, "CeilingPressRaw: non-positive normal");
  end CeilingPressRaw;

  // =========================================================================
  // 6. Rough -> Smooth Switch (Time-Triggered & Position-Triggered)
  // =========================================================================
  model RoughToSmoothStepGF
    parameter SI.Mass m = 2.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Velocity v0 = 5.0;
    parameter SI.Time t_switch = 0.5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed floorBase(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction guide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      useRoughSwitch = true,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Blocks.BooleanStep stepSwitch(startTime = t_switch, startValue = true);
  equation
    connect(floorBase.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(stepSwitch.y, guide.isRough);
  end RoughToSmoothStepGF;

  model RoughToSmoothStepRaw
    parameter SI.Mass m = 2.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    parameter SI.Velocity v0 = 5.0;
    parameter SI.Time t_switch = 0.5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed floorBase(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true);
    SI.Force N = -rail.frame_b.fy;
    SI.Force f_friction = -brake.f;
  equation
    connect(floorBase.frame, rail.frame_a);
    connect(rail.frame_b, blockBody.frame_a);
    connect(rail.flange_a, brake.flange_a);
    connect(rail.support, brake.support);
    brake.f_normalized = if time < t_switch then N / brake.fn_max else 0.0;
    assert(N > 0.0, "RoughToSmoothStepRaw: non-positive normal");
  end RoughToSmoothStepRaw;

  model RoughToSmoothPosGF
    parameter SI.Angle theta = 0.55;
    parameter SI.Mass m = 1.5;
    parameter SI.Acceleration g = 9.81;
    parameter Real mu_s = 0.30;
    parameter Real mu_k = 0.20;
    parameter SI.Length L_rough = 1.2;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ramp(r = {0.0, 0.0}, phi = -theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      useRoughSwitch = true,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    guide.isRough = guide.s < L_rough;
  end RoughToSmoothPosGF;

  model RoughToSmoothPosRaw
    parameter SI.Angle theta = 0.55;
    parameter SI.Mass m = 1.5;
    parameter SI.Acceleration g = 9.81;
    parameter Real mu_s = 0.30;
    parameter Real mu_k = 0.20;
    parameter SI.Length L_rough = 1.2;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed ramp(r = {0.0, 0.0}, phi = -theta);
    PM.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = mu_s / mu_k, cgeo = mu_k,
      fn_max = 1.0, useSupport = true);
    SI.Force N = (-rail.frame_b.fx) * sin(theta) + (-rail.frame_b.fy) * cos(theta);
    SI.Force f_friction = -brake.f;
  equation
    connect(ramp.frame, rail.frame_a);
    connect(rail.frame_b, blockBody.frame_a);
    connect(rail.flange_a, brake.flange_a);
    connect(rail.support, brake.support);
    brake.f_normalized = if rail.s < L_rough then N / brake.fn_max else 0.0;
    assert(N > 0.0, "RoughToSmoothPosRaw: non-positive normal");
  end RoughToSmoothPosRaw;

  // =========================================================================
  // 7. Lift-Off Refusal (Init, Runtime Assert, Runtime Terminate, Indicator)
  // =========================================================================
  model LiftOffAssertGF
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real liftRate = 20.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed base(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction rampLiftGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = true, stopOnRefusal = false,
      s(start = 0.0, fixed = true), v(start = 2.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, liftRate * time, 0.0}, animation = false);
  equation
    connect(base.frame, rampLiftGuide.frame_a);
    connect(rampLiftGuide.frame_b, blockBody.frame_a);
    connect(lift.frame_b, blockBody.frame_a);
  end LiftOffAssertGF;

  model LiftOffTermGF
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real liftRate = 20.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed base(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction termLiftGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = true, stopOnRefusal = true,
      s(start = 0.0, fixed = true), v(start = 2.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, liftRate * time, 0.0}, animation = false);
  equation
    connect(base.frame, termLiftGuide.frame_a);
    connect(termLiftGuide.frame_b, blockBody.frame_a);
    connect(lift.frame_b, blockBody.frame_a);
  end LiftOffTermGF;

  model LiftOffInitGF
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81});
    PM.Parts.Fixed base(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction initLiftGuide(
      r = {1.0, 0.0}, supportSide = -1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = true, stopOnRefusal = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = 1.0, I = 0.0);
  equation
    connect(base.frame, initLiftGuide.frame_a);
    connect(initLiftGuide.frame_b, blockBody.frame_a);
  end LiftOffInitGF;

  model LiftOffIndicatorGF
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real liftRate = 20.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed base(r = {0.0, 0.0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction indLiftGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = false,
      s(start = 0.0, fixed = true), v(start = 2.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, liftRate * time, 0.0}, animation = false);
  equation
    connect(base.frame, indLiftGuide.frame_a);
    connect(indLiftGuide.frame_b, blockBody.frame_a);
    connect(lift.frame_b, blockBody.frame_a);
  end LiftOffIndicatorGF;

  model LiftOffIndicatorRaw
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter Real liftRate = 20.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g});
    PM.Parts.Fixed base(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true, animate = false,
      s(start = 0.0, fixed = true), v(start = 2.0, fixed = true));
    PM.Parts.Body blockBody(m = m, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, liftRate * time, 0.0}, animation = false);
    Trans.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0], peak = 0.3 / 0.2, cgeo = 0.2,
      fn_max = 1.0, useSupport = true);
    SI.Force N = -rail.frame_b.fy;
    SI.Force f_friction = -brake.f;
  equation
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, blockBody.frame_a);
    connect(lift.frame_b, blockBody.frame_a);
    connect(rail.flange_a, brake.flange_a);
    connect(rail.support, brake.support);
    brake.f_normalized = N / brake.fn_max;
  end LiftOffIndicatorRaw;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")));
end GuideFrictionSuite;
