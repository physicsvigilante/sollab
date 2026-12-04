within;
package HeldOutIncline
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Tr = Modelica.Mechanics.Translational.Components;

  model InclineBase
    parameter SI.Angle theta = 28 * Modelica.Constants.pi / 180;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Mass m1 = 2.4;
    parameter SI.Inertia I1 = 0.05;
    parameter SI.Mass m3 = 0.8;
    parameter SI.Inertia I3 = 0.02;
    parameter SI.Length h_n = 0.12;
    parameter SI.Mass m2 = 4.2;
    parameter SI.Inertia I2 = 0.03;
    parameter Real mu_s = 0.38;
    parameter Real mu_k = 0.24;
    parameter SI.TranslationalSpringConstant k = 22.0;
    parameter SI.Position s_rel0 = 0.0;
    parameter SI.Position s0 = 0.30;
    parameter SI.Radius R = 0.22;
    parameter SI.Length Dp = 3.2;
    parameter SI.Length L_drop = 1.6;

    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed inclineBase(r = {0, 0}, phi = 0);
    Sollab.Mechanics.GuideFriction inclineGuide(
      r = {cos(theta), sin(theta)},
      supportSide = 1,
      mu_s = mu_s,
      mu_k = mu_k,
      useFlange = true,
      animate = false,
      s(start = s0, fixed = true),
      v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m1, I = I1, animate = false);
    PM.Parts.FixedTranslation payloadOffset(
      r = {-h_n * sin(theta), h_n * cos(theta)},
      animate = false);
    PM.Parts.Body payload(m = m3, I = I3, animate = false);
    Tr.Spring inclineSpring(c = k, s_rel0 = s_rel0);
    PM.Parts.Fixed pulleyMount(
      r = {Dp * cos(theta) + R * sin(theta), Dp * sin(theta) - R * cos(theta)});
    PM.Parts.Fixed hangingBase(
      r = {Dp * cos(theta) + R * sin(theta) + R, Dp * sin(theta) - R * cos(theta) - L_drop});
    PM.Joints.Prismatic hangingGuide(
      r = {0, -1},
      animate = false,
      s(start = 0.0, fixed = true),
      v(start = 0.0, fixed = false));
    PM.Parts.Body hanging(m = m2, I = I2, animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {R}, s = {-1}, animate = false);
  equation
    connect(inclineBase.frame, inclineGuide.frame_a);
    connect(inclineGuide.frame_b, blockBody.frame_a);
    connect(blockBody.frame_a, payloadOffset.frame_a);
    connect(payloadOffset.frame_b, payload.frame_a);
    connect(inclineGuide.support, inclineSpring.flange_a);
    connect(inclineGuide.flange_a, inclineSpring.flange_b);
    connect(blockBody.frame_a, rope.frame_start);
    connect(pulleyMount.frame, rope.frame_pulley[1]);
    connect(hangingBase.frame, hangingGuide.frame_a);
    connect(hangingGuide.frame_b, hanging.frame_a);
    connect(hanging.frame_a, rope.frame_end);
  end InclineBase;

  model Slide
    extends InclineBase(m2 = 4.2);
  end Slide;

  model Stick
    extends InclineBase(m2 = 2.6);
  end Stick;
end HeldOutIncline;
