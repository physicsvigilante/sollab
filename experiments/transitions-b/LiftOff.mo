package LiftOff
  "Theme B Recipe 1: Unilateral lift-off (1-D wall spring-block via a two-phase restart and ElastoGap; and 2-D ledge launch)."
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SI = Modelica.Units.SI;

  // --- 1A: Two-phase exact wall spring-block lift-off ---
  model WallTwoPhase_P1
    "Phase 1: block A held against unilateral wall at x = 0 while compressed spring drives block B right."
    parameter SI.Mass mA = 2.0;
    parameter SI.Mass mB = 3.0;
    parameter SI.TranslationalSpringConstant k = 50.0;
    parameter SI.Length L0 = 1.0;
    parameter SI.Length delta0 = 0.4;
    T.Components.Fixed wall(s0 = 0.0);
    T.Components.Spring spring(c = k, s_rel0 = L0);
    T.Components.Mass b(m = mB, s(start = L0 - delta0, fixed = true), v(start = 0.0, fixed = true));
    SI.Position xA = 0.0;
    SI.Velocity vA = 0.0;
    SI.Force N_wall = -wall.flange.f "Compressive normal force exerted by wall on block A (> 0 in contact)";
  equation
    connect(wall.flange, spring.flange_a);
    connect(spring.flange_b, b.flange_a);
    when N_wall <= 0.0 then
      terminate("wall lift-off");
    end when;
  end WallTwoPhase_P1;

  model WallTwoPhase_P2
    "Phase 2: free two-block spring-coupled motion after wall lift-off."
    parameter SI.Mass mA = 2.0;
    parameter SI.Mass mB = 3.0;
    parameter SI.TranslationalSpringConstant k = 50.0;
    parameter SI.Length L0 = 1.0;
    parameter SI.Position xA0 = 0.0;
    parameter SI.Velocity vA0 = 0.0;
    parameter SI.Position xB0 = 1.0;
    parameter SI.Velocity vB0 = 0.4 * sqrt(50.0 / 3.0);
    T.Components.Mass a(m = mA, s(start = xA0, fixed = true), v(start = vA0, fixed = true));
    T.Components.Spring spring(c = k, s_rel0 = L0);
    T.Components.Mass b(m = mB, s(start = xB0, fixed = true), v(start = vB0, fixed = true));
  equation
    connect(a.flange_b, spring.flange_a);
    connect(spring.flange_b, b.flange_a);
  end WallTwoPhase_P2;

  // --- 1B: Single-model compliant wall ---
  model WallElastoGap
    "Single-model passive unilateral wall via MSL ElastoGap (zero custom equations)."
    parameter SI.Mass mA = 2.0;
    parameter SI.Mass mB = 3.0;
    parameter SI.TranslationalSpringConstant k = 50.0;
    parameter SI.Length L0 = 1.0;
    parameter SI.Length delta0 = 0.4;
    parameter SI.TranslationalSpringConstant wallStiffness = 1e6;
    parameter SI.Position xA_eq = -(k * delta0) / wallStiffness;
    T.Components.Fixed wall(s0 = 0.0);
    T.Components.ElastoGap gap(s_rel0 = 0.0, c = wallStiffness, s_ref = 1.0, n = 1.0, d = 0.0);
    T.Components.Mass a(m = mA, s(start = xA_eq, fixed = true), v(start = 0.0, fixed = true));
    T.Components.Spring spring(c = k, s_rel0 = L0);
    T.Components.Mass b(m = mB, s(start = L0 - delta0 + xA_eq, fixed = true), v(start = 0.0, fixed = true));
  equation
    connect(wall.flange, gap.flange_a);
    connect(gap.flange_b, a.flange_a);
    connect(a.flange_b, spring.flange_a);
    connect(spring.flange_b, b.flange_a);
  end WallElastoGap;

  // --- 1C: 2-D Ledge Launch (sliding on rough finite table -> free flight to floor) ---
  model LedgeSlide
    "Phase 1: block sliding across rough horizontal ledge of height H and length x_edge."
    parameter SI.Mass m = 2.0;
    parameter SI.Inertia I = 0.1;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Length H = 2.0;
    parameter SI.Length x_edge = 1.5;
    parameter SI.Velocity v0 = 3.0;
    parameter Real mu = 0.15;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed tableOrigin(r = {0.0, H});
    P.Joints.Prismatic rail(
      r = {1.0, 0.0}, useFlange = true,
      s(start = 0.0, fixed = true), v(start = v0, fixed = true),
      stateSelect = StateSelect.always);
    P.Parts.Body slider(m = m, I = I);
    T.Components.SupportFriction friction(
      useSupport = false,
      f_pos = [0.0, mu * m * g; 10.0, mu * m * g],
      peak = 1.0,
      v_small = 1e-4);
  equation
    connect(tableOrigin.frame, rail.frame_a);
    connect(rail.frame_b, slider.frame_a);
    connect(rail.flange_a, friction.flange_a);
    when rail.s >= x_edge then
      terminate("ledge exit");
    end when;
  end LedgeSlide;

  model LedgeFlight
    "Phase 2: free 2-D ballistic flight after leaving ledge until floor contact y = 0."
    parameter SI.Mass m = 2.0;
    parameter SI.Inertia I = 0.1;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position x0 = 1.5;
    parameter SI.Position y0 = 2.0;
    parameter SI.Velocity vx0 = 2.14;
    parameter SI.Velocity vy0 = 0.0;
    parameter SI.Angle phi0 = 0.0;
    parameter SI.AngularVelocity w0 = 0.0;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Body slider(
      m = m, I = I,
      r(start = {x0, y0}, fixed = {true, true}),
      v(start = {vx0, vy0}, fixed = {true, true}),
      phi(start = phi0, fixed = true),
      w(start = w0, fixed = true));
  equation
    when slider.r[2] <= 0.0 then
      terminate("ground impact");
    end when;
  end LedgeFlight;
end LiftOff;
