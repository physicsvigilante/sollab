package StickingMerge
  "Theme B Recipe 2: Inelastic sticking capture (e = 0) with composite-inertia handoff (particle-to-pivoted-rod and ballistic pendulum)."
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;

  // --- 2A: Particle sticking to a hanging uniform pivoted rod ---
  model RodCapturePhase1
    "Phase 1: hanging uniform rod at rest; particle approaches horizontally at depth d."
    parameter SI.Mass m_rod = 3.0;
    parameter SI.Length L_rod = 1.2;
    parameter SI.Inertia I_rod = m_rod * L_rod ^ 2 / 12.0;
    parameter SI.Mass m_part = 1.0;
    parameter SI.Length d_hit = 0.9;
    parameter SI.Position x0 = -1.2;
    parameter SI.Velocity v0 = 6.0;
    parameter SI.Acceleration g = 9.81;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot(r = {0.0, 0.0});
    P.Joints.Revolute hinge(phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armRod(r = {0.0, -0.5 * L_rod});
    P.Parts.Body rod(m = m_rod, I = I_rod);
    P.Parts.Fixed railBase(r = {0.0, -d_hit});
    P.Joints.Prismatic rail(r = {1.0, 0.0},
                            s(start = x0, fixed = true), v(start = v0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.Body particle(m = m_part, I = 0.0);
  equation
    connect(pivot.frame, hinge.frame_a);
    connect(hinge.frame_b, armRod.frame_a);
    connect(armRod.frame_b, rod.frame_a);
    connect(railBase.frame, rail.frame_a);
    connect(rail.frame_b, particle.frame_a);
    when rail.s >= 0.0 then
      terminate("sticking capture");
    end when;
  end RodCapturePhase1;

  model RodCapturePhase2Composite
    "Phase 2 (composite rigid body): merged (M_comp, I_CM_comp, r_CM) swinging from pivot."
    parameter SI.Mass M_comp = 4.0;
    parameter SI.Inertia I_CM_comp = 0.4275;
    parameter SI.Length r_CM = 0.675;
    parameter SI.Angle phi0 = 0.0;
    parameter SI.AngularVelocity w0 = 2.4;
    parameter SI.Acceleration g = 9.81;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot(r = {0.0, 0.0});
    P.Joints.Revolute hinge(phi(start = phi0, fixed = true), w(start = w0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armCM(r = {0.0, -r_CM});
    P.Parts.Body composite(m = M_comp, I = I_CM_comp);
  equation
    connect(pivot.frame, hinge.frame_a);
    connect(hinge.frame_b, armCM.frame_a);
    connect(armCM.frame_b, composite.frame_a);
  end RodCapturePhase2Composite;

  model RodCapturePhase2Bolted
    "Independent cross-check: both original bodies bolted directly to the same Revolute hinge."
    parameter SI.Mass m_rod = 3.0;
    parameter SI.Length L_rod = 1.2;
    parameter SI.Inertia I_rod = m_rod * L_rod ^ 2 / 12.0;
    parameter SI.Mass m_part = 1.0;
    parameter SI.Length d_hit = 0.9;
    parameter SI.Angle phi0 = 0.0;
    parameter SI.AngularVelocity w0 = 2.4;
    parameter SI.Acceleration g = 9.81;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot(r = {0.0, 0.0});
    P.Joints.Revolute hinge(phi(start = phi0, fixed = true), w(start = w0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armRod(r = {0.0, -0.5 * L_rod});
    P.Parts.FixedTranslation armPart(r = {0.0, -d_hit});
    P.Parts.Body rod(m = m_rod, I = I_rod);
    P.Parts.Body particle(m = m_part, I = 0.0);
  equation
    connect(pivot.frame, hinge.frame_a);
    connect(hinge.frame_b, armRod.frame_a);
    connect(armRod.frame_b, rod.frame_a);
    connect(hinge.frame_b, armPart.frame_a);
    connect(armPart.frame_b, particle.frame_a);
  end RodCapturePhase2Bolted;

  // --- 2B: Ballistic pendulum (bullet embedding in suspended physical block) ---
  model BallisticPhase1
    "Phase 1: bullet approaches hanging pendulum block horizontally at depth L."
    parameter SI.Mass m_bullet = 0.05;
    parameter SI.Mass m_block = 1.95;
    parameter SI.Inertia I_block = 0.02;
    parameter SI.Length L = 1.5;
    parameter SI.Position x0 = -2.0;
    parameter SI.Velocity v0 = 100.0;
    parameter SI.Acceleration g = 9.81;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot(r = {0.0, 0.0});
    P.Joints.Revolute hinge(phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armBlock(r = {0.0, -L});
    P.Parts.Body bob(m = m_block, I = I_block);
    P.Parts.Fixed railBase(r = {0.0, -L});
    P.Joints.Prismatic rail(r = {1.0, 0.0},
                            s(start = x0, fixed = true), v(start = v0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.Body bullet(m = m_bullet, I = 0.0);
  equation
    connect(pivot.frame, hinge.frame_a);
    connect(hinge.frame_b, armBlock.frame_a);
    connect(armBlock.frame_b, bob.frame_a);
    connect(railBase.frame, rail.frame_a);
    connect(rail.frame_b, bullet.frame_a);
    when rail.s >= 0.0 then
      terminate("bullet capture");
    end when;
  end BallisticPhase1;

  model BallisticPhase2
    "Phase 2: composite bullet+block swinging up to peak (w <= 0)."
    parameter SI.Mass M_comp = 2.0;
    parameter SI.Inertia I_CM_comp = 0.02;
    parameter SI.Length r_CM = 1.5;
    parameter SI.Angle phi0 = 0.0;
    parameter SI.AngularVelocity w0 = 1.65929203539823;
    parameter SI.Acceleration g = 9.81;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot(r = {0.0, 0.0});
    P.Joints.Revolute hinge(phi(start = phi0, fixed = true), w(start = w0, fixed = true),
                            stateSelect = StateSelect.always);
    P.Parts.FixedTranslation armCM(r = {0.0, -r_CM});
    P.Parts.Body composite(m = M_comp, I = I_CM_comp);
  equation
    connect(pivot.frame, hinge.frame_a);
    connect(hinge.frame_b, armCM.frame_a);
    connect(armCM.frame_b, composite.frame_a);
    when time > 1e-4 and hinge.w <= 0.0 then
      terminate("peak height");
    end when;
  end BallisticPhase2;
end StickingMerge;
