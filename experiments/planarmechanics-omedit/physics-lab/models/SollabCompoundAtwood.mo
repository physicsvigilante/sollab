model SollabCompoundAtwood
  "Compound Atwood machine with finite pulley rotational inertias (I1=0.02, I2=0.015 kg*m^2); distinct from lab/10 massless IdealRope"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Modelica.Constants.pi;

  parameter SI.Mass m1 = 3.2 "Left mass on fixed pulley P1";
  parameter SI.Mass m_p2 = 0.4 "Mass of movable pulley P2";
  parameter SI.Mass m2 = 1.6 "Left mass on movable pulley P2";
  parameter SI.Mass m3 = 1.2 "Right mass on movable pulley P2";
  parameter SI.Length R1 = 0.35 "Radius of fixed pulley P1";
  parameter SI.Length R2 = 0.25 "Radius of movable pulley P2";

  // Reusable native visual components from Sollab experiments 09 & 10 (PulleyLab & CompoundAtwood)
  model RodView
    input SI.Position A[3];
    input SI.Position B[3];
    parameter SI.Radius radius = 0.009;
    parameter Integer rgb[3] = {225, 157, 44};
    Shape tube(shapeType = "cylinder", r = A,
      lengthDirection = (B - A) / Modelica.Math.Vectors.length(B - A),
      widthDirection = {0, 0, 1}, length = Modelica.Math.Vectors.length(B - A),
      width = 2 * radius, height = 2 * radius, color = rgb);
  end RodView;

  model SheaveView
    parameter SI.Radius R = 0.28;
    input SI.Position center[2];
    input SI.Angle phi;
    input SI.AngularVelocity w;
    parameter Integer rgb[3] = {80, 135, 195};
    Shape disc(shapeType = "cylinder", r = {center[1], center[2], -0.07},
      lengthDirection = {0, 0, 1}, widthDirection = {1, 0, 0},
      length = 0.14, width = 2 * (R - 0.012), height = 2 * (R - 0.012), color = rgb);
    Shape marker(shapeType = "box", r = {center[1], center[2], 0.08},
      R = Frames.planarRotation({0, 0, 1}, phi, w),
      length = 0.82 * R, width = 0.026, height = 0.016, color = {248, 248, 248});
  end SheaveView;

  model OverheadRopeView
    parameter SI.Radius R = 0.28;
    parameter Integer nArc = 12;
    parameter Integer ropeRGB[3] = {225, 157, 44};
    parameter Integer wheelRGB[3] = {92, 113, 139};
    input SI.Position center[2];
    input SI.Position yLeft, yRight;
    input SI.Angle phi;
    input SI.AngularVelocity w;
    SheaveView wheel(R = R, center = center, phi = phi, w = w, rgb = wheelRGB);
    RodView leftLeg(rgb = ropeRGB, A = {center[1] - R, yLeft, 0}, B = {center[1] - R, center[2], 0});
    RodView rightLeg(rgb = ropeRGB, A = {center[1] + R, center[2], 0}, B = {center[1] + R, yRight, 0});
    RodView wrap[nArc](each rgb = ropeRGB);
  equation
    for j in 1:nArc loop
      wrap[j].A = {center[1] - R * cos(pi * (j - 1) / nArc), center[2] + R * sin(pi * (j - 1) / nArc), 0};
      wrap[j].B = {center[1] - R * cos(pi * j / nArc), center[2] + R * sin(pi * j / nArc), 0};
    end for;
  end OverheadRopeView;

  model WeightView
    input SI.Position x, yTop;
    parameter Integer rgb[3] = {191, 93, 58};
    // Advanced.Shape box is centered along widthDirection={0,1,0}, so top face is at r[2] + width/2 = yTop
    Shape solid(shapeType = "box", r = {x - 0.16, yTop - 0.18, 0},
      length = 0.32, width = 0.36, height = 0.22, color = rgb);
  end WeightView;

  // Physics model (PlanarMechanics + MSL IdealGearR2T), with built-in guide/joint shapes hidden
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = false, animateGravity = false);
  PlanarMechanics.Parts.Fixed ceilingAnchor(r = {0, 3.2});

  PlanarMechanics.Joints.Revolute sheave1(useFlange = true, phi.start = 0, w.start = 0, animate = false);
  PlanarMechanics.Parts.Body p1Inertia(m = 0, I = 0.02, animate = false);
  PlanarMechanics.Parts.FixedTranslation arm1L(r = {-R1, -1.5}, animate = false);
  PlanarMechanics.Parts.FixedTranslation arm1R(r = {R1, -1.5}, animate = false);

  PlanarMechanics.Joints.Prismatic drop1(useFlange = true, r = {0, -1}, s.start = 0, v.start = 0, animate = false);
  PlanarMechanics.Parts.Body body1(m = m1, I = 0, animate = false);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T gear1(ratio = 1 / R1);

  PlanarMechanics.Joints.Prismatic dropP2(useFlange = true, r = {0, -1}, s.start = 0, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Parts.Body bodyP2(m = m_p2, I = 0, animate = false);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T gearP2(ratio = -1 / R1);

  PlanarMechanics.Joints.Revolute sheave2(useFlange = true, phi.start = 0, w.start = 0, animate = false);
  PlanarMechanics.Parts.Body p2Inertia(m = 0, I = 0.015, animate = false);
  PlanarMechanics.Parts.FixedTranslation arm2L(r = {-R2, -1.2}, animate = false);
  PlanarMechanics.Parts.FixedTranslation arm2R(r = {R2, -1.2}, animate = false);

  PlanarMechanics.Joints.Prismatic drop2(useFlange = true, r = {0, -1}, s.start = 0, v.start = 0, animate = false);
  PlanarMechanics.Parts.Body body2(m = m2, I = 0, animate = false);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T gear2(ratio = 1 / R2);

  PlanarMechanics.Joints.Prismatic drop3(useFlange = true, r = {0, -1}, s.start = 0, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Parts.Body body3(m = m3, I = 0, animate = false);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T gear3(ratio = -1 / R2);

  // Native pulley, rope, mount, and mass visualizations
  SI.Position y1 = 3.2 - 1.5 - drop1.s;
  SI.Position yP2 = 3.2 - 1.5 - dropP2.s;
  SI.Position y2 = yP2 - 1.2 - drop2.s;
  SI.Position y3 = yP2 - 1.2 - drop3.s;

  OverheadRopeView topRope(R = R1, center = {0, 3.2}, yLeft = y1,
    yRight = yP2 + R2 + 0.14, phi = -sheave1.phi, w = -sheave1.w);
  OverheadRopeView bottomRope(R = R2, center = {R1, yP2}, yLeft = y2, yRight = y3,
    phi = -sheave2.phi, w = -sheave2.w, ropeRGB = {35, 154, 120}, wheelRGB = {42, 132, 188});

  WeightView weight1(x = -R1, yTop = y1, rgb = {191, 93, 58});
  WeightView weight2(x = R1 - R2, yTop = y2, rgb = {60, 126, 186});
  WeightView weight3(x = R1 + R2, yTop = y3, rgb = {128, 89, 173});

  Shape ceilingBar(shapeType = "box", r = {-0.7, 3.2 + R1 + 0.18, -0.14},
    length = 1.6, width = 0.10, height = 0.20, color = {100, 115, 132});
  RodView fixedMount(radius = 0.022, rgb = {100, 115, 132},
    A = {0, 3.2, -0.14}, B = {0, 3.2 + R1 + 0.18, -0.14});
  RodView hangerStem(radius = 0.022, rgb = {100, 115, 132},
    A = {R1, yP2, -0.14}, B = {R1, yP2 + R2 + 0.14, -0.14});
  RodView hangerEye(radius = 0.022, rgb = {100, 115, 132},
    A = {R1, yP2 + R2 + 0.14, -0.14}, B = {R1, yP2 + R2 + 0.14, 0});

equation
  connect(ceilingAnchor.frame, sheave1.frame_a);
  connect(sheave1.frame_b, p1Inertia.frame_a);
  connect(ceilingAnchor.frame, arm1L.frame_a);
  connect(arm1L.frame_b, drop1.frame_a);
  connect(drop1.frame_b, body1.frame_a);
  connect(sheave1.flange_a, gear1.flangeR);
  connect(drop1.flange_a, gear1.flangeT);

  connect(ceilingAnchor.frame, arm1R.frame_a);
  connect(arm1R.frame_b, dropP2.frame_a);
  connect(dropP2.frame_b, bodyP2.frame_a);
  connect(sheave1.flange_a, gearP2.flangeR);
  connect(dropP2.flange_a, gearP2.flangeT);

  connect(dropP2.frame_b, sheave2.frame_a);
  connect(sheave2.frame_b, p2Inertia.frame_a);
  connect(dropP2.frame_b, arm2L.frame_a);
  connect(arm2L.frame_b, drop2.frame_a);
  connect(drop2.frame_b, body2.frame_a);
  connect(sheave2.flange_a, gear2.flangeR);
  connect(drop2.flange_a, gear2.flangeT);

  connect(dropP2.frame_b, arm2R.frame_a);
  connect(arm2R.frame_b, drop3.frame_a);
  connect(drop3.frame_b, body3.frame_a);
  connect(sheave2.flange_a, gear3.flangeR);
  connect(drop3.flange_a, gear3.flangeT);

  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.2, Interval = 0.005, Tolerance = 1e-08));
end SollabCompoundAtwood;
