package SollabRope
  "Exploratory vertically-guided oblique rope prototypes (known wrap-cut and implicit-rail limits; superseded by Milestone 1 Sollab.Ropes.PlanarRope)"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Modelica.Math.{atan2, acos, cos, sin};
  import Modelica.Constants.pi;

  // Reusable native visualizers from Sollab PulleyLab (experiments 09 & 10)
  model RodView "A native cylinder between two authored points"
    input SI.Position A[3];
    input SI.Position B[3];
    parameter SI.Radius radius = 0.012;
    parameter Integer rgb[3] = {225, 157, 44};
    Shape tube(shapeType = "cylinder", r = A,
      lengthDirection = (B - A) / Modelica.Math.Vectors.length(B - A),
      widthDirection = {0, 0, 1}, length = Modelica.Math.Vectors.length(B - A),
      width = 2 * radius, height = 2 * radius, color = rgb);
  end RodView;

  model SheaveView "Sheave presentation with a rotating material marker"
    parameter SI.Radius R = 0.28 "Ideal rope centerline radius";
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

  model ArcWrapView "Curved rope wrap over a pulley from thetaIn to thetaOut with sense s"
    parameter SI.Radius R = 0.28;
    parameter Real s = 1 "1 = CCW, -1 = CW";
    parameter Integer nArc = 12;
    parameter SI.Radius radius = 0.012;
    parameter Integer rgb[3] = {225, 157, 44};
    input SI.Position center[2];
    input SI.Angle thetaIn;
    input SI.Angle wrap;
    RodView seg[nArc](each radius = radius, each rgb = rgb);
  equation
    for j in 1:nArc loop
      seg[j].A = {center[1] + R * cos(thetaIn + s * wrap * (j - 1) / nArc),
                  center[2] + R * sin(thetaIn + s * wrap * (j - 1) / nArc), 0};
      seg[j].B = {center[1] + R * cos(thetaIn + s * wrap * j / nArc),
                  center[2] + R * sin(thetaIn + s * wrap * j / nArc), 0};
    end for;
  end ArcWrapView;

  // Reusable native Modelica tangent & wrap-angle functions
  function pointToPulleyTangent "Tangent angle on pulley (C, R) entered from point P with wrap sense s"
    input SI.Position P[2];
    input SI.Position C[2];
    input SI.Radius R;
    input Real s;
    output SI.Angle theta;
    output SI.Position T[2];
  protected
    Real dx = C[1] - P[1];
    Real dy = C[2] - P[2];
    Real d = sqrt(dx * dx + dy * dy);
    Real alpha = atan2(dy, dx);
    Real beta = acos(R / d);
  algorithm
    theta := alpha + pi + s * beta;
    T := {C[1] + R * cos(theta), C[2] + R * sin(theta)};
  end pointToPulleyTangent;

  function pulleyToPointTangent "Tangent angle on pulley (C, R) leaving toward point P with wrap sense s"
    input SI.Position C[2];
    input SI.Radius R;
    input Real s;
    input SI.Position P[2];
    output SI.Angle theta;
    output SI.Position T[2];
  protected
    Real dx = P[1] - C[1];
    Real dy = P[2] - C[2];
    Real d = sqrt(dx * dx + dy * dy);
    Real alpha = atan2(dy, dx);
    Real beta = acos(R / d);
  algorithm
    theta := alpha - s * beta;
    T := {C[1] + R * cos(theta), C[2] + R * sin(theta)};
  end pulleyToPointTangent;

  function commonTangent "Common tangent between pulley 1 (C1, R1, s1) and pulley 2 (C2, R2, s2)"
    input SI.Position C1[2];
    input SI.Radius R1;
    input Real s1;
    input SI.Position C2[2];
    input SI.Radius R2;
    input Real s2;
    output SI.Angle theta1;
    output SI.Angle theta2;
    output SI.Position T1[2];
    output SI.Position T2[2];
  protected
    Real dx = C2[1] - C1[1];
    Real dy = C2[2] - C1[2];
    Real d = sqrt(dx * dx + dy * dy);
    Real alpha = atan2(dy, dx);
    Real beta = acos((R1 - s1 * s2 * R2) / d);
  algorithm
    theta1 := alpha - s1 * beta;
    theta2 := if s1 * s2 > 0 then theta1 else theta1 + pi;
    T1 := {C1[1] + R1 * cos(theta1), C1[2] + R1 * sin(theta1)};
    T2 := {C2[1] + R2 * cos(theta2), C2[2] + R2 * sin(theta2)};
  end commonTangent;

  function wrapAngle "Directed wrap angle from thetaIn to thetaOut in sense s in (0, 2*pi)"
    input SI.Angle thetaIn;
    input SI.Angle thetaOut;
    input Real s;
    output SI.Angle wrap;
  protected
    Real raw = s * (thetaOut - thetaIn);
    Real wrapped = atan2(sin(raw), cos(raw));
  algorithm
    wrap := if wrapped < 0 then wrapped + 2 * pi else wrapped;
  end wrapAngle;

  function unitVec "2D unit vector from A to B"
    input SI.Position A[2];
    input SI.Position B[2];
    output Real u[2];
    output SI.Length len;
  algorithm
    len := sqrt((B[1] - A[1])^2 + (B[2] - A[2])^2);
    u := {(B[1] - A[1]) / len, (B[2] - A[2]) / len};
  end unitVec;

  // Step 1: Two pulleys with oblique string segments
  model TwoPulleyOblique
    parameter SI.Mass m1 = 1.6 "Hanging mass on left oblique segment";
    parameter SI.Mass m2 = 2.4 "Movable pulley 2 mass";
    parameter SI.Radius R1 = 0.35 "Fixed pulley 1 radius";
    parameter SI.Radius R2 = 0.25 "Movable pulley 2 radius";
    parameter SI.Position C1[2] = {0.0, 2.8} "Fixed pulley 1 center";
    parameter SI.Position A_end[2] = {2.4, 2.6} "Fixed right anchor";
    parameter SI.Position y1_0 = 1.3 "Initial y of mass 1";
    parameter SI.Position x2 = 1.1 "Horizontal rail of pulley 2";
    parameter SI.Position y2_0 = 1.4 "Initial y of pulley 2";
    parameter SI.Acceleration g = 9.81;

    SI.Position y1(start = y1_0, fixed = true);
    SI.Velocity v1(start = 0, fixed = true);
    SI.Position y2(start = y2_0, fixed = true);
    SI.Velocity v2(start = 0, fixed = true);
    SI.Force T(start = 15);

    SI.Position P1[2] = {-1.0, y1};
    SI.Position C2[2] = {x2, y2};

    SI.Angle th1_in, th1_out, th2_in, th2_out;
    SI.Position T1_in[2], T1_out[2], T2_in[2], T2_out[2];
    SI.Angle wrap1, wrap2;
    Real u1[2], u12[2], u2[2];
    SI.Length L1, L12, L2, L_total;
    parameter SI.Length L0 = computeLength(R1, R2, C1, A_end, {-1.0, y1_0}, {x2, y2_0});

    function computeLength
      input SI.Radius R1, R2;
      input SI.Position C1[2], A_end[2], P1[2], C2[2];
      output SI.Length L;
    protected
      SI.Angle a1, a2, b1, b2, w1, w2;
      SI.Position p1[2], p2[2], q1[2], q2[2];
      Real u[2];
      SI.Length s1, s2, s3;
    algorithm
      (a1, p1) := pointToPulleyTangent(P1, C1, R1, -1);
      (a2, b1, p2, q1) := commonTangent(C1, R1, -1, C2, R2, 1);
      (b2, q2) := pulleyToPointTangent(C2, R2, 1, A_end);
      w1 := wrapAngle(a1, a2, -1);
      w2 := wrapAngle(b1, b2, 1);
      (u, s1) := unitVec(P1, p1);
      (u, s2) := unitVec(p2, q1);
      (u, s3) := unitVec(q2, A_end);
      L := s1 + R1 * w1 + s2 + R2 * w2 + s3;
    end computeLength;

    // Visualizations
    SheaveView sheave1(R = R1, center = C1, phi = 0, w = 0, rgb = {92, 113, 139});
    SheaveView sheave2(R = R2, center = C2, phi = 0, w = 0, rgb = {42, 132, 188});
    RodView seg1(A = {P1[1], P1[2], 0}, B = {T1_in[1], T1_in[2], 0});
    RodView seg12(A = {T1_out[1], T1_out[2], 0}, B = {T2_in[1], T2_in[2], 0});
    RodView seg2(A = {T2_out[1], T2_out[2], 0}, B = {A_end[1], A_end[2], 0});
    ArcWrapView arc1(R = R1, s = -1, center = C1, thetaIn = th1_in, wrap = wrap1);
    ArcWrapView arc2(R = R2, s = 1, center = C2, thetaIn = th2_in, wrap = wrap2);
    // Advanced.Shape box is centered in widthDirection={0,1,0}, so top face is at r[2] + width/2 = P1[2]
    Shape mass1Box(shapeType = "box", r = {P1[1] - 0.14, P1[2] - 0.12, 0}, length = 0.28, width = 0.24, height = 0.20, color = {191, 93, 58});
    Shape mass2Box(shapeType = "box", r = {C2[1] - 0.16, C2[2] - R2 - 0.28, 0}, length = 0.32, width = 0.24, height = 0.20, color = {60, 126, 186});
    Shape anchorPin(shapeType = "sphere", r = {A_end[1], A_end[2], 0}, length = 0.1, width = 0.1, height = 0.1, color = {100, 115, 132});

  equation
    (th1_in, T1_in) = pointToPulleyTangent(P1, C1, R1, -1);
    (th1_out, th2_in, T1_out, T2_in) = commonTangent(C1, R1, -1, C2, R2, 1);
    (th2_out, T2_out) = pulleyToPointTangent(C2, R2, 1, A_end);
    wrap1 = wrapAngle(th1_in, th1_out, -1);
    wrap2 = wrapAngle(th2_in, th2_out, 1);
    (u1, L1) = unitVec(P1, T1_in);
    (u12, L12) = unitVec(T1_out, T2_in);
    (u2, L2) = unitVec(T2_out, A_end);
    L_total = L1 + R1 * wrap1 + L12 + R2 * wrap2 + L2;
    L_total = L0;

    der(y1) = v1;
    der(y2) = v2;
    m1 * der(v1) = T * u1[2] - m1 * g;
    m2 * der(v2) = T * (-u12[2] + u2[2]) - m2 * g;

    annotation(
      uses(Modelica(version = "4.1.0")),
      experiment(StartTime = 0, StopTime = 2.0, Interval = 0.01, Tolerance = 1e-08));
  end TwoPulleyOblique;

  // Step 2: Three fixed + three movable pulleys, unequal radii, different heights, oblique segments
  model SixPulleyOblique
    constant Integer N = 6;
    parameter SI.Mass m0 = 2.1 "Hanging mass at rope start";
    parameter SI.Mass m_mov[3] = {1.7, 2.2, 1.6} "Masses of movable pulleys 2, 4, 6";
    parameter SI.Radius R[N] = {0.34, 0.24, 0.28, 0.22, 0.32, 0.26} "Pulley radii (alternating fixed/movable)";
    parameter Real s[N] = {-1, 1, -1, 1, -1, 1} "Wrap sense: -1=CW, +1=CCW";
    parameter SI.Position C_fix[3, 2] = {{0.0, 3.6}, {2.1, 3.2}, {4.2, 3.9}} "Fixed pulley centers (1, 3, 5)";
    parameter SI.Position x_mov[3] = {1.1, 3.2, 5.3} "Horizontal positions of movable pulleys (2, 4, 6)";
    parameter SI.Position y_mov0[3] = {1.5, 1.2, 1.7} "Initial heights of movable pulleys (2, 4, 6)";
    parameter SI.Position x0 = -0.9 "Horizontal position of hanging mass m0";
    parameter SI.Position y0_start = 1.6 "Initial height of hanging mass m0";
    parameter SI.Position A_end[2] = {6.3, 3.4} "Fixed right rope anchor";
    parameter SI.Acceleration g = 9.81;

    SI.Position y0(start = y0_start, fixed = false, stateSelect = StateSelect.avoid);
    SI.Velocity v0(start = 0, fixed = false, stateSelect = StateSelect.avoid);
    SI.Position y_mov[3](start = y_mov0, each fixed = true, each stateSelect = StateSelect.always);
    SI.Velocity v_mov[3](each start = 0, each fixed = true, each stateSelect = StateSelect.always);
    SI.Force T(start = 15);

    SI.Position P_start[2] = {x0, y0};
    SI.Position C[N, 2];
    SI.Angle th_in[N], th_out[N], wrap[N];
    SI.Position T_in[N, 2], T_out[N, 2];
    SI.Position segA[N + 1, 2], segB[N + 1, 2];
    Real u[N + 1, 2];
    SI.Length L_seg[N + 1];
    SI.Length L_total;
    parameter SI.Length L0 = computeLength6(R, s, C_fix, x_mov, y_mov0, {x0, y0_start}, A_end);

    function computeLength6
      input SI.Radius R[N];
      input Real s[N];
      input SI.Position C_fix[3, 2];
      input SI.Position x_mov[3], y_mov0[3], P_start[2], A_end[2];
      output SI.Length L;
    protected
      SI.Position C[N, 2], Tin[N, 2], Tout[N, 2], A[2], B[2];
      SI.Angle ti[N], to[N];
      Real u[2];
      SI.Length ls;
    algorithm
      for k in 1:3 loop
        C[2 * k - 1, :] := C_fix[k, :];
        C[2 * k, :] := {x_mov[k], y_mov0[k]};
      end for;
      (ti[1], Tin[1, :]) := pointToPulleyTangent(P_start, C[1, :], R[1], s[1]);
      for i in 1:N - 1 loop
        (to[i], ti[i + 1], Tout[i, :], Tin[i + 1, :]) := commonTangent(C[i, :], R[i], s[i], C[i + 1, :], R[i + 1], s[i + 1]);
      end for;
      (to[N], Tout[N, :]) := pulleyToPointTangent(C[N, :], R[N], s[N], A_end);
      L := 0;
      for i in 1:N + 1 loop
        A := if i == 1 then P_start else Tout[i - 1, :];
        B := if i == N + 1 then A_end else Tin[i, :];
        (u, ls) := unitVec(A, B);
        L := L + ls;
      end for;
      for i in 1:N loop
        L := L + R[i] * wrapAngle(ti[i], to[i], s[i]);
      end for;
    end computeLength6;

    // Automatic native visualization
    SheaveView sheaves[N](R = R,
      rgb = {{92, 113, 139}, {42, 132, 188}, {92, 113, 139}, {42, 132, 188}, {92, 113, 139}, {42, 132, 188}});
    RodView segs[N + 1];
    ArcWrapView arcs[N](R = R, s = s, each nArc = 10);
    // Advanced.Shape box is centered in widthDirection={0,1,0}, so top face is at r[2] + width/2 = y0
    Shape mass0Box(shapeType = "box", r = {x0 - 0.14, y0 - 0.12, 0}, length = 0.28, width = 0.24, height = 0.20, color = {191, 93, 58});
    Shape movBox[3](r = {{x_mov[1] - 0.15, y_mov[1] - R[2] - 0.24, 0}, {x_mov[2] - 0.15, y_mov[2] - R[4] - 0.24, 0}, {x_mov[3] - 0.15, y_mov[3] - R[6] - 0.24, 0}}, each shapeType = "box", each length = 0.30, each width = 0.22, each height = 0.18, each color = {60, 126, 186});
    Shape ceilingBars[3](r = {{C_fix[1, 1] - 0.22, C_fix[1, 2] + R[1] + 0.08, -0.07}, {C_fix[2, 1] - 0.22, C_fix[2, 2] + R[3] + 0.08, -0.07}, {C_fix[3, 1] - 0.22, C_fix[3, 2] + R[5] + 0.08, -0.07}}, each shapeType = "box", each length = 0.44, each width = 0.08, each height = 0.14, each color = {100, 115, 132});
    Shape anchorPin(shapeType = "sphere", r = {A_end[1], A_end[2], 0}, length = 0.10, width = 0.10, height = 0.10, color = {100, 115, 132});

  equation
    for k in 1:3 loop
      C[2 * k - 1, :] = C_fix[k, :];
      C[2 * k, :] = {x_mov[k], y_mov[k]};
    end for;

    (th_in[1], T_in[1, :]) = pointToPulleyTangent(P_start, C[1, :], R[1], s[1]);
    for i in 1:N - 1 loop
      (th_out[i], th_in[i + 1], T_out[i, :], T_in[i + 1, :]) = commonTangent(C[i, :], R[i], s[i], C[i + 1, :], R[i + 1], s[i + 1]);
    end for;
    (th_out[N], T_out[N, :]) = pulleyToPointTangent(C[N, :], R[N], s[N], A_end);

    for i in 1:N loop
      wrap[i] = wrapAngle(th_in[i], th_out[i], s[i]);
      sheaves[i].center = C[i, :];
      sheaves[i].phi = 0;
      sheaves[i].w = 0;
      arcs[i].center = C[i, :];
      arcs[i].thetaIn = th_in[i];
      arcs[i].wrap = wrap[i];
    end for;

    for i in 1:N + 1 loop
      segA[i, :] = if i == 1 then P_start else T_out[i - 1, :];
      segB[i, :] = if i == N + 1 then A_end else T_in[i, :];
      (u[i, :], L_seg[i]) = unitVec(segA[i, :], segB[i, :]);
      segs[i].A = {segA[i, 1], segA[i, 2], 0};
      segs[i].B = {segB[i, 1], segB[i, 2], 0};
    end for;

    L_total = sum(L_seg) + sum(R[i] * wrap[i] for i in 1:N);
    L_total = L0;

    der(y0) = v0;
    m0 * der(v0) = T * u[1, 2] - m0 * g;
    for k in 1:3 loop
      der(y_mov[k]) = v_mov[k];
      m_mov[k] * der(v_mov[k]) = T * (-u[2 * k, 2] + u[2 * k + 1, 2]) - m_mov[k] * g;
    end for;

    annotation(
      uses(Modelica(version = "4.1.0")),
      experiment(StartTime = 0, StopTime = 1.1, Interval = 0.01, Tolerance = 1e-08));
  end SixPulleyOblique;
end SollabRope;
