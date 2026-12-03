package LumpedString "1-D lumped continuum chains (native Mass/Spring arrays): standing modes, half-mass free end, matched damper Z0, and two-segment junction"
  import SI = Modelica.Units.SI;

  model FixedFixed "Fixed-fixed 1-D lumped string with N interior masses and N+1 springs"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Length L = 1.0;
    parameter SI.LinearDensity mu = 0.01;
    parameter SI.Force T = 100.0;
    parameter SI.Position u1_start = 0.0 "Optional initial displacement of masses[1] for energy-ledger run";
    final parameter SI.Length dx = L / (N + 1);
    final parameter SI.Mass m_cell = mu * dx;
    final parameter SI.TranslationalSpringConstant k_cell = T / dx;

    Modelica.Mechanics.Translational.Components.Fixed wallLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Fixed wallRight(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass masses[N](
      each m = m_cell,
      s(start = {if i == 1 then u1_start else 0.0 for i in 1:N}, each fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N + 1](
      each c = k_cell,
      each s_rel0 = 0.0);
  equation
    connect(wallLeft.flange, springs[1].flange_a);
    connect(springs[1].flange_b, masses[1].flange_a);
    for i in 1:N - 1 loop
      connect(masses[i].flange_b, springs[i + 1].flange_a);
      connect(springs[i + 1].flange_b, masses[i + 1].flange_a);
    end for;
    connect(masses[N].flange_b, springs[N + 1].flange_a);
    connect(springs[N + 1].flange_b, wallRight.flange);
  end FixedFixed;

  model FixedFree "Fixed-free 1-D lumped string with N masses (half-mass at free end) and N springs"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Length L = 1.0;
    parameter SI.LinearDensity mu = 0.01;
    parameter SI.Force T = 100.0;
    final parameter SI.Length dx = L / N;
    final parameter SI.Mass m_cell = mu * dx;
    final parameter SI.TranslationalSpringConstant k_cell = T / dx;

    Modelica.Mechanics.Translational.Components.Fixed wallLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass masses[N](
      m = {if i < N then m_cell else 0.5 * m_cell for i in 1:N},
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N](
      each c = k_cell,
      each s_rel0 = 0.0);
  equation
    connect(wallLeft.flange, springs[1].flange_a);
    connect(springs[1].flange_b, masses[1].flange_a);
    for i in 1:N - 1 loop
      connect(masses[i].flange_b, springs[i + 1].flange_a);
      connect(springs[i + 1].flange_b, masses[i + 1].flange_a);
    end for;
  end FixedFree;

  model MatchedTermination "Lumped string terminated by a matched damper Z0 = sqrt(T*mu) for non-reflecting end"
    parameter Integer N = 32 annotation(Evaluate = true);
    parameter SI.Length L = 1.0;
    parameter SI.LinearDensity mu = 0.01;
    parameter SI.Force T = 100.0;
    parameter SI.TranslationalDampingConstant d_end = 1.0 "End damper (matched Z0 = sqrt(T*mu) = 1.0 N*s/m)";
    parameter SI.Force F_amp = 1.0;
    parameter SI.Time t_pulse = 0.004;
    final parameter SI.Length dx = L / (N - 1) "N endpoint-inclusive nodes span N-1 segments of total length L";
    final parameter SI.Mass m_cell = mu * dx;
    final parameter SI.TranslationalSpringConstant k_cell = T / dx;

    Modelica.Mechanics.Translational.Components.Fixed wallRight(s0 = 0.0);
    Modelica.Mechanics.Translational.Sources.Force drive;
    Modelica.Mechanics.Translational.Components.Mass masses[N](
      m = {if i == 1 or i == N then 0.5 * m_cell else m_cell for i in 1:N},
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N - 1](
      each c = k_cell,
      each s_rel0 = 0.0);
    Modelica.Mechanics.Translational.Components.Damper absorber(d = d_end, useHeatPort = true);
    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
  equation
    connect(drive.flange, masses[1].flange_a);
    for i in 1:N - 1 loop
      connect(masses[i].flange_b, springs[i].flange_a);
      connect(springs[i].flange_b, masses[i + 1].flange_a);
    end for;
    connect(masses[N].flange_b, absorber.flange_a);
    connect(absorber.flange_b, wallRight.flange);
    connect(absorber.heatPort, cal.port);
  equation
    drive.f = if time < t_pulse then F_amp * sin(Modelica.Constants.pi * time / t_pulse)^2 else 0.0;
  end MatchedTermination;

  model TwoSegmentString "Two joined string segments (L1, mu1) and (L2, mu2) under common tension T, fixed at both outer ends"
    parameter Integer N1 = 16 annotation(Evaluate = true);
    parameter Integer N2 = 16 annotation(Evaluate = true);
    parameter SI.Length L1 = 0.5;
    parameter SI.Length L2 = 0.5;
    parameter SI.LinearDensity mu1 = 0.01;
    parameter SI.LinearDensity mu2 = 0.04;
    parameter SI.Force T = 100.0;
    final parameter SI.Length dx1 = L1 / N1;
    final parameter SI.Length dx2 = L2 / N2;
    final parameter SI.Mass m1 = mu1 * dx1;
    final parameter SI.Mass m2 = mu2 * dx2;
    final parameter SI.TranslationalSpringConstant k1 = T / dx1;
    final parameter SI.TranslationalSpringConstant k2 = T / dx2;

    Modelica.Mechanics.Translational.Components.Fixed wallLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Fixed wallRight(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass seg1[N1 - 1](
      each m = m1, each s(start = 0.0, fixed = true), each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Mass junction(
      m = 0.5 * (m1 + m2), s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Mass seg2[N2 - 1](
      each m = m2, each s(start = 0.0, fixed = true), each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring sp1[N1](each c = k1, each s_rel0 = 0.0);
    Modelica.Mechanics.Translational.Components.Spring sp2[N2](each c = k2, each s_rel0 = 0.0);
  equation
    connect(wallLeft.flange, sp1[1].flange_a);
    connect(sp1[1].flange_b, seg1[1].flange_a);
    for i in 1:N1 - 2 loop
      connect(seg1[i].flange_b, sp1[i + 1].flange_a);
      connect(sp1[i + 1].flange_b, seg1[i + 1].flange_a);
    end for;
    connect(seg1[N1 - 1].flange_b, sp1[N1].flange_a);
    connect(sp1[N1].flange_b, junction.flange_a);
    connect(junction.flange_b, sp2[1].flange_a);
    connect(sp2[1].flange_b, seg2[1].flange_a);
    for i in 1:N2 - 2 loop
      connect(seg2[i].flange_b, sp2[i + 1].flange_a);
      connect(sp2[i + 1].flange_b, seg2[i + 1].flange_a);
    end for;
    connect(seg2[N2 - 1].flange_b, sp2[N2].flange_a);
    connect(sp2[N2].flange_b, wallRight.flange);
  end TwoSegmentString;
end LumpedString;
