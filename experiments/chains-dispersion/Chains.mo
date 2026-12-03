package Chains "Cross-domain 1-D discrete chains: mechanical/LC analogues, periodic dispersion, diatomic band gap, and matched LC pulse"
  import SI = Modelica.Units.SI;

  model MechFixedFixed "Fixed-fixed N-mass mechanical chain (N masses, N+1 springs)"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Mass m = 0.25;
    parameter SI.TranslationalSpringConstant k = 25.0;

    Modelica.Mechanics.Translational.Components.Fixed wallLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Fixed wallRight(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass masses[N](
      each m = m,
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N + 1](
      each c = k,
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
  end MechFixedFixed;

  model LCFixedFixed "Electrical dual of fixed-fixed chain: N series inductors, N+1 shunt capacitors, open ends (I=0 <-> v=0)"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Inductance L = 0.25 "Analogous to mass m";
    parameter SI.Capacitance C = 0.04 "Analogous to compliance 1/k";

    Modelica.Electrical.Analog.Basic.Ground gnd;
    Modelica.Electrical.Analog.Basic.Inductor ind[N](
      each L = L,
      each i(start = 0.0, fixed = true));
    Modelica.Electrical.Analog.Basic.Capacitor cap[N + 1](
      each C = C,
      each v(start = 0.0, fixed = true));
  equation
    connect(cap[1].p, ind[1].p);
    connect(cap[1].n, gnd.p);
    for i in 1:N - 1 loop
      connect(ind[i].n, cap[i + 1].p);
      connect(cap[i + 1].p, ind[i + 1].p);
      connect(cap[i + 1].n, gnd.p);
    end for;
    connect(ind[N].n, cap[N + 1].p);
    connect(cap[N + 1].n, gnd.p);
  end LCFixedFixed;

  model MechFixedFree "Fixed-free N-mass mechanical chain (N uniform masses, N springs, right end free)"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Mass m = 0.25;
    parameter SI.TranslationalSpringConstant k = 25.0;

    Modelica.Mechanics.Translational.Components.Fixed wallLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass masses[N](
      each m = m,
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N](
      each c = k,
      each s_rel0 = 0.0);
  equation
    connect(wallLeft.flange, springs[1].flange_a);
    connect(springs[1].flange_b, masses[1].flange_a);
    for i in 1:N - 1 loop
      connect(masses[i].flange_b, springs[i + 1].flange_a);
      connect(springs[i + 1].flange_b, masses[i + 1].flange_a);
    end for;
  end MechFixedFree;

  model LCFixedFree "Electrical dual of fixed-free chain: left end open (I=0 <-> fixed), right end shorted to ground (V=0 <-> free)"
    parameter Integer N = 8 annotation(Evaluate = true);
    parameter SI.Inductance L = 0.25 "Analogous to mass m";
    parameter SI.Capacitance C = 0.04 "Analogous to compliance 1/k";

    Modelica.Electrical.Analog.Basic.Ground gnd;
    Modelica.Electrical.Analog.Basic.Inductor ind[N](
      each L = L,
      each i(start = 0.0, fixed = true));
    Modelica.Electrical.Analog.Basic.Capacitor cap[N](
      each C = C,
      each v(start = 0.0, fixed = true));
  equation
    connect(cap[1].p, ind[1].p);
    connect(cap[1].n, gnd.p);
    for i in 1:N - 1 loop
      connect(ind[i].n, cap[i + 1].p);
      connect(cap[i + 1].p, ind[i + 1].p);
      connect(cap[i + 1].n, gnd.p);
    end for;
    connect(ind[N].n, gnd.p);
  end LCFixedFree;

  model MonatomicRing "Periodic N-mass monatomic ring chain"
    parameter Integer N = 16 annotation(Evaluate = true);
    parameter SI.Mass m = 0.5;
    parameter SI.TranslationalSpringConstant k = 50.0;

    Modelica.Mechanics.Translational.Components.Mass masses[N](
      each m = m,
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[N](
      each c = k,
      each s_rel0 = 0.0);
  equation
    for i in 1:N - 1 loop
      connect(masses[i].flange_b, springs[i].flange_a);
      connect(springs[i].flange_b, masses[i + 1].flange_a);
    end for;
    connect(masses[N].flange_b, springs[N].flange_a);
    connect(springs[N].flange_b, masses[1].flange_a);
  end MonatomicRing;

  model MonatomicRing8 = MonatomicRing(N = 8);
  model MonatomicRing32 = MonatomicRing(N = 32);

  model DiatomicRing "Periodic diatomic ring chain of N_cell unit cells (alternating m1, m2)"
    parameter Integer N_cell = 8 annotation(Evaluate = true);
    parameter SI.Mass m1 = 1.0;
    parameter SI.Mass m2 = 4.0;
    parameter SI.TranslationalSpringConstant k = 50.0;

    Modelica.Mechanics.Translational.Components.Mass masses[2 * N_cell](
      m = {if mod(i, 2) == 1 then m1 else m2 for i in 1:2 * N_cell},
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring springs[2 * N_cell](
      each c = k,
      each s_rel0 = 0.0);
  equation
    for i in 1:2 * N_cell - 1 loop
      connect(masses[i].flange_b, springs[i].flange_a);
      connect(springs[i].flange_b, masses[i + 1].flange_a);
    end for;
    connect(masses[2 * N_cell].flange_b, springs[2 * N_cell].flange_a);
    connect(springs[2 * N_cell].flange_b, masses[1].flange_a);
  end DiatomicRing;

  model LCLadderPulse "Symmetric T-section LC ladder (N_cells full T-sections) with matched resistive termination Z0 = sqrt(L/C)"
    parameter Integer N_cells = 32 annotation(Evaluate = true);
    parameter SI.Inductance L_cell = 1e-3;
    parameter SI.Capacitance C_cell = 1e-3;
    parameter SI.Resistance R_term = 1.0 "Matched termination Z0 = sqrt(L_cell/C_cell)";
    parameter SI.Voltage V_amp = 1.0;
    parameter SI.Time t_pulse = 0.010;

    Modelica.Electrical.Analog.Basic.Ground gnd;
    Modelica.Electrical.Analog.Sources.SignalVoltage src;
    Modelica.Electrical.Analog.Basic.Inductor ind[N_cells + 1](
      L = {if i == 1 or i == N_cells + 1 then 0.5 * L_cell else L_cell for i in 1:N_cells + 1},
      each i(start = 0.0, fixed = true));
    Modelica.Electrical.Analog.Basic.Capacitor cap[N_cells](
      each C = C_cell,
      each v(start = 0.0, fixed = true));
    Modelica.Electrical.Analog.Basic.Resistor term(R = R_term, useHeatPort = false);
  equation
    connect(src.n, gnd.p);
    connect(src.p, ind[1].p);
    for i in 1:N_cells loop
      connect(ind[i].n, cap[i].p);
      connect(cap[i].p, ind[i + 1].p);
      connect(cap[i].n, gnd.p);
    end for;
    connect(ind[N_cells + 1].n, term.p);
    connect(term.n, gnd.p);
  equation
    src.v = if time < t_pulse then V_amp * sin(Modelica.Constants.pi * time / t_pulse)^2 else 0.0;
  end LCLadderPulse;
end Chains;
