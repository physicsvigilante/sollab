package AcousticColumn "Lumped 1-D ideal-gas air column recipe (slab mass rho*A*dx, adiabatic stiffness gamma*p0*A/dx)"
  import SI = Modelica.Units.SI;

  model ClosedClosed "Closed-closed air column: N-1 interior slabs, N adiabatic springs, both ends capped"
    parameter Integer N = 16 annotation(Evaluate = true);
    parameter SI.Length L = 2.0 "Effective column length (include end correction in L if needed)";
    parameter SI.Area A = 0.01;
    parameter SI.AbsolutePressure p0 = 101325.0;
    parameter SI.Temperature T = 293.15;
    parameter Real gamma = 1.4;
    parameter SI.MolarMass M_mol = 0.0289647 "Dry air molar mass [kg/mol]";
    parameter SI.MolarHeatCapacity R_gas = 8.314462618;

    final parameter SI.Length dx = L / N;
    final parameter SI.Density rho = p0 * M_mol / (R_gas * T);
    final parameter SI.Mass m_slab = rho * A * dx;
    final parameter SI.TranslationalSpringConstant k_slab = gamma * p0 * A / dx;

    Modelica.Mechanics.Translational.Components.Fixed capLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Fixed capRight(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass slabs[N - 1](
      each m = m_slab,
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring air[N](
      each c = k_slab,
      each s_rel0 = 0.0);
  equation
    connect(capLeft.flange, air[1].flange_a);
    connect(air[1].flange_b, slabs[1].flange_a);
    for i in 1:N - 2 loop
      connect(slabs[i].flange_b, air[i + 1].flange_a);
      connect(air[i + 1].flange_b, slabs[i + 1].flange_a);
    end for;
    connect(slabs[N - 1].flange_b, air[N].flange_a);
    connect(air[N].flange_b, capRight.flange);
  end ClosedClosed;

  model OpenOpen "Open-open air column: N+1 slabs (half-mass at both open ends), N adiabatic springs"
    parameter Integer N = 16 annotation(Evaluate = true);
    parameter SI.Length L = 2.0 "Effective column length (include end correction in L if needed)";
    parameter SI.Area A = 0.01;
    parameter SI.AbsolutePressure p0 = 101325.0;
    parameter SI.Temperature T = 293.15;
    parameter Real gamma = 1.4;
    parameter SI.MolarMass M_mol = 0.0289647;
    parameter SI.MolarHeatCapacity R_gas = 8.314462618;

    final parameter SI.Length dx = L / N;
    final parameter SI.Density rho = p0 * M_mol / (R_gas * T);
    final parameter SI.Mass m_slab = rho * A * dx;
    final parameter SI.TranslationalSpringConstant k_slab = gamma * p0 * A / dx;

    Modelica.Mechanics.Translational.Components.Mass slabs[N + 1](
      m = {if i == 1 or i == N + 1 then 0.5 * m_slab else m_slab for i in 1:N + 1},
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring air[N](
      each c = k_slab,
      each s_rel0 = 0.0);
  equation
    for i in 1:N loop
      connect(slabs[i].flange_b, air[i].flange_a);
      connect(air[i].flange_b, slabs[i + 1].flange_a);
    end for;
  end OpenOpen;

  model ClosedOpen "Closed-open air column: left capped, right open (half-mass end slab), N adiabatic springs"
    parameter Integer N = 16 annotation(Evaluate = true);
    parameter SI.Length L = 2.0 "Effective column length (include end correction in L if needed)";
    parameter SI.Area A = 0.01;
    parameter SI.AbsolutePressure p0 = 101325.0;
    parameter SI.Temperature T = 293.15;
    parameter Real gamma = 1.4;
    parameter SI.MolarMass M_mol = 0.0289647;
    parameter SI.MolarHeatCapacity R_gas = 8.314462618;

    final parameter SI.Length dx = L / N;
    final parameter SI.Density rho = p0 * M_mol / (R_gas * T);
    final parameter SI.Mass m_slab = rho * A * dx;
    final parameter SI.TranslationalSpringConstant k_slab = gamma * p0 * A / dx;

    Modelica.Mechanics.Translational.Components.Fixed capLeft(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass slabs[N](
      m = {if i < N then m_slab else 0.5 * m_slab for i in 1:N},
      each s(start = 0.0, fixed = true),
      each v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Components.Spring air[N](
      each c = k_slab,
      each s_rel0 = 0.0);
  equation
    connect(capLeft.flange, air[1].flange_a);
    connect(air[1].flange_b, slabs[1].flange_a);
    for i in 1:N - 1 loop
      connect(slabs[i].flange_b, air[i + 1].flange_a);
      connect(air[i + 1].flange_b, slabs[i + 1].flange_a);
    end for;
  end ClosedOpen;
end AcousticColumn;
