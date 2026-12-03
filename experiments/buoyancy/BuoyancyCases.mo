package BuoyancyCases "Qualification cases for Sollab.Fluids.SubmergedBody1D against sim_fl exact rational benchmarks"
  import SI = Modelica.Units.SI;

  model FreeHeave "Bare floating prism heave (wide reservoir A_tank=0 or finite tank A_tank>A, optional frame acceleration)"
    parameter SI.Area A = 0.04;
    parameter SI.Length h = 0.3;
    parameter SI.Mass m = 6.0;
    parameter SI.Density rho_f = 1000.0;
    parameter SI.Acceleration g = 10.0;
    parameter SI.Acceleration a_x = 0.0;
    parameter SI.Acceleration a_z = 0.0;
    parameter SI.Position floorZ = 0.0;
    parameter SI.Position surfaceZ0 = 0.50;
    parameter SI.Area A_tank = 0.0;
    parameter SI.Position z0 = 0.39;
    parameter SI.Velocity v0 = 0.0;
    parameter Boolean guardFloor = true annotation(Evaluate = true);
    parameter Boolean guardEmergence = true annotation(Evaluate = true);

    Sollab.Fluids.SubmergedBody1D body(
      A = A, h = h, m = m, rho_f = rho_f, g = g, a_x = a_x, a_z = a_z,
      floorZ = floorZ, surfaceZ0 = surfaceZ0, A_tank = A_tank,
      guardFloor = guardFloor, guardEmergence = guardEmergence,
      z(start = z0, fixed = true), v(start = v0, fixed = true));
  end FreeHeave;

  model TetheredSubmerged "Fully submerged buoyant prism tethered to a fixed anchor under accelerating effective field e = (-a_x, -g - a_z)"
    parameter SI.Area A = 0.04;
    parameter SI.Length h = 0.3;
    parameter SI.Mass m = 4.0;
    parameter SI.Density rho_f = 1000.0;
    parameter SI.Acceleration g = 10.0;
    parameter SI.Acceleration a_x = 7.5 "Exact 3-4-5 rational acceleration (g_eff = 12.5, tan(alpha) = 3/4)";
    parameter SI.Acceleration a_z = 0.0;
    parameter SI.Position z_anchor = 0.20;

    Modelica.Mechanics.Translational.Components.Fixed anchor(s0 = z_anchor);
    Sollab.Fluids.SubmergedBody1D body(
      A = A, h = h, m = m, rho_f = rho_f, g = g, a_x = a_x, a_z = a_z,
      floorZ = 0.0, surfaceZ0 = 1.0, A_tank = 0.0);
  equation
    connect(anchor.flange, body.bottom);
  end TetheredSubmerged;

  model SpringCoupledHeave "Floating prism coupled to an overhead MSL Spring (tests flange composition + energy_ledger)"
    parameter SI.Area A = 0.04;
    parameter SI.Length h = 0.3;
    parameter SI.Mass m = 6.0;
    parameter SI.Density rho_f = 1000.0;
    parameter SI.Acceleration g = 10.0;
    parameter SI.TranslationalSpringConstant k_s = 200.0;
    parameter SI.Position z_top_anchor = 1.0;
    parameter SI.Position z0 = 0.40;

    Modelica.Mechanics.Translational.Components.Fixed ceiling(s0 = z_top_anchor);
    Modelica.Mechanics.Translational.Components.Spring spring(c = k_s, s_rel0 = 0.35);
    Sollab.Fluids.SubmergedBody1D body(
      A = A, h = h, m = m, rho_f = rho_f, g = g,
      floorZ = 0.0, surfaceZ0 = 0.50, A_tank = 0.0,
      z(start = z0, fixed = true), v(start = 0.0, fixed = true));
  equation
    connect(body.top, spring.flange_a);
    connect(spring.flange_b, ceiling.flange);
  end SpringCoupledHeave;
end BuoyancyCases;
