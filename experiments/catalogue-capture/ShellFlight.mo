// Phase 1: free flight of the shell from launch to the apex (native PlanarMechanics Body in gravity).
model ShellFlight
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  parameter SI.Mass m_s = 0.8;
  parameter SI.Velocity u0 = 22.0;
  parameter SI.Angle alpha = 0.9599310885968813;
  parameter SI.Acceleration g = 9.81;
  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
  PM.Parts.Body shell(m = m_s, I = 0, r(start = {0.0, 0.0}, each fixed = true), v(start = {u0 * cos(alpha), u0 * sin(alpha)}, each fixed = true), phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  SI.Velocity vx = shell.v[1];
  SI.Velocity vy = shell.v[2];
  SI.Position height = shell.r[2];
equation
  when shell.v[2] <= 0.0 then
    terminate("apex reached");
  end when;
  annotation(experiment(StartTime = 0, StopTime = 5, Interval = 0.002, Tolerance = 1e-10));
end ShellFlight;
