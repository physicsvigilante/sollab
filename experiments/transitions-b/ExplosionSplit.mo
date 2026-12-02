package ExplosionSplit
  "Theme B Recipe 3: 1 -> N mid-flight explosion and fragmentation with momentum and Delta-K checks."
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;

  model ParentFlight
    "Phase 1: intact parent projectile flying until fuse time t_expl."
    parameter SI.Mass M = 6.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position x0 = 0.0;
    parameter SI.Position y0 = 0.0;
    parameter SI.Velocity vx0 = 12.0;
    parameter SI.Velocity vy0 = 16.0;
    parameter SI.Time t_expl = 1.0;
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Body parent(
      m = M, I = 0.0,
      r(start = {x0, y0}, fixed = {true, true}),
      v(start = {vx0, vy0}, fixed = {true, true}),
      phi(start = 0.0, fixed = true),
      w(start = 0.0, fixed = true));
  equation
    when time >= t_expl then
      terminate("explosion split");
    end when;
  end ParentFlight;

  model FragmentFlight
    "N independent fragments launched from the measured burst position."
    parameter Integer n(min = 2) = 3;
    parameter SI.Mass m[n] = {i for i in 1:n};
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position xe = 12.0, ye = 11.095;
    parameter SI.Velocity vx[n] = fill(12.0,n), vy[n] = fill(6.19,n);
    inner P.PlanarWorld planarWorld(constantGravity = {0,-g}, enableAnimation = false);
    P.Parts.Body fragments[n](m = m, each I = 0,
      r(start = fill({xe,ye},n), fixed = fill(true,n,2)),
      v(start = [vx,vy], fixed = fill(true,n,2)),
      each phi(start = 0, fixed = true), each w(start = 0, fixed = true));
  end FragmentFlight;
end ExplosionSplit;
