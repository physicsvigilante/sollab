within ;
  model Sweep "Time indexes liquid-only height"
    import SI=Modelica.Units.SI;
    parameter Real fraction=.25;
    parameter SI.Length demand=.2;
    parameter SI.Length H=.2;
    SI.Length u=.32*time;
    SI.Length draft,level,zMin,zMax,deficit;
  equation
    (draft,level,zMin,zMax,deficit)=Sollab.Fluids.equilibrium(u,fraction,H,demand);
  end Sweep;
