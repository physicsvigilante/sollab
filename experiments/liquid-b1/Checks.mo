within ;
package Checks
  import SI=Modelica.Units.SI;
  import M=Modelica.Mechanics.Translational;
  model Drive
    parameter Real k=1;
    parameter SI.Length seed=0.04;
    parameter SI.Length extra=0.01;
    parameter SI.Velocity initialSpeed=0;
    parameter SI.Force force=0.01;
    Sollab.Fluids.LiquidColumn plug(area=1e-4,h0=seed,entrance=extra,
      pickup=k,v0=initialSpeed);
    M.Sources.ConstantForce pull(f_constant=force);
    SI.Energy lost(start=0,fixed=true);
  equation
    connect(pull.flange,plug.flange);
    der(lost)=plug.loss;
  end Drive;

  model Wick
    parameter SI.Radius radius=0.0008;
    parameter SI.DynamicViscosity mu=0.001;
    parameter SI.SurfaceTension sigma=0.072;
    parameter SI.Angle angle=0 "Inclination from horizontal";
    parameter SI.Angle theta=0;
    parameter SI.Length seed=1e-7;
    final parameter SI.Area A=Modelica.Constants.pi*radius^2;
    Sollab.Fluids.LiquidColumn plug(area=A,h0=seed);
    M.Components.Fixed bath;
    M.Components.Spring head(c=plug.rho*9.81*A*sin(angle));
    M.Sources.ConstantForce suction(f_constant=2*Modelica.Constants.pi*radius*sigma*cos(theta));
    M.Sources.Force wall;
    SI.Energy lost(start=0,fixed=true);
  equation
    connect(bath.flange,head.flange_a);
    connect(head.flange_b,plug.flange);
    connect(suction.flange,plug.flange);
    connect(wall.flange,plug.flange);
    wall.f=-8*Modelica.Constants.pi*mu*plug.h*plug.v;
    der(lost)=plug.loss-wall.f*plug.v;
  end Wick;
end Checks;
