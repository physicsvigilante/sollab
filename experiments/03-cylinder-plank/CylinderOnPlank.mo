model CylinderOnPlank
  "Planar, horizontal rolling/sliding contact, until first edge crossing"
  parameter Modelica.Units.SI.Mass m=2 "Cylinder mass";
  parameter Modelica.Units.SI.Mass M=2 "Plank mass";
  parameter Modelica.Units.SI.Length R=1 "Chosen radius; not specified in source";
  parameter Real inertiaFactor=0.5 "J/(m*R^2); uniform solid cylinder";
  parameter Modelica.Units.SI.Length plankLength=40;
  parameter Modelica.Units.SI.Length startOffset=0 "Initial contact distance from left edge";
  parameter Real mu=0.1;
  parameter Modelica.Units.SI.Acceleration g=10;
  parameter Modelica.Units.SI.Velocity V=10 "Initial leftward plank speed";
  parameter Modelica.Units.SI.HeatCapacity Cth=5;
  parameter Modelica.Units.SI.Temperature T0=293.15;
  Modelica.Mechanics.Translational.Components.Mass cylinder(
    m=m,s(start=0,fixed=true),v(start=0,fixed=true));
  Modelica.Mechanics.Translational.Components.Mass plank(
    m=M,s(start=0,fixed=true),v(start=-V,fixed=true));
  Modelica.Mechanics.Rotational.Components.Inertia spin(
    J=inertiaFactor*m*R^2,phi(start=0,fixed=true),w(start=0,fixed=true));
  // Contact coordinate is integrated surface travel, not the geometric contact location.
  // Moving support gives s_surface = x_c - R*phi; positive phi is clockwise.
  Modelica.Mechanics.Rotational.Components.IdealGearR2T contactMap(
    ratio=-1/R,useSupportT=true);
  Modelica.Mechanics.Translational.Components.SupportFriction contact(
    f_pos=[0,mu*m*g;1,mu*m*g],peak=1,useSupport=true,useHeatPort=true);
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor calorimeter(
    C=Cth,T(start=T0,fixed=true));
  output Modelica.Units.SI.Position cylinderX=cylinder.s;
  output Modelica.Units.SI.Position plankX=plank.s;
  output Modelica.Units.SI.Velocity cylinderV=cylinder.v;
  output Modelica.Units.SI.Velocity plankV=plank.v;
  output Modelica.Units.SI.AngularVelocity omega=spin.w;
  output Modelica.Units.SI.Velocity slipSpeed=contact.v;
  output Modelica.Units.SI.Acceleration slipRate=contact.a;
  output Modelica.Units.SI.Position positionOnPlank=startOffset+cylinder.s-plank.s;
  output Modelica.Units.SI.Force frictionForce=contact.f;
  output Integer frictionMode=contact.mode;
  output Modelica.Units.SI.Energy kinetic=
    0.5*m*cylinderV^2+0.5*M*plankV^2+0.5*spin.J*omega^2;
  output Modelica.Units.SI.Energy heat=Cth*(calorimeter.T-T0);
  output Boolean reachedEdge=positionOnPlank>=plankLength;
equation
  connect(spin.flange_a,contactMap.flangeR);
  connect(cylinder.flange_a,contactMap.supportT);
  connect(contactMap.flangeT,contact.flange_a);
  connect(contact.support,plank.flange_a);
  connect(contact.heatPort,calorimeter.port);
  when reachedEdge then
    terminate("Cylinder reached right edge; planar contact model ends here");
  end when;
end CylinderOnPlank;
