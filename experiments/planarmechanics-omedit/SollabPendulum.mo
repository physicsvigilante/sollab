model SollabPendulum "Point mass released 30 degrees from the downward vertical"
  import SI = Modelica.Units.SI;
  parameter SI.Length L(min=Modelica.Constants.small)=0.9;
  parameter SI.Mass m(min=Modelica.Constants.small)=1.2;
  parameter SI.Angle releaseAngle=Modelica.Constants.pi/6;

  inner PlanarMechanics.PlanarWorld planarWorld(nominalLength=L, animateWorld=false)
    annotation(Placement(transformation(extent={{-88,45},{-68,65}})));
  PlanarMechanics.Parts.Fixed support
    annotation(Placement(transformation(extent={{-88,-10},{-68,10}})));
  PlanarMechanics.Joints.Revolute hinge(
    phi(start=releaseAngle,fixed=true), w(start=0,fixed=true))
    annotation(Placement(transformation(extent={{-50,-10},{-30,10}})));
  PlanarMechanics.Parts.FixedTranslation rod(r={0,-L})
    annotation(Placement(transformation(extent={{-12,-10},{8,10}})));
  PlanarMechanics.Parts.Body bob(m=m,I=0)
    annotation(Placement(transformation(extent={{30,-10},{50,10}})));
equation
  connect(support.frame,hinge.frame_a)
    annotation(Line(points={{-68,0},{-50,0}},color={95,95,95}));
  connect(hinge.frame_b,rod.frame_a)
    annotation(Line(points={{-30,0},{-12,0}},color={95,95,95}));
  connect(rod.frame_b,bob.frame_a)
    annotation(Line(points={{8,0},{30,0}},color={95,95,95}));
  annotation(uses(PlanarMechanics(version="1.7.0")),
    experiment(StartTime=0, StopTime=6, Interval=0.01, Tolerance=1e-9));
end SollabPendulum;
