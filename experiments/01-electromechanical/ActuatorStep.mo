model ActuatorStep
  "Drive the reusable plant and expose physically meaningful observables"
  ActuatorPlant plant;
  output Modelica.Units.SI.Position x=plant.y;
  output Modelica.Units.SI.Velocity velocity=plant.w;
  output Modelica.Units.SI.Current current=plant.i;
  output Modelica.Units.SI.Energy stored =
      plant.m*velocity^2/2 + plant.c*x^2/2 + plant.L*current^2/2;
  output Modelica.Units.SI.Energy supplied(start=0,fixed=true);
  output Modelica.Units.SI.Energy dissipated(start=0,fixed=true);
equation
  plant.u = 4;
  der(supplied) = plant.u*current;
  der(dissipated) = plant.R*current^2 + plant.d*velocity^2;
end ActuatorStep;
