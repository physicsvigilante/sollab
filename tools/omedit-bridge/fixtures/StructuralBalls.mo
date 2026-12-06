model StructuralBalls "Qualification fixture: n free balls (a structural Integer) plus a resimulatable speed"
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  parameter Integer n(min = 1, max = 4) = 2 "Number of balls";
  parameter Real speed(min = 0.5, max = 3, unit = "m/s") = 1 "Ball speed";
  Real x[n](each start = 0, each fixed = true);
  output Real com[2] = {sum(x) / n, 0} "Centre of the balls";
  Shape ball[n](each shapeType = "sphere", r = {{x[i] - 0.1, 0.4 * i, 0} for i in 1:n}, each lengthDirection = {1, 0, 0},
    each widthDirection = {0, 1, 0}, each length = 0.2, each width = 0.2, each height = 0.2, each color = {60, 130, 220});
equation
  der(x) = {speed * i for i in 1:n};
  annotation(experiment(StopTime = 3, Interval = 0.01), __OpenModelica_commandLineOptions = "-d=visxml");
end StructuralBalls;
