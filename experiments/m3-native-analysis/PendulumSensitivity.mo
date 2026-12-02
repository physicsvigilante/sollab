model PendulumSensitivity
  parameter Real stiffness=7;
  extends PendulumRest(spring(c=stiffness));
end PendulumSensitivity;
