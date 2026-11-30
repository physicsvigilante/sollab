within ;
model IdealPulley
  "Massless, inextensible, taut rope; two supporting legs; all axes positive upward"
  Modelica.Mechanics.Translational.Interfaces.Flange_a moving;
  Modelica.Mechanics.Translational.Interfaces.Flange_b freeEnd;
  output Modelica.Units.SI.Force tension;
equation
  freeEnd.s = -2*moving.s;
  moving.f = 2*freeEnd.f;
  tension = -freeEnd.f;
end IdealPulley;
