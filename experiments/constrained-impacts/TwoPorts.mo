model TwoPorts "Upward strike on the right mass and downward strike on the left"
  extends TautPair(b(useFlange=true));
  input Real lift(unit="N");
  output Real rise(unit="m/s")=b.v;
  Modelica.Mechanics.Translational.Sources.Force other;
equation
  connect(b.flange_a,other.flange);
  other.f=lift;
end TwoPorts;
