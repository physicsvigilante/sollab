model BistableRopeAbsorber "Balanced rope lift coupled to a spring-mounted auxiliary mass"
  import T = Modelica.Mechanics.Translational;
  parameter Modelica.Units.SI.TranslationalSpringConstant preload=32;
  parameter Real cubic(unit="N/m3")=64;
  parameter Modelica.Units.SI.Position seed=0 "Guess relative to center";
  extends RopeRest(mb(m=2), a(s(start=1+seed)), b(s(start=1-seed)));
  T.Components.Mass absorber(m=1, s(start=1+seed, fixed=false),
    v(start=0, fixed=true), stateSelect=StateSelect.always);
  T.Components.Spring coupling(c=4, s_rel0=0);
  T.Sources.Force bias;
  Modelica.Units.SI.Position x=a.s-1;
initial equation
  der(absorber.v)=0;
equation
  bias.f=(preload-cubic*x^2)*x;
  connect(bias.flange,a.flange_a);
  connect(a.flange_a,coupling.flange_a);
  connect(coupling.flange_b,absorber.flange_a);
end BistableRopeAbsorber;
