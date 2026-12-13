within ;
model Audit "Independent native regression harness for Sollab.Mechanics.WaveLine1D"
  import SI = Modelica.Units.SI;
  import Tr = Modelica.Mechanics.Translational;

  constant Integer n = 3 "Cells per WaveLine1D segment";

  parameter SI.Length L1 = 1.5 "Length of left line";
  parameter SI.LinearDensity mu1 = 0.4 "Linear density of left line";
  parameter SI.Force K1 = 24.0 "Stiffness-length product K of left line";
  parameter SI.Length L2 = 1.5 "Length of right line";
  parameter SI.LinearDensity mu2 = 0.4 "Linear density of right line";
  parameter SI.Force K2 = 24.0 "Stiffness-length product K of right line";

  parameter SI.Mass mA = 0.0 "Point mass attached to left.a";
  parameter SI.Mass mJ = 0.0 "Point mass attached to shared junction";
  parameter SI.Mass mB = 0.0 "Point mass attached to right.b";
  parameter SI.TranslationalSpringConstant kA = 0.0 "Grounded spring at left.a";
  parameter SI.TranslationalSpringConstant kJ = 0.0 "Grounded spring at shared junction";
  parameter SI.TranslationalSpringConstant kB = 0.0 "Grounded spring at right.b";
  parameter SI.TranslationalDampingConstant dA = 0.0 "Grounded damper at left.a";
  parameter SI.TranslationalDampingConstant dJ = 0.0 "Grounded damper at shared junction";
  parameter SI.TranslationalDampingConstant dB = 0.0 "Grounded damper at right.b";

  parameter SI.Force fA0 = 0.0 "Constant external force at left.a";
  parameter SI.Force fA1 = 0.0 "Sinusoidal external force amplitude at left.a";
  parameter SI.Force fB0 = 0.0 "Constant external force at right.b";
  parameter SI.Force fB1 = 0.0 "Sinusoidal external force amplitude at right.b";
  parameter SI.AngularFrequency wF = 1.0 "Angular frequency of external sinusoidal forces";

  parameter SI.Position s00 = 0.0 "Initial displacement at node 1 (left.a)";
  parameter SI.Position s01 = 0.0 "Initial displacement at node 2 (left interior 1)";
  parameter SI.Position s02 = 0.0 "Initial displacement at node 3 (left interior 2)";
  parameter SI.Position s03 = 0.0 "Initial displacement at node 4 (shared junction)";
  parameter SI.Position s04 = 0.0 "Initial displacement at node 5 (right interior 1)";
  parameter SI.Position s05 = 0.0 "Initial displacement at node 6 (right interior 2)";
  parameter SI.Position s06 = 0.0 "Initial displacement at node 7 (right.b)";

  parameter SI.Velocity v00 = 0.0 "Initial velocity at node 1 (left.a)";
  parameter SI.Velocity v01 = 0.0 "Initial velocity at node 2 (left interior 1)";
  parameter SI.Velocity v02 = 0.0 "Initial velocity at node 3 (left interior 2)";
  parameter SI.Velocity v03 = 0.0 "Initial velocity at node 4 (shared junction)";
  parameter SI.Velocity v04 = 0.0 "Initial velocity at node 5 (right interior 1)";
  parameter SI.Velocity v05 = 0.0 "Initial velocity at node 6 (right interior 2)";
  parameter SI.Velocity v06 = 0.0 "Initial velocity at node 7 (right.b)";

  Sollab.Mechanics.WaveLine1D left(
    n = n,
    L = L1,
    mu = mu1,
    K = K1,
    q0 = {s01, s02},
    u0 = {v01, v02});
  Sollab.Mechanics.WaveLine1D right(
    n = n,
    L = L2,
    mu = mu2,
    K = K2,
    q0 = {s04, s05},
    u0 = {v04, v05});

  Tr.Components.Fixed ground(s0 = 0.0);
  Tr.Components.Mass endA(L = 0.0, m = mA);
  Tr.Components.Mass midJ(L = 0.0, m = mJ);
  Tr.Components.Mass endB(L = 0.0, m = mB);
  Tr.Components.Spring sprA(c = kA, s_rel0 = 0.0);
  Tr.Components.Spring sprJ(c = kJ, s_rel0 = 0.0);
  Tr.Components.Spring sprB(c = kB, s_rel0 = 0.0);
  Tr.Components.Damper dmpA(d = dA, stateSelect = StateSelect.default, s_nominal = 1.0);
  Tr.Components.Damper dmpJ(d = dJ, stateSelect = StateSelect.default, s_nominal = 1.0);
  Tr.Components.Damper dmpB(d = dB, stateSelect = StateSelect.default, s_nominal = 1.0);
  Tr.Sources.Force frcA;
  Tr.Sources.Force frcB;

  SI.Energy WleftA(start = 0.0, fixed = true) "Cumulative work entering left.a";
  SI.Energy WleftB(start = 0.0, fixed = true) "Cumulative work entering left.b";
  SI.Energy WrightA(start = 0.0, fixed = true) "Cumulative work entering right.a";
  SI.Energy WrightB(start = 0.0, fixed = true) "Cumulative work entering right.b";
  SI.Energy WextA(start = 0.0, fixed = true) "Cumulative external force work at left.a";
  SI.Energy WextB(start = 0.0, fixed = true) "Cumulative external force work at right.b";
  SI.Energy Dloss(start = 0.0, fixed = true) "Cumulative damper dissipation";
  SI.Impulse Iext(start = 0.0, fixed = true) "Cumulative net external impulse on assembly";

initial equation
  left.s[1] = s00;
  left.v[1] = v00;
  left.s[n + 1] = s03;
  left.v[n + 1] = v03;
  right.s[n + 1] = s06;
  right.v[n + 1] = v06;

equation
  connect(left.b, right.a);

  connect(endA.flange_a, left.a);
  connect(sprA.flange_a, left.a);
  connect(sprA.flange_b, ground.flange);
  connect(dmpA.flange_a, left.a);
  connect(dmpA.flange_b, ground.flange);
  connect(frcA.flange, left.a);

  connect(midJ.flange_a, left.b);
  connect(sprJ.flange_a, left.b);
  connect(sprJ.flange_b, ground.flange);
  connect(dmpJ.flange_a, left.b);
  connect(dmpJ.flange_b, ground.flange);

  connect(endB.flange_a, right.b);
  connect(sprB.flange_a, right.b);
  connect(sprB.flange_b, ground.flange);
  connect(dmpB.flange_a, right.b);
  connect(dmpB.flange_b, ground.flange);
  connect(frcB.flange, right.b);

  frcA.f = fA0 + fA1 * sin(wF * time);
  frcB.f = fB0 + fB1 * sin(wF * time);

  der(WleftA) = left.power_a;
  der(WleftB) = left.power_b;
  der(WrightA) = right.power_a;
  der(WrightB) = right.power_b;
  der(WextA) = frcA.f * left.v[1];
  der(WextB) = frcB.f * right.v[n + 1];
  der(Dloss) = dmpA.lossPower + dmpJ.lossPower + dmpB.lossPower;
  der(Iext) = frcA.f + frcB.f
    - sprA.flange_a.f - dmpA.flange_a.f
    - sprJ.flange_a.f - dmpJ.flange_a.f
    - sprB.flange_a.f - dmpB.flange_a.f;
end Audit;
