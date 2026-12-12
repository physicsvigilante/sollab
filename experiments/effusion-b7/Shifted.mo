within ;
model Shifted "Same physical apparatus with a different enthalpy reference"
  package Shift = Sollab.Examples.Effusion.Gas(T0=298.15);
  extends Sollab.Examples.Effusion.Pair(
    cell(redeclare each package Medium=Shift),
    sink(redeclare each package Medium=Shift),
    source(redeclare each package Medium=Shift));
end Shifted;
