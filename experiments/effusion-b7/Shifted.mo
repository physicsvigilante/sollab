within ;
model Shifted "Same physical apparatus with a different enthalpy reference"
  package Shift
    constant Real R=Modelica.Constants.R;
    constant Real M=Modelica.Media.IdealGases.SingleGases.He.fluidConstants[1].molarMass;
    extends Modelica.Media.Interfaces.PartialSimpleIdealGasMedium(
      mediumName="MonatomicHe",cp_const=2.5*R/M,R_gas=R/M,MM_const=M,
      eta_const=2e-5,lambda_const=.15,T_min=50,T_max=2500,T0=298.15,
      fluidConstants={Modelica.Media.Interfaces.Types.Basic.FluidConstants(
        iupacName="helium",casRegistryNumber="7440-59-7",chemicalFormula="He",
        structureFormula="He",molarMass=M)});
  end Shift;
  extends Sollab.Examples.Effusion.Pair(
    cell(redeclare each package Medium=Shift),
    sink(redeclare each package Medium=Shift),
    source(redeclare each package Medium=Shift));
end Shifted;
