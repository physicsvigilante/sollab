within ;
model Bridge "Stationary wall checked by B7 effusion in both directions"
  import SI=Modelica.Units.SI;
  import Modelica.Constants.R;
  import Modelica.Constants.pi;
  parameter SI.Pressure p=1;
  parameter SI.Temperature T=300,Tw=1200;
  parameter SI.MolarMass molarMass=.039948;
  parameter SI.Area A=1e-8;
  parameter Real alpha=1;
  SI.Force total,extra,incident,reemitted;
  SI.Power heat,eIn,eOut;
  Real production(unit="W/K"),jIn(unit="mol/s"),jOut(unit="mol/s");
equation
  (total,extra,heat,production)=Sollab.Fluids.freeMolecularFace(p,T,Tw,molarMass,A,0,alpha);
  (jIn,eIn)=Sollab.Fluids.molecularFlux(p/(R*T),T,A,molarMass,0);
  // Scale diffuse emission density to return exactly the incident molar rate.
  (jOut,eOut)=Sollab.Fluids.molecularFlux(p/(R*sqrt(T*Tw)),Tw,A,molarMass,0);
  incident=jIn*sqrt(pi*molarMass*R*T/2);
  reemitted=jOut*sqrt(pi*molarMass*R*Tw/2);
end Bridge;
