within Sollab.Fluids;
pure function freeMolecularFace "Normal load and wall heat from one monatomic Maxwellian gas"
  import SI=Modelica.Units.SI;
  import Modelica.Constants.pi;
  input SI.Pressure p "Absolute static pressure";
  input SI.Temperature T "Gas";
  input SI.Temperature Tw "Wall";
  input SI.MolarMass molarMass;
  input SI.Area A;
  input SI.Velocity u "Positive when advancing into gas";
  input Real alpha "Diffuse probability, remainder specular";
  output SI.Force total "Along gas-to-wall normal, includes p*A";
  output SI.Force extra "Along same axis, excludes p*A";
  output SI.Power heat "Into wall in its rest frame";
  output Real production(unit="W/K") "Includes remixing in equilibrium gas";
protected
  SI.Velocity b;
  Real z,d,root,tail,I1,I2,excess,recoil;
algorithm
  assert(alpha>=0 and alpha<=1,"Invalid face: require 0 <= alpha <= 1");
  assert(p>=0 and A>0 and T>0 and Tw>0 and molarMass>0,"Invalid gas data: require p >= 0, positive A, T, Tw and molarMass");
  b:=sqrt(Modelica.Constants.R*T/molarMass);
  z:=u/b;
  assert(abs(z)<5,"Invalid kinetic state: require abs(u) < 5*sqrt(R*T/molarMass)");
  d:=(Tw-T)/T;
  root:=sqrt(Tw/T);
  tail:=0.5*Modelica.Math.Special.erfc(-z/sqrt(2));
  I1:=exp(-z*z/2)/sqrt(2*pi)+z*tail;
  // Keep the receding tail and the near-static pressure difference separately.
  I2:=z*I1+tail;
  excess:=z*I1+0.5*Modelica.Math.Special.erf(z/sqrt(2));
  recoil:=z*tail*sqrt(pi/2)*root+0.5*(exp(-z*z/2)*d/(1+root)-2*exp(-z*z/4)*sinh(z*z/4));
  total:=p*A*((2-alpha)*I2+alpha*I1*sqrt(pi/2)*root);
  extra:=p*A*((2-alpha)*excess+alpha*recoil);
  heat:=alpha*p*A*b*(0.5*z*I2-2*d*I1);
  production:=-heat*d/Tw+extra*u/T;
  annotation(Documentation(info="<html>
<p>One planar face moving normally relative to a fresh equilibrium gas.
Use absolute pressure in Pa, temperatures in K, molar mass in kg/mol,
exposed area in m2 and signed wall speed relative to gas in m/s.
Positive u advances into the gas. The numerical range |u| &lt; 5 sqrt(R T/M)
does not establish free molecular flow. Require negligible intermolecular
collisions near the face and no correlated returning particles.</p>
<p>Fraction alpha re-emits diffusely at Tw with zero net mass transfer.
The remainder reflects specularly. No tangential motion or internal modes.
Vacuum gives zero outputs for otherwise valid inputs.</p>
<p>Both force scalars point from gas toward wall. Apply total alone, or
extra alone when static pressure p A is already applied. Do not add them.
Heat is positive into the wall. Gas energy input in the gas frame is
total u minus heat. Where a cylinder already includes static pressure work,
the additional input is extra u minus heat. Entropy production includes
remixing into the gas and excludes external circuits and heat sources.</p>
</html>"));
end freeMolecularFace;
