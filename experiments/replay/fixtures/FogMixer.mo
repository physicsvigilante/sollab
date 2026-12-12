model FogMixer
  "Adiabatic equilibrium at one pressure, one kg/s total dry air"
  package A = Modelica.Media.Air.MoistAir;
  import SI = Modelica.Units.SI;
  function gasResidual
    extends Modelica.Math.Nonlinear.Interfaces.partialScalarFunction;
    input Real X;
    input Real target;
  algorithm
    y := Modelica.Media.Air.MoistAir.enthalpyOfGas(u,{X,1-X}) - target;
  end gasResidual;

  parameter SI.AbsolutePressure p=101325;
  parameter SI.Temperature Ta=278.15, Tb=308.15;
  parameter Real rA=0.85, rB=0.85, deltaR=0;
  parameter Real f0=0, deltaF=1;
  constant SI.Time span=1 "Scan coordinate only";
  Real s=time/span;
  Real f=f0+deltaF*s "Dry flow fraction from B";
  Real phiA=rA+deltaR*s, phiB=rB+deltaR*s;
  Real Xa=A.massFraction_pTphi(p,Ta,phiA), Xb=A.massFraction_pTphi(p,Tb,phiB);
  Real wa=Xa/(1-Xa), wb=Xb/(1-Xb);
  SI.SpecificEnthalpy ha=A.specificEnthalpy_pTX(p,Ta,{Xa,1-Xa})/(1-Xa);
  SI.SpecificEnthalpy hb=A.specificEnthalpy_pTX(p,Tb,{Xb,1-Xb})/(1-Xb);
  Real w=(1-f)*wa+f*wb "Water mass per dry air mass";
  SI.SpecificEnthalpy h=(1-f)*ha+f*hb "Enthalpy per dry air mass";
  Real X=w/(1+w);
  SI.SpecificEnthalpy hWet=h/(1+w);
  SI.Temperature Tgas=Modelica.Math.Nonlinear.solveOneNonlinearEquation(
    function gasResidual(X=X,target=hWet),273.16,350);
  Real trialRH=p*w/((A.k_mair+w)*A.saturationPressure(Tgas));
  Real trialExcess=w-A.xsaturation_pT(p,Tgas) "Signed, no latent feedback";
  SI.Temperature T=A.T_phX(p,hWet,{X,1-X});
  A.BaseProperties outlet;
  Real capacity=A.xsaturation_pT(p,T);
  Real liquid=max(0,w-capacity);
  Real vapour=w-liquid;
  Real vapourRH=p*vapour/((A.k_mair+vapour)*A.saturationPressure(T));
  Real totalPhi=outlet.phi;
  Real clippedRH=A.relativeHumidity_pTX(p,T,{X,1-X});
  SI.SpecificEnthalpy hCheck=outlet.h*(1+w);
  SI.SpecificEnthalpy hGas=A.enthalpyOfGas(Tgas,{X,1-X})*(1+w);
  SI.SpecificEnthalpy released=liquid*(A.enthalpyOfCondensingGas(T)-A.enthalpyOfWater(T));
  SI.SpecificEnthalpy sensible=(1+w)*A.enthalpyOfGas(T,{X,1-X})-hGas;
equation
  outlet.p=p;
  outlet.T=T;
  outlet.Xi[1]=X;
  assert(f>=-1e-10 and f<=1+1e-10 and min(phiA,phiB)>=0 and max(phiA,phiB)<1,
    "Expected two unsaturated inputs and a physical flow split");
end FogMixer;
