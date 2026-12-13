within ;
model Probe
  import SI=Modelica.Units.SI;
  import H=Modelica.Thermal.HeatTransfer;
  constant Real c2(unit="m.K")=Modelica.Constants.h*Modelica.Constants.c/Modelica.Constants.k;
  constant Real sb(unit="W/(m2.K4)")=Modelica.Constants.sigma;

  import band=Sollab.Thermo.planckBandFraction;
    parameter SI.Temperature T0=300;
    parameter Real slope(unit="K/s")=0;
    parameter SI.Length lo=8e-6, hi=14e-6;
    SI.Temperature T=T0+slope*time;
    Real f(unit="1")=band(T,lo,hi);
    SI.Length peakLambda=c2/(4.965114231744276*max(1,T));
    SI.Length atPeakNu=c2/(2.821439372122079*max(1,T));
    Real checkSum(unit="1")=(if lo>1e-12 then band(T,1e-12,lo) else 0)+f+(if hi<1 then band(T,hi,1) else 0);
    Real sigma(unit="W/(m2.K4)")=sb;
end Probe;
