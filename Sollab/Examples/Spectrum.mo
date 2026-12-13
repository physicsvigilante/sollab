within Sollab.Examples;
package Spectrum "Reciprocal spectral exchange and heated shells"
  import SI=Modelica.Units.SI;
  import H=Modelica.Thermal.HeatTransfer;
  constant Real c2(unit="m.K")=Modelica.Constants.h*Modelica.Constants.c/Modelica.Constants.k;
  constant Real sb(unit="W/(m2.K4)")=Modelica.Constants.sigma;

  import band=Sollab.Thermo.planckBandFraction;
protected
  model Window "Reciprocal ideal transmittance, perfectly reflected stop band"
    extends H.Interfaces.Element1D;
    parameter SI.Length lo, hi;
    parameter SI.Area A;
    parameter Real pass(unit="1");
    Real fa(unit="1")=band(port_a.T,lo,hi);
    Real fb(unit="1")=band(port_b.T,lo,hi);
  equation
    assert(pass>=0 and pass<=1 and A>0,"Invalid optical coupling");
    Q_flow=pass*A*sb*(port_a.T^4*fa-port_b.T^4*fb);
  end Window;

public
  model Exchange
    parameter SI.Temperature Ta=600,Tb=300;
    parameter SI.Length lo=8e-6,hi=14e-6;
    parameter Real pass(unit="1")=1;
    parameter SI.Area A=0.01;
    parameter SI.HeatCapacity Ca=10,Cb=20;
    H.Components.HeatCapacitor a(C=Ca,T(start=Ta,fixed=true)),b(C=Cb,T(start=Tb,fixed=true));
    Window w(lo=lo,hi=hi,A=A,pass=pass);
    SI.Power P=w.Q_flow;
    SI.Power shortcut=pass*A*sb*w.fa*(a.T^4-b.T^4) "Deliberately incorrect one-sided spectral weight";
    SI.Entropy S(start=0,fixed=true);
  equation
    assert(Ca>0 and Cb>0,"Invalid storage");
    connect(a.port,w.port_a);
    connect(b.port,w.port_b);
    der(S)=P*(1/b.T-1/a.T);
    annotation(experiment(StopTime=250,Interval=0.25,Tolerance=1e-10));
  end Exchange;

  model Shell "Equal heating, broad and selective emission"
    parameter SI.Length lo=8e-6,hi=14e-6;
    parameter Real heating(unit="1")=0.4;
    constant SI.Length scaleLength=1;
    constant SI.Area A=0.8*4*Modelica.Constants.pi*0.07^2;
    constant SI.Temperature roomT=300;
    H.Sources.FixedTemperature room(T=roomT);
    H.Sources.FixedHeatFlow source[2](each Q_flow=heating*A*sb*roomT^4);
    H.Components.HeatCapacitor body[2](each C=50,each T(start=roomT,fixed=true));
    H.Components.BodyRadiation grey(Gr=A);
    Window window(lo=lo,hi=hi,A=A,pass=1);
    SI.Temperature T[2]=body.T;
    SI.Power loss[2]={grey.Q_flow,window.Q_flow};
    SI.Length blackPeak[2]={c2/(4.965114231744276*T[i]) for i in 1:2};
    Sollab.Visualizers.ProcessViews.Strip bar[2](each x=-0.5,y={0.12,-0.12},each width=0.09,
      span={scaleLength*roomT/T[i] for i in 1:2},value={(T[i]-roomT)/roomT for i in 1:2});
  equation
    assert(heating>=0,"Invalid heater");
    for i in 1:2 loop
      connect(source[i].port,body[i].port);
    end for;
    connect(body[1].port,grey.port_a);
    connect(body[2].port,window.port_a);
    connect(grey.port_b,room.port);
    connect(window.port_b,room.port);
    annotation(Documentation(info="<html><p>Upper strip grey, lower selective. Length in metres equals 300 K divided by body temperature, the underlying blackbody peak wavelength relative to its initial value. Colour saturates at 600 K. The window reflects rejected light and absorbs nothing. Common effective area includes a grey factor of 0.8. Sweep lo and hi together in metres.</p></html>"),experiment(StopTime=3600,Interval=2,Tolerance=1e-10));
  end Shell;
end Spectrum;
