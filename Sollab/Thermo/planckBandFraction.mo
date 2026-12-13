within Sollab.Thermo;
function planckBandFraction "Fraction of hemispherical blackbody power between vacuum wavelengths"
  import SI=Modelica.Units.SI;
  input SI.Temperature T;
  input SI.Length lo;
  input SI.Length hi;
  output Real f(unit="1");
protected
  constant Real c2(unit="m.K")=Modelica.Constants.h*Modelica.Constants.c/Modelica.Constants.k;
  constant Real node[4]={0.1834346424956498,0.525532409916329,0.7966664774136267,0.9602898564975363};
  constant Real weight[4]={0.362683783378362,0.3137066458778873,0.2223810344533745,0.1012285362903763};
  Real a;
  Real dx;
  Real x;
  Real y;
  Integer n;
algorithm
  assert(T>=1 and T<=1e6 and hi>lo and lo>=1e-12 and hi<=1,"Invalid Planck window");
  // x = hc/(lambda kT). Compute the interval from the wavelength difference.
  a:=c2/(hi*T);
  f:=0;
  if a<770 then
    dx:=min(56,a*((hi-lo)/lo));
    // Eight-point Gauss-Legendre panels of width <= 2.
    n:=max(1,integer(ceil(dx/2)));
    // Expand near zero and split the exponential in the far Wien tail.
    for i in 1:n loop
      for j in 1:4 loop
        for s in {-1,1} loop
          x:=a+(i-0.5+0.5*s*node[j])*dx/n;
          y:=exp(-x);
          f:=f+weight[j]*(if x<0.1 then x^2*(1-x/2+x^2/12-x^4/720+x^6/30240-x^8/1209600) elseif x>680 then (x^3*exp(-x/2))*exp(-x/2) else x^3*y/(1-y));
        end for;
      end for;
    end for;
    f:=min(1,f*dx*15/(2*n*Modelica.Constants.pi^4));
  end if;

  annotation(Documentation(info="<html><p>Fraction of hemispherical blackbody radiant power in [lo,hi] metres at T kelvin. Use 1 to 10^6 K and ordered finite wavelengths from 1 pm to 1 m. These are numerical limits. Multiply by sigma T^4 for band exitance in W/m2. Evaluate each emitting surface separately.</p>
<p>The integral uses x^3/(exp(x)-1) normalized by pi^4/15. Truncation at 56 beyond the lower x limit neglects an exponentially small tail. Underflow returns zero. Relative precision is limited for subnormal fractions and differences of nearly equal powers. No detector weighting or material data.</p></html>"));
end planckBandFraction;
