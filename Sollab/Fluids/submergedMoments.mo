within Sollab.Fluids;
function submergedMoments "Submerged volume and world first moments about shape centre"
  import SI=Modelica.Units.SI;
  import Modelica.Constants.pi;
  input SI.Position y "Centre above still water";
  input SI.Angle phi "Positive counterclockwise from upright";
  input SI.Length R "Radius or half beam";
  input SI.Length L "Axial length";
  input Boolean roundBase;
  input SI.Length thickness=0 "Out of plane for rectangle only";
  output SI.Volume volume;
  output Real mx(unit="m4") "Integral of world x relative to shape centre";
  output Real my(unit="m4") "Integral of world y relative to shape centre";
protected
  // 16-point Gauss-Legendre in footprint angle, 2-point in rectangular width
  constant Real nodes[16]={-0.9894009349916499,-0.9445750230732326,-0.8656312023878318,-0.755404408355003,-0.6178762444026438,-0.4580167776572274,-0.2816035507792589,-0.09501250983763744,0.09501250983763744,0.2816035507792589,0.4580167776572274,0.6178762444026438,0.755404408355003,0.8656312023878318,0.9445750230732326,0.9894009349916499};
  constant Real weights[16]={0.0271524594117541,0.0622535239386479,0.0951585116824928,0.124628971255534,0.149595988816577,0.169156519395003,0.182603415044924,0.189450610455069,0.189450610455069,0.182603415044924,0.169156519395003,0.149595988816577,0.124628971255534,0.0951585116824928,0.0622535239386479,0.0271524594117541};
  Real s=sin(phi);
  Real c=cos(phi);
  Real a=abs(s);
  Real b=abs(c);
  Real D=R*a+L*b/2;
  Real left;
  Real right;
  Real lo;
  Real hi;
  Real t;
  Real u;
  Real h;
  Real dV;
  Real U;
  Real Z;
algorithm
  assert(R>0 and L>0 and (roundBase or thickness>0),"Invalid hydrostatic dimensions");
  volume:=0;
  mx:=0;
  my:=0;
  U:=0;
  Z:=0;
  if y<=-D then
    volume:=L*(if roundBase then pi*R*R else 2*R*thickness);
  elseif y<D then
    // Reflect both body axes toward increasing height. Split where ends cross.
    left:=if a<1e-15 then -1 else max(-1,min(1,(-y-L*b/2)/(R*a)));
    right:=if a<1e-15 then 1 else max(-1,min(1,(-y+L*b/2)/(R*a)));
    for band in 1:2 loop
      lo:=if band==1 then -1 else left;
      hi:=if band==1 then left else right;
      if hi>lo then
        if roundBase then
          lo:=asin(lo);
          hi:=asin(hi);
        end if;
        for j in 1:(if roundBase then 16 else 2) loop
          t:=(hi+lo)/2+(hi-lo)/2*(if roundBase then nodes[j] else (2*j-3)/sqrt(3.0));
          u:=R*(if roundBase then sin(t) else t);
          h:=if band==1 then L else if b<1e-15 then (if y+a*u<0 then L else 0)
             else min(L,max(0,(-y-a*u)/b+L/2));
          dV:=h*R*(hi-lo)/2*(if roundBase then 2*R*cos(t)^2*weights[j] else thickness);
          volume:=volume+dV;
          U:=U+dV*u;
          Z:=Z+dV*(h-L)/2;
        end for;
      end if;
    end for;
    U:=if s<0 then -U else U;
    Z:=if c<0 then -Z else Z;
    mx:=c*U-s*Z;
    my:=s*U+c*Z;
  end if;
  annotation(Documentation(info="<html><p>Solid right circular cylinder or solid rectangular prism. Local y runs along L and local x across the base. Use the shape centre height above a horizontal free surface and the body angle in radians. For a rectangle supply positive out-of-plane thickness. Dry returns three zeros. For positive volume the centroid offset is {mx,my}/volume.</p>
<p>Analytic axial integration with two Gauss points per rectangular band or 16 angular nodes per circular band. Accuracy near grazing is absolute relative to the full body scale.</p></html>"));
end submergedMoments;
