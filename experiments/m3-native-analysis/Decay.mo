model Decay
  parameter Real k=2;
  Real x(start=1,fixed=true);
equation
  der(x)=-k*x;
end Decay;
