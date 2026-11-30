within;
package QuickPulley
  model Normal
    extends CompoundAtwood.Machine(mA=3.0);
  end Normal;
  model Swapped
    extends Normal(mB=1.3,mC=1.1);
  end Swapped;
  model Bare
    extends Normal(animation=false);
  end Bare;
end QuickPulley;
