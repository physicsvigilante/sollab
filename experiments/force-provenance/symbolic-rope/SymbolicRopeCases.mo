within;
package SymbolicRopeCases
  model RedirectedPulleySpring
    extends Sollab.Examples.RedirectedPulleySpring(animate=false);
  end RedirectedPulleySpring;

  model TwoPulleyOblique
    extends Sollab.Examples.TwoPulleyOblique(animate=false);
  end TwoPulleyOblique;

  model TwoPulleyShifted
    extends Sollab.Examples.TwoPulleyOblique(animate=false, A_end={2.55, 2.6});
  end TwoPulleyShifted;

  model ThreeMovablePulley
    extends Sollab.Examples.ThreeMovablePulley(animate=false);
  end ThreeMovablePulley;
end SymbolicRopeCases;
