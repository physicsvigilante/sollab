within;
package RiderRegimes
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  model LiftOffIndicatorGF
    extends GuideFrictionSuite.LiftOffIndicatorGF(
      planarWorld(enableAnimation=false), blockBody(animate=false));
  end LiftOffIndicatorGF;
  model Stock
    extends SpringRider(animate=false);
  end Stock;
  model NearStick
    extends SpringRider(animate=false, amplitude=0.628475);
  end NearStick;
  model Breakaway
    extends SpringRider(animate=false, amplitude=0.630475);
  end Breakaway;
  model Retuned
    extends SpringRider(animate=false, amplitude=0.64,k=30,muStatic=0.32,muKinetic=0.22);
  end Retuned;
  model Pushed
    extends SpringRider(animate=false);
    parameter SI.Force riderPush=1.6;
    PM.Sources.WorldForce push(force={riderPush,0,0},animation=false);
  equation
    connect(push.frame_b,rider.frame_a);

  end Pushed;
  model Smooth
    extends SpringRider(animate=false, riderGuide(useRoughSwitch=true,isRough=false));
  end Smooth;
end RiderRegimes;