within;
package PegCatch "A point bob on either side of an ideal peg catch"
  import SI = Modelica.Units.SI;
  import P = PlanarMechanics;

  partial model Arc
    parameter SI.Length stringLength = 2.4;
    parameter SI.Length pegDepth = 0.9 "Distance below the original pivot";
    parameter SI.Mass mass = 1.25;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Angle theta0;
    parameter SI.AngularVelocity omega0;
    parameter Boolean onPeg annotation(Evaluate = true);
    parameter Boolean animate = true annotation(Evaluate = true);
    final parameter SI.Position centerY = if onPeg then -pegDepth else 0;
    final parameter SI.Length radius = stringLength + centerY;

    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate,
      animateWorld = false, animateGravity = false);
    P.Parts.Fixed support(r = {0, centerY});
    P.Joints.Revolute hinge(phi(start = theta0, fixed = true),
      w(start = omega0, fixed = true), stateSelect = StateSelect.always, animate = false);
    P.Parts.FixedTranslation span(r = {0, -radius}, animate = false);
    P.Parts.Body bob(m = mass, I = 0, animate = false);

    Sollab.Visualizers.RodView stringView(A = {0, centerY, 0},
      B = {bob.r[1], bob.r[2], 0}, radius = 0.008) if animate;
    Sollab.Visualizers.RodView upperView(A = {0, 0, 0}, B = {0, -pegDepth, 0},
      radius = 0.008) if animate and onPeg;
    Sollab.Visualizers.DiskView pivotView(x = 0, y = 0, radius = 0.045,
      thickness = 0.055, showSpoke = false) if animate;
    Sollab.Visualizers.DiskView pegView(x = 0, y = -pegDepth, radius = 0.028,
      thickness = 0.055, showSpoke = false, color = {175, 103, 39}) if animate;
    Sollab.Visualizers.DiskView bobView(x = bob.r[1], y = bob.r[2], radius = 0.075,
      thickness = 0.07, showSpoke = false, color = {48, 107, 166}) if animate;

    output SI.Angle theta = hinge.phi "From downward vertical, positive to the right";
    output SI.AngularVelocity omega = hinge.w;
    output SI.Velocity speed = sqrt(bob.v*bob.v);
    output SI.Force tension = -bob.f*span.r0/radius "Inward force read from the bob";
    output SI.Position rise = bob.r[2] + stringLength "Height above the common bottom";
    output SI.Energy energy = mass*(0.5*speed^2 + g*rise);
  initial equation
    assert(pegDepth > 0 and pegDepth < stringLength, "Peg must lie between the pivot and the bottom.");
  equation
    connect(support.frame, hinge.frame_a);
    connect(hinge.frame_b, span.frame_a);
    connect(span.frame_b, bob.frame_a);
  end Arc;

  model Before
    extends Arc(final onPeg = false, theta0 = -0.75, final omega0 = 0);
    discrete Boolean caught(start = false, fixed = true);
  initial equation
    assert(theta0 > -Modelica.Constants.pi/2 and theta0 < 0,
      "Release from rest on the left, below horizontal.");
  equation
    when theta >= 0 then
      caught = true;
      terminate("Peg catch at the shared bottom");
    end when;
    annotation(experiment(StopTime = 2, Interval = 0.0005, Tolerance = 1e-11));
  end Before;

  model After
    extends Arc(final onPeg = true, theta0 = 0, omega0 = 2.369644562420423);
    discrete Boolean turned(start = false, fixed = true);
    discrete Boolean slack(start = false, fixed = true);
  initial equation
    assert(omega0 > 0 and tension > 0, "Restart requires forward motion and positive tension.");
  algorithm
    when {tension <= 0, omega <= 0} then
      slack := tension <= 0;
      turned := not slack;
      if slack then
        terminate("Peg string reached zero tension");
      else
        terminate("First turning point about the peg");
      end if;
    end when;
    annotation(experiment(StopTime = 2, Interval = 0.0005, Tolerance = 1e-11));
  end After;

  annotation(uses(Modelica(version = "4.1.0"), PlanarMechanics(version = "1.7.0"),
    Sollab(version = "0.1.0")));
end PegCatch;
