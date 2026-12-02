package Supports
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational.Components;
  import SI = Modelica.Units.SI;
  import Frame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB;

  model SprungRod
    parameter SI.Length L = 1.34, arm = 0.22, anchorHeight = 0.55;
    parameter SI.Length rest = 0.49;
    parameter SI.Mass m = 2.4;
    parameter SI.Inertia I = m*L^2/12;
    parameter SI.TranslationalSpringConstant k = 58;
    parameter SI.Angle q0 = 0;
    parameter SI.AngularVelocity w0 = 0;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed fulcrum;
    P.Parts.Fixed anchor(r={arm+L/2,-anchorHeight});
    P.Joints.Revolute pivot(stateSelect=StateSelect.always,
      phi(start=q0,fixed=true),w(start=w0,fixed=true));
    P.Parts.FixedTranslation cm(r={arm,0}), tip(r={arm+L/2,0});
    P.Parts.Body rod(m=m,I=I);
    P.Joints.Revolute aim(phi(start=Modelica.Constants.pi/2)), swivel;
    P.Joints.Prismatic guide(r={1,0},useFlange=true,s(start=anchorHeight));
    T.Spring spring(c=k,s_rel0=rest);
    SI.Force normal = -fulcrum.frame.fy;
  initial equation
    assert(normal > 0 and guide.s > 0, "Sprung rod requires compressive support and positive spring length");
  equation
    connect(fulcrum.frame,pivot.frame_a);
    connect(pivot.frame_b,cm.frame_a);
    connect(pivot.frame_b,tip.frame_a);
    connect(cm.frame_b,rod.frame_a);
    connect(anchor.frame,aim.frame_a);
    connect(aim.frame_b,guide.frame_a);
    connect(guide.frame_b,swivel.frame_a);
    connect(swivel.frame_b,tip.frame_b);
    connect(guide.support,spring.flange_a);
    connect(guide.flange_a,spring.flange_b);
    when pivot.phi <= -0.12 then
      terminate("sprung rod checkpoint");
    end when;
    when normal <= 0 or guide.s <= 0.05 then
      terminate("sprung rod invalid support");
    end when;
  end SprungRod;

  partial model DrivenBox
    parameter SI.Length a = 0.38, b = 0.67;
    parameter SI.Mass m = 3.1;
    parameter SI.Inertia I = m*(a^2+b^2)/3;
    parameter Real mu = 1.1;
    parameter SI.Force F0 = 2;
    parameter Real slope(unit="N/s") = 32;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed origin;
    P.Parts.Body box(m=m,I=I);
    P.Sources.WorldForce push(resolveInFrame=Frame.world);
    SI.Force applied = F0+slope*time;
    SI.Force normal = -origin.frame.fy;
    SI.Force tangent = -origin.frame.fx;
    SI.Force reserve = mu*normal-abs(tangent);
  equation
    push.force = {applied,0,0};
  end DrivenBox;

  model Footprint
    extends DrivenBox;
    P.Parts.FixedTranslation cm(r={0,b}), top(r={0,2*b});
    SI.Length pressureCenter = -origin.frame.t/normal;
  initial equation
    assert(pressureCenter < a and reserve > 0, "Drive requires admissible footprint at entry");
  equation
    connect(origin.frame,cm.frame_a);
    connect(origin.frame,top.frame_a);
    connect(cm.frame_b,box.frame_a);
    connect(top.frame_b,push.frame_b);
    when pressureCenter >= a then
      terminate("pressure reaches edge");
    end when;
    when reserve <= 0 then
      terminate("footprint slips first");
    end when;
  end Footprint;

  model DrivenPivot
    extends DrivenBox(F0=3.1*9.81*0.38/(2*0.67));
    parameter SI.Angle q0 = 0;
    parameter SI.AngularVelocity w0 = 0;
    P.Joints.Revolute pivot(phi(start=q0,fixed=true),w(start=w0,fixed=true));
    P.Parts.FixedTranslation cm(r={-a,b}), top(r={-a,2*b});
  initial equation
    assert(normal > 0 and reserve > 0, "Driven pivot requires compressive no-slip contact");
  equation
    connect(origin.frame,pivot.frame_a);
    connect(pivot.frame_b,cm.frame_a);
    connect(pivot.frame_b,top.frame_a);
    connect(cm.frame_b,box.frame_a);
    connect(top.frame_b,push.frame_b);
    when pivot.phi <= -0.16 then
      terminate("driven pivot checkpoint");
    end when;
    when normal <= 0 or reserve <= 0 then
      terminate("driven pivot loses support");
    end when;
  end DrivenPivot;
end Supports;
