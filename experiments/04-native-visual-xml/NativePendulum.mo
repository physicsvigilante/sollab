model NativePendulum
  "Native MSL double pendulum with noncoplanar joint axes; no visual-only components"
  parameter Boolean showAnimation=true;
  extends Modelica.Mechanics.MultiBody.Examples.Elementary.DoublePendulum(
    world(enableAnimation=showAnimation, animateWorld=false, animateGravity=false),
    revolute1(n={0,0,1}, phi(start=0.35), w(start=0.2)),
    revolute2(n={0,1,0}, phi(start=0.5), w(start=0.3)));
  output Real q1(unit="rad")=revolute1.phi;
  output Real q2(unit="rad")=revolute2.phi;
  output Real w1(unit="rad/s")=revolute1.w;
  output Real w2(unit="rad/s")=revolute2.w;
  output Real elbow[3](each unit="m")=boxBody1.frame_b.r_0;
  output Real tip[3](each unit="m")=boxBody2.frame_b.r_0;
end NativePendulum;
